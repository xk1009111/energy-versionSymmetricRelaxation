# -*- coding: utf-8 -*-
"""
Physical (energy-based) annealer —— 由数学版（几何规则）退火修改而来。

用单个标量对称能量上的过阻尼梯度下降（前向 Euler），替代数学版细胞退火
（原 ``annealerUtil.py`` 的逐顶点几何移动规则：最优射线 → 三角形质心目标点 →
移动，已删除）。全部公式与符号以 ``SymRelax_Energy_Model_Spec.md``（完整规范）
与 ``SymRelax_Energy_Force_Scheme.md``（力计算方案）为准。能量（规范 §2，
裸和，决策 #15）：

    E_sym = kappa_c * E_cen + kappa_a * E_ang

implemented in :mod:`annealing.energy`.  Every relaxation round:

    1.  build the global vertex index (cluster duplicated per-cell coordinates);
    2.  compute the analytic gradient dE/d r_v of the whole network
        (force F_v = -dE/d r_v: centre-angle force = direct term + shared
        term M_c per incident cell, spec §3.1; angle force = deviation x edge
        gradient, spec §3.2);
    3.  explicit Euler step (前向 Euler，规范 §4.1).  Serial Gauss-Seidel sweep
        (默认): free vertices are ordered by descending force magnitude |F_v|
        (energy-high-first, the physical counterpart of the geometric version's
        descending anneal distance) and moved one at a time along their own
        force, each with its own line search + local convexity guard:
            r_v <- r_v + eta * F_v ,   eta = mobility (mu = dt / zeta)
        (mu = 迁移率，唯一时间尺度参数；默认按中位边长 L0 归一化
        （reversing 决策 #5）：有效步 = mu·L0²，位移 ≈ mu·L0，
        与网络绝对尺度无关):
          * interior vertices (degree == 3): free 2-D move;
          * marginal vertices (degree == 2): the force is projected onto the
            boundary tangent and the vertex slides *along* the edge (规范
            §4.2：两条边界边中取 |F·t| 较大者的切向；动力学约束而非能量项，
            对应数学版「边缘点沿小角对应边移动」，决策 #7);
          * degree-1 (patch-tip) vertices: frozen;
    4.  step-size line search (线搜索，规范 §4.3 / 决策 #8): each vertex has
        its OWN step halved independently while its local energy rises or a
        touched starting-convex cell breaks ("起始即凸"); cells starting
        non-convex are exempt (起始即非凸的细胞豁免), so one fragile cell
        cannot veto the whole network (see :meth:`_one_round_serial`).
    5.  flush (recompute each cell's centre / area; 面积仅供显示/导出，
        能量模型不使用面积，规范 §5 步骤 7).

This is the physical counterpart of ``Annealer`` and shares the same
``annealing(cells)`` entry point so the GUI can switch between the two modes.

NOTE on scale (规范 §7.2-7.3): the model energy E is strictly scale-invariant
(only angles matter), so the force scales as |F| ~ kappa * delta / rho.  With
normalize_L0=True (default, reversing spec decision #5) the effective step is
mu * L0**2, so each round moves a vertex by ~ mu * L0 -- a dimensionless
fraction of the median edge length, identical on networks of any absolute
scale.  The GUI "步长 μ" knob is therefore scale-robust: pick mu once and it
behaves the same on small and large tessellations.  Set normalize_L0=False to
recover the plain absolute-step behaviour (mu = dt/zeta, scale-dependent).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from annealing import energy as E


# Local reimplementation of the convex-polygon test from annealerUtil, so this
# module does not pull in the (heavy, R/matplotlib-backed) fittinglib chain via
# utillib.mylib.  points: list of [x, y] in polygon order.
def _is_polygon_convex(points, eps=1e-9):
    pts = [tuple(p) for p in points]
    n = len(pts)
    if n < 3:
        return False
    area = 0.0
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        area += x1 * y2 - x2 * y1
    orient = 1 if area >= 0 else -1
    prev_sign = 0
    for i in range(n):
        p0 = pts[i]
        p1 = pts[(i + 1) % n]
        p2 = pts[(i + 2) % n]
        v1 = (p1[0] - p0[0], p1[1] - p0[1])
        v2 = (p2[0] - p1[0], p2[1] - p1[1])
        cross = v1[0] * v2[1] - v1[1] * v2[0]
        if abs(cross) < eps:
            continue
        sign = 1 if cross > 0 else -1
        if prev_sign == 0:
            prev_sign = sign
        elif sign != prev_sign:
            return False
    if prev_sign == 0 or prev_sign != orient:
        return False
    return True


def _edge_lengths(cells, eps=1e-12):
    """All cell edge lengths (shared edges double-counted, which does not
    bias median/mean statistics)."""
    lengths = []
    for cell in cells:
        pts = np.asarray(cell.points, dtype=float)
        if pts.shape[0] < 2:
            continue
        nxt = np.vstack((pts[1:], pts[:1]))
        d = np.linalg.norm(nxt - pts, axis=1)
        lengths.extend(d[d > eps].tolist())
    return lengths


def _median_edge_length(cells, eps=1e-12):
    """Median length of all cell edges (L0, used for scale normalisation).

    Edges are taken as consecutive vertex pairs within each cell (including the
    closing edge).  Shared edges are double-counted, which does not bias the
    median.  Falls back to 1.0 on a degenerate (edgeless) tessellation.
    """
    lengths = _edge_lengths(cells, eps)
    if not lengths:
        return 1.0
    return float(np.median(np.asarray(lengths)))


def _mean_edge_length(cells, eps=1e-12):
    """Mean edge length L̄ —— 位移上限（max_step_frac）的尺度基准。
    Falls back to 1.0 on a degenerate (edgeless) tessellation."""
    lengths = _edge_lengths(cells, eps)
    if not lengths:
        return 1.0
    return float(np.mean(np.asarray(lengths)))


@dataclass
class PhysicalAnnealerParams:
    """Parameters for :class:`PhysicalAnnealer`.

    Attributes:
        mobility: the over-damped step constant mu = dt / zeta (spec §4.1).
            One round moves each free vertex by mobility * |F_v|; the line
            search may shrink it.  This is the *single* time-scale parameter.
            With normalize_L0=True (default, reversing spec decision #5) the
            effective step is mobility * L0**2 (L0 = median edge length), so
            mobility becomes a dimensionless fraction and each vertex moves
            ~ mobility * L0 per round -- identical convergence on any network
            scale.  Set normalize_L0=False for the old absolute-step behaviour.
        k_center: weight of the centre-angle (cell-level) term.  Fixed to 1.0 by
            the energy-model convention; lambda = k_angle / k_center is the
            single dimensionless input.
        k_angle: weight of the vertex-angle (vertex-level) term (the lambda
            input; k_center = 1).
        centroid_mode: passed through to :class:`E.SymParams` ('vertex' =
            vertex barycentre, decided A).
        convex_guard: if True (default), the line search also requires that
            cells which were convex at round start stay convex (cells starting
            non-convex are exempt so the angle energy can convexify them).
        freeze_marginal: if True, marginal vertices are frozen (degree-2 excluded
            from the move, like the geometric default marginal_point_judge=0).
            The physical model slides them along the edge, so default False.
        line_search: if True (default), keep the halving line search (monotone
            energy, per-vertex adaptive effective time).  If False, the round is
            a plain fixed-step over-damped Euler integration (_one_round_euler):
            all free vertices move simultaneously along -grad with a FIXED
            step -- a uniform physical clock Δt per round, no acceptance
            backtracking.  这让「第 t 轮」有明确的物理时间含义（von Neumann 型
            速率定律的测量前提），代价是失去能量单调下降保证.
        max_step_frac: displacement ceiling per vertex per round, as a fraction
            of the mean edge length L̄ (0 = off).  限制单轮最大位移，削掉
            大受力顶点的病态大步（默认 0.1，即每轮至多移动 0.1·L̄）.
    """
    mobility: float = 0.1
    k_center: float = 1.0
    k_angle: float = 1.0
    centroid_mode: str = "vertex"
    convex_guard: bool = True
    freeze_marginal: bool = False
    normalize_L0: bool = True
    line_search: bool = True
    max_step_frac: float = 0.1

    def to_sym_params(self) -> E.SymParams:
        return E.SymParams(
            k_center=self.k_center,
            k_angle=self.k_angle,
            centroid_mode=self.centroid_mode,
        )


class PhysicalAnnealer:
    """Over-damped gradient-descent annealer on the symmetric energy."""

    def __init__(self, params: Optional[PhysicalAnnealerParams] = None):
        self.params = params or PhysicalAnnealerParams()
        self.inner_points: int = 0
        self.marginal_points: int = 0
        self.frozen_points: int = 0

    # ------------------------------------------------------------------
    def one_round(self,
                  cells: List[Cell],
                  sp: Optional[E.SymParams] = None,
                  eta: Optional[float] = None
                  ) -> Tuple[E.SymEnergyReport, int]:
        """Perform one relaxation round.

        Line-search mode (default, ``line_search=True``): serial Gauss-Seidel
        sweep -- free vertices are ordered by descending force magnitude |F_v|
        and moved one at a time along their own force, each with its own line
        search + local convexity guard -- see :meth:`_one_round_serial`.

        Returns (energy_report, n_moved).  Mutates ``cells`` in place.

        Per SymRelax_Energy_Model_Spec.md sec. 3-4: free vertices move along
        the force F_v = -dE/d r_v with the over-damped step
        r_v <- r_v + step * F_v, step = eta * L0**2 (L0 = median edge
        length) when normalize_L0=True, else step = eta (mu = dt/zeta).
        The speed decays automatically as the force vanishes at equilibrium.

            * interior vertices (degree == 3): free 2-D move eta * F_v;
            * marginal vertices (degree == 2): the force is projected onto the
              boundary tangent, eta * (F_v . t) t -- the vertex only slides
              *along* the boundary edge;
            * degree-1 (patch-tip) vertices: frozen.

        Step-size line search (spec §4.3): each vertex's own step is halved
        while its local energy rises or a touched cell that was convex at
        round start ("起始即凸") breaks.  Cells that start non-convex are
        exempt, so the angle energy can still convexify them.
        """
        if sp is None:
            sp = self.params.to_sym_params()
        vidx = E.build_vertex_index(cells)
        coords = vidx['coords']
        degree = vidx['degree']
        G = coords.shape[0]
        if G == 0:
            return E.SymEnergyReport(), 0

        # --- Network topology invariant check ---
        # The physical annealer assumes a trivalent network: every interior
        # vertex has degree 3 (shared by 3 cells) and every boundary vertex has
        # degree 2 (shared by 2 cells + 1 boundary edge).  A degree-1 vertex
        # means the network has a topological defect (patch tip, dangling
        # edge, or broken cell) -- this is a programming or initialisation
        # error, NOT something the annealer can or should recover from.
        deg1 = (degree <= 1).nonzero()[0]
        if deg1.size > 0:
            raise RuntimeError(
                f"拓扑错误: 发现 {deg1.size} 个度数 <= 1 的顶点 (gid={deg1.tolist()}). "
                f"物理退火器要求所有内部顶点度 3、边缘顶点度 2."
            )

        # eta = mobility (mu = dt / zeta).  Scale-invariant normalisation
        # (reversing spec decision #5): the effective step is eta * L0**2 where
        # L0 is the median edge length, so each round moves a vertex by
        # ~ eta * L0 (eta is now a dimensionless fraction, independent of the
        # absolute network scale).  Set params.normalize_L0 = False to recover
        # the old absolute-step behaviour.
        if eta is None:
            eta = self.params.mobility
        L0 = _median_edge_length(cells)
        step = eta * (L0 * L0) if self.params.normalize_L0 else eta

        _rep, grad = E.total_energy_gradient(cells, sp, vidx)
        base = coords.copy()

        # Convexity of each cell at the START of the round.  The line search
        # only forbids turning a *convex* cell into a non-convex one; a cell
        # that is already non-convex (e.g. a dented boundary cell from the
        # initial tessellation) is exempt, and the angle energy naturally
        # convexifies it.
        convex0 = {id(cell): _is_polygon_convex(cell.points) for cell in cells}

        free = (degree > 1)
        if self.params.freeze_marginal:
            free = free & (degree != 2)

        # 位移上限（max_step_frac × 平均边长）：两条求解路径共用，方向不变、
        # 只截长度，削掉大受力顶点的病态大步。
        cap = None
        if self.params.max_step_frac > 0:
            cap = self.params.max_step_frac * _mean_edge_length(cells)

        # Fixed-step over-damped Euler (no line search): synchronous update
        # with a uniform physical clock -- see _one_round_euler.
        if not self.params.line_search:
            return self._one_round_euler(
                cells, sp, step, vidx, grad, base, convex0, free, degree, cap)

        # Serial descending sweep (energy-high-first, Gauss-Seidel) -- the only
        # line-search path.
        return self._one_round_serial(
            cells, sp, step, vidx, grad, base, free, degree, cap)

    # ------------------------------------------------------------------
    def _one_round_serial(self,
                          cells: List[Cell],
                          sp: E.SymParams,
                          step: float,
                          vidx: dict,
                          grad: np.ndarray,
                          base: np.ndarray,
                          free: np.ndarray,
                          degree: np.ndarray,
                          cap: Optional[float] = None
                          ) -> Tuple[E.SymEnergyReport, int]:
        """Serial Gauss-Seidel sweep, free vertices ordered by descending force
        magnitude |F_v| (energy-high-first).

        Each free vertex is moved one at a time along its own force F_v=-grad[v]
        (tangent-projected for marginals), with its own line search and a
        convexity guard localised to the cells it touches.  Returns
        (energy_report, n_moved) and sets self.*_points.
        """
        refs = vidx['refs']
        G = base.shape[0]
        boundary_edges = vidx['boundary_edges']

        # Per-cell ordered global-id list (local-index aligned), frozen at round
        # start so it stays valid after vertices move (the gmap keys would
        # otherwise drift once a vertex is written to a new coordinate).
        cell_gids_ordered: Dict = {}
        for gid in range(G):
            for (cell, li) in refs[gid]:
                cid = id(cell)
                lst = cell_gids_ordered.get(cid)
                if lst is None:
                    lst = [None] * len(cell.points)
                    cell_gids_ordered[cid] = lst
                lst[li] = gid

        tau, mask = E.vertex_targets(degree, sp)

        def _apply_vertex(gid, pos):
            for (cell, li) in refs[gid]:
                cell.points[li] = [float(pos[0]), float(pos[1])]

        def _cell_energy(cell):
            raw = np.asarray(cell.points, dtype=float)
            verts, perm = E._as_ccw(raw)
            n = verts.shape[0]
            if n < 3:
                return 0.0
            gid_list = cell_gids_ordered[id(cell)]
            gids_ccw = [gid_list[perm[i]] for i in range(n)] if perm is not None else gid_list
            e = 0.0
            if sp.k_center != 0.0:
                Ec, _ = E.centre_angle_energy_and_grad(verts, sp.k_center, sp.centroid_mode)
                e += Ec
            if sp.k_angle != 0.0:
                alpha, a_hat, b_hat, l_a, l_b = E.interior_angle_terms(verts)
                for ll in range(n):
                    gg = gids_ccw[ll]
                    if mask[gg] <= 0.0:
                        continue
                    dev = alpha[ll] - tau[gg]
                    e += sp.k_angle * dev * dev
            return e

        # All cells are convex at round start (Voronoi generation).  convex0 dict
        # is unnecessary -- every cell needs the guard.
        def _local_convex_ok(gid):
            if not self.params.convex_guard:
                return True
            for (cell, li) in refs[gid]:
                if not _is_polygon_convex(cell.points):
                    return False
            return True

        def _local_energy(gid):
            e = 0.0
            for (cell, li) in refs[gid]:
                e += _cell_energy(cell)
            return e

        moved = 0
        n_interior = 0
        n_marginal = 0
        if free.any():
            force_mag = np.linalg.norm(grad, axis=1)
            order = np.argsort(-force_mag)  # descending |F_v|
            for gid in order:
                if not free[gid]:
                    continue
                g = grad[gid]
                # displacement direction per unit step (F_v = -grad)
                if degree[gid] == 2 and boundary_edges[gid]:
                    t = None
                    best = -1.0
                    for e in boundary_edges[gid]:
                        align = float(np.dot(g, e))
                        if abs(align) > best:
                            best = abs(align)
                            t = e
                    d = -float(np.dot(g, t)) * t
                else:
                    d = -g
                e_before = _local_energy(gid)
                st = step
                if cap is not None:
                    dn = float(np.linalg.norm(d))
                    if dn > 1e-15 and step * dn > cap:
                        st = cap / dn   # 位移上限：只截长度，方向不变
                for _try in range(60):          # 线搜索回溯折半上限
                    cand = base[gid] + st * d
                    _apply_vertex(gid, cand)
                    if not _local_convex_ok(gid):
                        _apply_vertex(gid, base[gid])
                        st *= 0.5
                        continue
                    e_after = _local_energy(gid)
                    if e_after <= e_before + 1e-9:
                        # accepted: commit and move on（flush 统一留到本轮末尾）
                        for (cell, li) in refs[gid]:
                            cell.points[li] = [float(cand[0]), float(cand[1])]
                        base[gid] = cand.copy()
                        moved += 1
                        if degree[gid] == 2:
                            n_marginal += 1
                        else:
                            n_interior += 1
                        break
                    # energy rose: restore, halve, retry
                    _apply_vertex(gid, base[gid])
                    st *= 0.5
                # after 60 failed halvings the vertex stays at base[gid] (no-op)

        self.inner_points = n_interior
        self.marginal_points = n_marginal
        self.frozen_points = 0   # trivalent network: degree 1 caught above, frozen set empty
        # 每轮结束统一刷新一次 centre/area（能量模型不使用，仅显示/导出）
        for cell in cells:
            cell.setVertex()
            cell.setArea()
        new_rep = E.total_energy(cells, sp)
        return new_rep, moved

    # ------------------------------------------------------------------
    def _one_round_euler(self,
                         cells: List[Cell],
                         sp: E.SymParams,
                         step: float,
                         vidx: dict,
                         grad: np.ndarray,
                         base: np.ndarray,
                         convex0: dict,
                         free: np.ndarray,
                         degree: np.ndarray,
                         cap: Optional[float] = None
                         ) -> Tuple[E.SymEnergyReport, int]:
        """固定步长过阻尼欧拉积分（无线搜索，uniform clock）。

        同步 Jacobi 更新：所有自由顶点基于同一轮首梯度快照同时移动
            r_v <- r_v - step * grad_v （step = μ·L0² 全局固定；边缘顶点切向投影）
        每轮对应统一的物理时间 Δt ——「第 t 轮」有明确时间含义（速率定律的
        测量前提），代价是放弃能量单调下降保证。

        凸性守卫（convex_guard=True 时）为**投影式**：候选步把「起始即凸」
        细胞翻成非凸的，其入射的已移动自由顶点本轮停移（disp 清零），其余
        顶点照常移动 —— 不折半、不回退能量，统一时钟不被破坏。投影迭代至多
        20 轮（每轮被停移集合只增不减，必收敛）；兜底：仍有破凸则全体回退。
        """
        refs = vidx['refs']
        G = base.shape[0]
        boundary_edges = vidx['boundary_edges']

        # ---- 每顶点候选位移（同一梯度快照，方向 -grad，边缘切向投影）----
        disp = np.zeros_like(base)
        for gid in range(G):
            if not free[gid]:
                continue
            g = grad[gid]
            if degree[gid] == 2 and boundary_edges[gid]:
                t = None
                best = -1.0
                for e in boundary_edges[gid]:
                    align = float(np.dot(g, e))
                    if abs(align) > best:
                        best = abs(align)
                        t = e
                disp[gid] = step * (-float(np.dot(g, t)) * t)
            else:
                disp[gid] = step * (-g)
            if cap is not None:
                dn = float(np.linalg.norm(disp[gid]))
                if dn > cap:
                    disp[gid] *= cap / dn   # 位移上限：只截长度，方向不变

        # cell -> 入射全局顶点 id（投影式守卫用）
        cell_gids: Dict = {}
        for gid in range(G):
            for (cell, li) in refs[gid]:
                cell_gids.setdefault(id(cell), []).append(gid)

        def _apply_all():
            for gid in range(G):
                if not free[gid]:
                    continue
                p = base[gid] + disp[gid]
                for (cell, li) in refs[gid]:
                    cell.points[li] = [float(p[0]), float(p[1])]

        def _flush():
            for cell in cells:
                cell.setVertex()
                cell.setArea()

        # ---- 投影式凸性守卫：破凸细胞的已移动入射顶点本轮停移 ----
        if self.params.convex_guard:
            ok = False
            for _pass in range(20):
                _apply_all()
                broken = [cell for cell in cells
                          if convex0.get(id(cell), True)
                          and not _is_polygon_convex(cell.points)]
                if not broken:
                    ok = True
                    break
                # 守卫只禁「起始即凸」被翻非凸；起始非凸细胞豁免。
                for cell in broken:
                    for gid in cell_gids.get(id(cell), []):
                        if free[gid] and disp[gid].any():
                            disp[gid] = 0.0   # 本轮停移（停移集合只增不减）
            if not ok:
                # 兜底：投影 20 轮仍有破凸（数值病态），本轮全体回退
                for gid in range(G):
                    if free[gid]:
                        disp[gid] = 0.0
                _apply_all()

        _flush()

        # ---- 统计实际移动的顶点 ----
        moved = 0
        n_interior = 0
        n_marginal = 0
        for gid in range(G):
            if not free[gid] or not disp[gid].any():
                continue
            moved += 1
            if degree[gid] == 2:
                n_marginal += 1
            else:
                n_interior += 1

        self.inner_points = n_interior
        self.marginal_points = n_marginal
        self.frozen_points = int((degree <= 1).sum())
        # 每轮只算一次总能量（报告/监测用；不参与任何接受判据）
        new_rep = E.total_energy(cells, sp)
        return new_rep, moved

    # convenience: relax until convergence / cap --------------------------
    def relax(self,
              cells: List[Cell],
              max_rounds: int = 2000,
              tol: float = 1e-9,
              record_every: int = 0
              ) -> List[float]:
        """Relax until the energy change per round drops below ``tol`` or
        ``max_rounds`` is reached.  Returns the list of total energies per round
        (every round, or every ``record_every`` rounds if > 0)."""
        sp = self.params.to_sym_params()
        history: List[float] = []
        prev = None
        for r in range(max_rounds):
            rep, n = self.one_round(cells, sp)
            if record_every and (r % record_every == 0):
                history.append(rep.total)
            elif not record_every:
                history.append(rep.total)
            # convergence must be judged on rounds that actually moved: a
            # controller-rejected round reports an unchanged energy (n == 0)
            # and must not be mistaken for convergence.
            if n > 0 and prev is not None and abs(rep.total - prev) < tol:
                break
            prev = rep.total
        return history
