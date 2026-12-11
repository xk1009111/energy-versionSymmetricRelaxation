# -*- coding: utf-8 -*-
"""
_summarize_mu_emip.py — 求解模式 × 扫描维(μ/λ) 批量退火数据汇总（纯 openpyxl + numpy）。

参考 _summarize_switch_matrix.py 同构改写。差异：
  - 组变量 = 求解模式(ls/eu) × 扫描维(μ 或 λ)，每集 10 组
  - 两套实验：mu 集（results/data_mu_ls|eu，目录 grid10_L0.1_mu{m}_rep{r}）
              lam 集（results/data_cmp_ls|eu，目录 grid10_L{lam}_rep{r}）
  - EMIP 分析：ρ = A/EMIP（EMIP = 拟合椭圆最大内接 n 边形，
    A_EMIP = (n/2)·sin(2π/n)·a·b，仿射正 n 边形）
    ellipse raw 增 EMIP/ρ 列；Block A-2/B 增 ρ；
    新增 EMIP_按n sheet：ρ 按 n（组×MC/IC×阶段）、Δρ 逐细胞匹配按 n、EMIP 面积按 n
  - C1/C2 拟合带 R²/F/p/dAIC（沿用 switch_matrix 增强版）
  - 同 rep 跨组共享同一初始网络，init 数据内容跨组完全相同

输出（每集两本，写入 results/）：
  results/mu_matrix_汇总.xlsx + results/mu_模式对比.xlsx
  results/lam_matrix_汇总.xlsx + results/lam_模式对比.xlsx

运行: .venv\\Scripts\\python.exe _summarize_mu_emip.py
"""
import os
import numpy as np
from scipy import stats
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

# ============================================================================
# CONFIG
# ============================================================================
CONFIG = {
    'results_root': 'results',
    'net': 'grid10',
    'runs': list(range(3)),             # rep 编号列表（rep0..rep2）

    # ---- 两套实验（组 = 模式 × 扫描维值）----
    'sets': [
        {'name': 'mu', 'dim': 'μ',
         'group_fmt': 'mu{v:g}',
         'values': [0.01, 0.05, 0.1, 0.3, 0.5],
         'dirs': {'ls': 'results/data_mu_ls', 'eu': 'results/data_mu_eu'},
         'label_fmt': 'grid10_L0.1_mu{v:g}_rep{{r}}'},
        {'name': 'lam', 'dim': 'λ',
         'group_fmt': 'L{v:g}',
         'values': [0, 0.1, 1, 10, 100],
         'dirs': {'ls': 'results/data_cmp_ls', 'eu': 'results/data_cmp_eu'},
         'label_fmt': 'grid10_L{v:g}_rep{{r}}'},
    ],

    # ---- 迭代阶段 ----
    'phases': ['init', 'final'],

    # ---- 分类规则 ----
    'mc_layer': 1,                       # 边缘细胞层号
    'three_way': ['MC', 'NC-MC', 'IC≥3'],  # mn 三分类名（层1 / 层2 / 层≥3）

    # ---- 分布 bin ----
    'length_bins': [0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, float('inf')],
    'length_labels': ['<0.1', '0.1-0.3', '0.3-0.5', '0.5-0.7', '0.7-0.9',
                      '0.9-1.1', '1.1-1.3', '1.3-1.5', '1.5-1.7', '1.7-1.9', '>1.9'],
    'angle_bins': [30, 50, 70, 90, 110, 130, 150, 170, 180],
    'angle_labels': ['<30°', '30-50°', '50-70°', '70-90°', '90-110°',
                     '110-130°', '130-150°', '150-170°', '170-180°'],

    # ---- 模式对比表 EMIP 接近度分列维度 ----
    'rho_n_values': [3, 4, 5, 6, 7, 8],   # n≥9 样本过少不单列

    # ---- 列名映射（xlsx 英文列名 -> 内部通用 key）----
    'col_map': {
        # ellipse
        'Cell ID': 'No.',
        'Ellipse Centroid': 'centroid',
        'Major Semi-axis': 'a',
        'Minor Semi-axis': 'b',
        'Inclination Angle of the Major Semi-axis': 'incl',
        'Sum of Neighbor Edge Numbers': 'mn',
        'Cell Edge Number': 'n',
        'Cell Perimeter': 'P',
        'Cell Area': 'A',
        'Original Cell Layer': 'layer0',
        'Current Cell Layer': 'layer',
        # edgeAngle
        'Edge Number': 'n_ea',
        'Interior Angle': 'alpha',
        'Adjacent Edge 1': 'edge1',
        'Adjacent Edge 2': 'edge2',
        # ME_MA
        'Margin Edge Length (ME)': 'ME',
        'Margin Angle 1 (MA1)': 'MA1',
        'Margin Angle 2 (MA2)': 'MA2',
    },
}

# ============================================================================
# 样式常量
# ============================================================================
THIN = Side(style='thin', color='000000')
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
CENTER = Alignment(horizontal='center', vertical='center', wrap_text=True)
HEADER_FONT = Font(bold=True, size=11)
TITLE_FONT = Font(bold=True, size=12)
HEADER_FILL = PatternFill(start_color='B8CCE4', end_color='B8CCE4', fill_type='solid')
GROUP_FILL = PatternFill(start_color='D5E8D4', end_color='D5E8D4', fill_type='solid')
DELTA_FILL = PatternFill(start_color='F8CECC', end_color='F8CECC', fill_type='solid')

def style_header(cell):
    cell.font = HEADER_FONT; cell.fill = HEADER_FILL
    cell.alignment = CENTER; cell.border = BORDER

def _write_cell(ws, r, c, val, fmt=None):
    cell = ws.cell(row=r, column=c, value=val)
    cell.border = BORDER
    if fmt and isinstance(val, (int, float)): cell.number_format = fmt
    return cell

# ============================================================================
# 工具函数
# ============================================================================
def mean_std(vals):
    vals = [float(v) for v in vals if v is not None and not (isinstance(v, float) and np.isnan(v))]
    if len(vals) == 0: return None, None
    return float(np.mean(vals)), float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0

def group_by_n(rows, n_col='n'):
    d = {}
    for r in rows:
        n = int(r.get(n_col, 0))
        d.setdefault(n, []).append(r)
    return d

def length_bin(v, cfg):
    for i, b in enumerate(cfg['length_bins']):
        if v <= b: return i
    return len(cfg['length_bins']) - 1

def angle_bin(v, cfg):
    for i, b in enumerate(cfg['angle_bins']):
        if v <= b: return i
    return len(cfg['angle_bins']) - 1

# ============================================================================
# 分类
# ============================================================================
def mc_ic(rows, cfg):
    """二分类: MC=层1, IC=层≥2"""
    mc = [r for r in rows if int(r.get('layer', 0)) == cfg['mc_layer']]
    ic = [r for r in rows if int(r.get('layer', 0)) >= cfg['mc_layer'] + 1]
    return mc, ic

def three_way(rows, cfg):
    """三分类: MC=层1, NC-MC=层2, IC≥3"""
    mc = [r for r in rows if int(r.get('layer', 0)) == cfg['mc_layer']]
    ncmc = [r for r in rows if int(r.get('layer', 0)) == cfg['mc_layer'] + 1]
    ic3 = [r for r in rows if int(r.get('layer', 0)) >= cfg['mc_layer'] + 2]
    return mc, ncmc, ic3

# ============================================================================
# EMIP
# ============================================================================
def emip_area(a, b, n):
    """EMIP = 拟合椭圆的最大内接 n 边形（仿射正 n 边形）面积。
    单位圆内接正 n 边形面积 (n/2)·sin(2π/n)，经仿射映射（det = a·b）到椭圆。"""
    return 0.5 * n * np.sin(2.0 * np.pi / n) * a * b

def annotate_emip(rows):
    """给 ellipse 行补 EMIP 与 ρ = A/A_EMIP（ρ→1 即细胞逼近 EMIP）。"""
    for row in rows:
        try:
            a = float(row.get('a')); b = float(row.get('b')); nv = int(row.get('n'))
            if a > 0 and b > 0 and nv >= 3:
                row['EMIP'] = float(emip_area(a, b, nv))
                row['rho'] = float(row['A']) / row['EMIP']
        except (TypeError, ValueError):
            continue

# ============================================================================
# 发现 & 读取
# ============================================================================
def read_xlsx_rows(path, cfg):
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    if not rows: return []
    header = list(rows[0])
    cm = cfg['col_map']
    return [{cm.get(h, h): row[j] for j, h in enumerate(header)} for row in rows[1:]]

def collect(base, label, phase, typ, cfg):
    """汇总某组某阶段某类型的全部 run 数据。
    文件: {base}/{label}/{label}_{phase}_{typ}.xlsx"""
    frames = []
    for rep in cfg['runs']:
        run_label = label.format(r=rep)
        path = os.path.join(base, run_label, f'{run_label}_{phase}_{typ}.xlsx')
        if not os.path.exists(path): continue
        for row in read_xlsx_rows(path, cfg):
            row['run'] = rep
            frames.append(row)
    return frames

# ============================================================================
# Delta / C1C2
# ============================================================================
def compute_delta_rows(from_rows, to_rows):
    from_map = {(int(r['run']), int(r['No.'])): r for r in from_rows}
    to_map = {(int(r['run']), int(r['No.'])): r for r in to_rows}
    keys = set(from_map.keys()) & set(to_map.keys())
    out = []
    for key in keys:
        fr, tr = from_map[key], to_map[key]
        Pf = float(fr['P']); Pt = float(tr['P'])
        Af = float(fr['A']); At = float(tr['A'])
        nf = int(fr.get('n', 0))
        layer = int(fr.get('layer', 0))
        SI_f = Pf / np.sqrt(max(Af, 1e-12))
        SI_t = Pt / np.sqrt(max(At, 1e-12))
        out.append({
            'run': key[0], 'No.': key[1], 'n': nf,
            'ΔP': Pt - Pf, 'ΔA': At - Af,
            'ΔSI': SI_t - SI_f, 'ΔEavg': (Pt - Pf) / max(nf, 1),
            'layer': layer, 'A_from': Af,
        })
    return out

def compute_rho_delta_rows(from_rows, to_rows):
    """逐细胞匹配 Δρ = ρ(final)−ρ(init)（EMIP 接近度变化）。"""
    from_map = {(int(r['run']), int(r['No.'])): r for r in from_rows if r.get('rho') is not None}
    to_map = {(int(r['run']), int(r['No.'])): r for r in to_rows if r.get('rho') is not None}
    out = []
    for key in set(from_map.keys()) & set(to_map.keys()):
        fr, tr = from_map[key], to_map[key]
        out.append({
            'run': key[0], 'No.': key[1], 'n': int(fr.get('n', 0)),
            'layer': int(fr.get('layer', 0)),
            'rho_init': float(fr['rho']), 'rho_final': float(tr['rho']),
            'Δrho': float(tr['rho']) - float(fr['rho']),
        })
    return out

def fit_c1_c2(delta_rows, cfg):
    mc_layer = cfg['mc_layer']
    results = {}
    for (label, n_offset, mask_fn) in [
        ('MC', 5, lambda r: int(r.get('layer', 0)) == mc_layer),
        ('IC', 6, lambda r: int(r.get('layer', 0)) >= mc_layer + 1)
    ]:
        sub = [r for r in delta_rows if mask_fn(r)]
        if not sub:
            results[label] = {'C1': 0, 'C2': 0, 'RMSE': 0, 'n_cells': 0, 'An': {}, 'details': []}
            continue
        An = {}
        for r in sub:
            nv = int(r['n'])
            An.setdefault(nv, []).append(float(r['A_from']))
        An = {k: float(np.mean(v)) for k, v in An.items()}
        n_arr = np.array([int(r['n']) for r in sub], dtype=float)
        da_arr = np.array([float(r['ΔA']) for r in sub], dtype=float)
        a_arr = np.array([float(r['A_from']) for r in sub], dtype=float)
        dn = n_arr - n_offset
        mask = dn != 0
        c1 = float(np.sum(dn[mask] * da_arr[mask]) / np.sum(dn[mask] ** 2)) if mask.any() else 0.0
        correction = np.array([1 - a_arr[i] / An.get(int(n_arr[i]), 1.0) for i in range(len(sub))])
        best_c2, best_rmse = 0.0, float('inf')
        for c2_val in np.arange(0.0, 3.001, 0.01):
            pred = c1 * dn + c2_val * correction
            rmse = float(np.sqrt(np.mean((da_arr - pred) ** 2)))
            if rmse < best_rmse:
                best_rmse, best_c2 = rmse, float(c2_val)
        # ---- 基线(C2=0) vs 修正模型: SSE / R2 / F 检验 / dAIC ----
        n_sub = len(sub)
        sse0 = float(np.sum((da_arr - c1 * dn) ** 2))          # 基线模型 SSE (p=1)
        sse1 = best_rmse ** 2 * n_sub                          # 修正模型 SSE (p=2)
        sst = float(np.sum((da_arr - np.mean(da_arr)) ** 2))   # 总平方和 (均值≈0, 面积守恒)
        r2_0 = 1.0 - sse0 / sst if sst > 0 else float('nan')
        r2_1 = 1.0 - sse1 / sst if sst > 0 else float('nan')
        df_res = n_sub - 2
        f_stat = ((sse0 - sse1) / 1.0) / (sse1 / df_res) if sse1 > 0 and df_res > 0 else 0.0
        p_f = float(stats.f.sf(f_stat, 1, df_res)) if df_res > 0 else float('nan')
        aic0 = n_sub * np.log(max(sse0, 1e-300) / n_sub) + 2 * 1   # 基线 p=1
        aic1 = n_sub * np.log(max(sse1, 1e-300) / n_sub) + 2 * 2   # 修正 p=2

        # ---- 基于修正数据的计算（扣除该类平均面积变化幅度，V2 修正） ----
        drift = float(np.mean(da_arr))          # 该类平均 ΔA（漂移）
        dac_arr = da_arr - drift                 # 修正后 ΔA
        c1_c = float(np.sum(dn[mask] * dac_arr[mask]) / np.sum(dn[mask] ** 2)) if mask.any() else 0.0
        best_c2_c, best_rmse_c = 0.0, float('inf')
        for c2_val in np.arange(0.0, 3.001, 0.01):
            pred = c1_c * dn + c2_val * correction
            rmse = float(np.sqrt(np.mean((dac_arr - pred) ** 2)))
            if rmse < best_rmse_c:
                best_rmse_c, best_c2_c = rmse, float(c2_val)
        ratio_c = float(best_c2_c / c1_c) if abs(c1_c) > 1e-12 else None

        results[label] = {'C1': c1, 'C2': best_c2, 'RMSE': best_rmse,
                          'n_cells': n_sub, 'An': An, 'details': sub,
                          'R2_0': r2_0, 'R2_1': r2_1,
                          'F': f_stat, 'p_F': p_f, 'dAIC': float(aic1 - aic0),
                          'C1_c': c1_c, 'C2_c': best_c2_c, 'C_ratio_c': ratio_c,
                          'drift': drift}
    return results

def compute_mm_delta_rows(init_rows, final_rows):
    """边缘细胞 ME/MA 逐细胞 Δ（final−init），按 (rep, No.) 匹配。"""
    from_map = {(int(r['run']), int(r['No.'])): r for r in init_rows}
    to_map = {(int(r['run']), int(r['No.'])): r for r in final_rows}
    out = []
    for key in set(from_map.keys()) & set(to_map.keys()):
        fr, tr = from_map[key], to_map[key]
        out.append({
            'run': key[0], 'No.': key[1],
            'ΔME': float(tr['ME']) - float(fr['ME']),
            'ΔMA1': float(tr['MA1']) - float(fr['MA1']),
            'ΔMA2': float(tr['MA2']) - float(fr['MA2']),
        })
    return out

# ============================================================================
# 写入辅助
# ============================================================================
def _write_dist_alt(ws, start_r, title, groups_dict, col_key, bin_fn, labels, cfg):
    ws.cell(row=start_r, column=1, value=title).font = TITLE_FONT
    r = start_r + 1
    n_bins = len(labels)
    for gname, rows in groups_dict.items():
        ws.cell(row=r, column=1, value=gname).font = Font(bold=True)
        r += 1
        headers = ['统计量'] + labels + ['总数'] + ['均值'] + ['标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
        r += 1
        vals = [float(row.get(col_key)) for row in rows if row.get(col_key) is not None]
        bins = [0] * n_bins
        for v in vals:
            idx = bin_fn(v, cfg)
            if 0 <= idx < n_bins: bins[idx] += 1
        total = len(vals)
        for row_label, data in [('数量', bins)]:
            _write_cell(ws, r, 1, row_label)
            for j, v in enumerate(data): _write_cell(ws, r, 2 + j, v)
            _write_cell(ws, r, 2 + n_bins, total)
            m, s = mean_std(vals)
            _write_cell(ws, r, 2 + n_bins + 1, m, '0.0000')
            _write_cell(ws, r, 2 + n_bins + 2, s, '0.0000')
            r += 1
        freq = [f'{b} ({b/total:.1%})' if total else '0' for b in bins]
        _write_cell(ws, r, 1, '频率')
        for j, v in enumerate(freq): _write_cell(ws, r, 2 + j, v)
        _write_cell(ws, r, 2 + n_bins, total)
        r += 1
        r += 1
    return r + 1

def _write_delta_block_c(ws, start_r, title, all_pairs_data, metrics):
    ws.cell(row=start_r, column=1, value=title).font = TITLE_FONT
    r = start_r + 1
    pair_names = [p[0] for p in all_pairs_data]
    for (mc_label, rows_list) in [('MC', [p[1] for p in all_pairs_data]),
                                   ('IC', [p[2] for p in all_pairs_data])]:
        for metric in metrics:
            ws.cell(row=r, column=1, value=f'{mc_label} - {metric}').font = Font(bold=True)
            r += 1
            all_n = set()
            for rows in rows_list:
                for row in rows:
                    n = row.get('n')
                    if n is not None: all_n.add(int(n))
            all_n = sorted(all_n)
            headers = ['n值']
            for pn in pair_names: headers += [f'{pn}_均值', f'{pn}_标准差']
            for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
            r += 1
            for nv in all_n:
                _write_cell(ws, r, 1, nv)
                col = 2
                for rows in rows_list:
                    sub = [row for row in rows if int(row.get('n', -1)) == nv]
                    m, s = mean_std([row.get(metric) for row in sub])
                    _write_cell(ws, r, col, m, '0.0000')
                    _write_cell(ws, r, col + 1, s, '0.0000')
                    col += 2
                r += 1
            r += 1
    return r + 1

def write_raw_block(ws, titles, data_lists, headers):
    n = len(titles); cols_per = len(headers)
    for i in range(n):
        start_col = 1 + i * cols_per
        ws.merge_cells(start_row=1, start_column=start_col,
                       end_row=1, end_column=start_col + cols_per - 1)
        c = ws.cell(row=1, column=start_col, value=titles[i])
        c.font = HEADER_FONT; c.fill = DELTA_FILL; c.alignment = CENTER
        for cc in range(start_col, start_col + cols_per):
            ws.cell(row=1, column=cc).fill = DELTA_FILL
        for j, h in enumerate(headers):
            style_header(ws.cell(row=2, column=start_col + j, value=h))
        rows = data_lists[i]
        for ri, row_data in enumerate(rows):
            for j, h in enumerate(headers):
                val = row_data.get(h)
                c = ws.cell(row=3 + ri, column=start_col + j, value=val)
                c.border = BORDER
                if isinstance(val, float): c.number_format = '0.000000'
    ws.freeze_panes = 'A3'

def write_delta_detail_block(ws, all_pairs_data):
    delta_metrics = ['ΔP', 'ΔA', 'ΔSI', 'ΔEavg']
    pair_names = [p[0] for p in all_pairs_data]
    n_pairs = len(pair_names); cols_per_group = n_pairs * len(delta_metrics)
    col = 1
    for label, idx in [('MC', 1), ('IC', 2)]:
        merged = {}
        for pi, (pair_name, mc_r, ic_r) in enumerate(all_pairs_data):
            target = mc_r if label == 'MC' else ic_r
            for r in target:
                key = (r.get('run'), r.get('No.'))
                merged.setdefault(key, {}).update(r)
                for dm in delta_metrics:
                    merged[key].update({f'{dm}_{pair_name}': r.get(dm)})
        sorted_rows = [merged[k] for k in sorted(merged.keys())]
        start_col = col
        ws.merge_cells(start_row=1, start_column=start_col,
                       end_row=1, end_column=start_col + cols_per_group - 1)
        c = ws.cell(row=1, column=start_col, value=label)
        c.font = HEADER_FONT; c.fill = DELTA_FILL; c.alignment = CENTER
        for cc in range(start_col, start_col + cols_per_group):
            ws.cell(row=1, column=cc).fill = DELTA_FILL
        for mi, metric in enumerate(delta_metrics):
            metric_start = start_col + mi * n_pairs
            ws.merge_cells(start_row=2, start_column=metric_start,
                           end_row=2, end_column=metric_start + n_pairs - 1)
            c2 = ws.cell(row=2, column=metric_start, value=metric)
            c2.font = HEADER_FONT; c2.fill = DELTA_FILL; c2.alignment = CENTER
            for cc in range(metric_start, metric_start + n_pairs):
                ws.cell(row=2, column=cc).fill = DELTA_FILL
            for j, pn in enumerate(pair_names):
                style_header(ws.cell(row=3, column=metric_start + j, value=pn))
                ws.cell(row=3, column=metric_start + j).fill = DELTA_FILL
            col = metric_start + n_pairs
        for ri, row_data in enumerate(sorted_rows):
            for mi, metric in enumerate(delta_metrics):
                for j, pn in enumerate(pair_names):
                    key = f'{metric}_{pn}'
                    val = row_data.get(key)
                    c = ws.cell(row=4 + ri, column=start_col + mi * n_pairs + j,
                                value=float(val) if val is not None else None)
                    c.border = BORDER
                    if val is not None: c.number_format = '0.000000'
    ws.freeze_panes = 'A4'

# ============================================================================
# 主流程
# ============================================================================
def process_set(sdef, cfg):
    groups = []
    for mode in ('ls', 'eu'):
        for v in sdef['values']:
            groups.append({
                'name': f"{mode}_{sdef['group_fmt'].format(v=v)}",
                'base': sdef['dirs'][mode],
                'label': sdef['label_fmt'].format(v=v),  # 留 {r} 占位
            })
    phases = cfg['phases']
    out_path = os.path.join(cfg['results_root'], f"{sdef['name']}_matrix_汇总.xlsx")

    # ---- 加载（含 EMIP 标注）----
    ell, ea, mm = {}, {}, {}
    for g in groups:
        ell[g['name']], ea[g['name']], mm[g['name']] = {}, {}, {}
        for phase in phases:
            ell[g['name']][phase] = collect(g['base'], g['label'], phase, 'ellipse', cfg)
            ea[g['name']][phase] = collect(g['base'], g['label'], phase, 'edgeAngle', cfg)
            mm[g['name']][phase] = collect(g['base'], g['label'], phase, 'ME_MA', cfg)
            annotate_emip(ell[g['name']][phase])

    gnames = [g['name'] for g in groups]

    # ---- 分类 ----
    mc_ell, ic_ell = {}, {}
    mc_ea, ic_ea = {}, {}
    mc_mm = {}
    for g in gnames:
        mc_ell[g], ic_ell[g] = {}, {}
        mc_ea[g], ic_ea[g] = {}, {}
        mc_mm[g] = {}
        for phase in phases:
            mc_ell[g][phase], ic_ell[g][phase] = mc_ic(ell[g][phase], cfg)
            mc_ea[g][phase], ic_ea[g][phase] = mc_ic(ea[g][phase], cfg)
            mc_mm[g][phase] = mm[g][phase]  # ME_MA 导出仅含层1细胞

    # init 合并池（同 rep 跨组共享同一初始网络）
    ell_init_pool, ea_init_pool, mm_init_pool = [], [], []
    for g in gnames:
        ell_init_pool += ell[g]['init']
        ea_init_pool += ea[g]['init']
        mm_init_pool += mc_mm[g]['init']
    tway_pool = three_way(ell_init_pool, cfg)

    # ---- Delta + C1C2 + 边缘 Δ + Δρ ----
    all_pairs_data = []
    c1_c2_results = {}
    mm_delta = {}
    rho_delta = {}
    for g in gnames:
        delta = compute_delta_rows(ell[g]['init'], ell[g]['final'])
        mc_d, ic_d = mc_ic(delta, cfg)
        all_pairs_data.append((g, mc_d, ic_d))
        c1_c2_results[g] = fit_c1_c2(delta, cfg)
        mm_delta[g] = compute_mm_delta_rows(mc_mm[g]['init'], mc_mm[g]['final'])
        rho_delta[g] = compute_rho_delta_rows(ell[g]['init'], ell[g]['final'])

    # ---- 写 workbook ----
    wb = Workbook(); wb.remove(wb.active)

    # ===== ellipse 原始 =====
    ws = wb.create_sheet('ellipse')
    titles_raw, data_raw = [], []
    for g in gnames:
        for phase in phases:
            titles_raw += [f'{g}_{phase}_MC', f'{g}_{phase}_IC']
            data_raw += [mc_ell[g][phase], ic_ell[g][phase]]
    write_raw_block(ws, titles_raw, data_raw,
                    ['run', 'No.', 'a', 'b', 'mn', 'n', 'P', 'A', 'EMIP', 'rho', 'layer'])

    # ===== delta_detail =====
    ws = wb.create_sheet('delta_detail')
    write_delta_detail_block(ws, all_pairs_data)

    # ===== ellipse_统计 =====
    ws = wb.create_sheet('ellipse_统计')
    r = 1
    LBL = cfg['three_way']

    # Block A-1: mn 三分类（init 合并）
    ws.cell(row=r, column=1, value=f'Block A-1: mn 三分类 (MC/NC-MC/IC≥3, init 合并{len(gnames)}组×{len(cfg["runs"])}reps)').font = TITLE_FONT
    r += 1
    for j, h in enumerate(['分类', '均值', '标准差']): style_header(ws.cell(row=r, column=j + 1, value=h))
    r += 1
    for cat_idx, cat_name in enumerate(LBL):
        m, s = mean_std([row.get('mn') for row in tway_pool[cat_idx]])
        _write_cell(ws, r, 1, cat_name)
        _write_cell(ws, r, 2, m, '0.0000')
        _write_cell(ws, r, 3, s, '0.0000')
        r += 1
    r += 1

    # Block A-2: n/P/A/ρ（init 合并, final × 组）
    for col_key, short in [('n', 'n'), ('P', 'P'), ('A', 'A'), ('rho', 'rho(EMIP)')]:
        ws.cell(row=r, column=1, value=f'Block A-2-{short}: {short}').font = TITLE_FONT
        r += 1
        headers_a2 = ['分类', 'init_均值', 'init_标准差']
        for g in gnames:
            headers_a2 += [f'{g}_final_均值', f'{g}_final_标准差']
        for j, h in enumerate(headers_a2): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        for sub_label, mask_fn in [('MC', lambda rr: int(rr.get('layer', 0)) == cfg['mc_layer']),
                                    ('IC', lambda rr: int(rr.get('layer', 0)) >= cfg['mc_layer'] + 1)]:
            _write_cell(ws, r, 1, sub_label)
            col = 2
            m, s = mean_std([row.get(col_key) for row in ell_init_pool if mask_fn(row)])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
            for g in gnames:
                rows = [row for row in ell[g]['final'] if mask_fn(row)]
                m, s = mean_std([row.get(col_key) for row in rows])
                _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
                col += 2
            r += 1
        r += 1

    # Block B-0: n 边形分布（init 合并）
    ws.cell(row=r, column=1, value='Block B-0: n 边形分布 (init 合并, MC/IC)').font = TITLE_FONT
    r += 1
    for sub_label, mask_fn in [('MC', lambda rr: int(rr.get('layer', 0)) == cfg['mc_layer']),
                                ('IC', lambda rr: int(rr.get('layer', 0)) >= cfg['mc_layer'] + 1)]:
        rows = [row for row in ell_init_pool if mask_fn(row)]
        ws.cell(row=r, column=1, value=sub_label).font = Font(bold=True)
        r += 1
        headers = ['n值', '数量', '频率']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
        r += 1
        by_n = group_by_n(rows)
        total = sum(len(v) for v in by_n.values())
        for nv in sorted(by_n.keys()):
            cnt = len(by_n[nv])
            _write_cell(ws, r, 1, nv)
            _write_cell(ws, r, 2, cnt)
            _write_cell(ws, r, 3, f'{cnt/total:.1%}' if total else '0')
            r += 1
        r += 1

    # Block B: P/A/ρ 按 n 分组（全组 × 全阶段 × MC/IC）
    for col_key, short in [('P', 'P'), ('A', 'A'), ('rho', 'rho(EMIP)')]:
        ws.cell(row=r, column=1, value=f'Block B-{short}: {short} 按 n 分组').font = TITLE_FONT
        r += 1
        for g in gnames:
            for phase in phases:
                for sub_label, rows in [('MC', mc_ell[g][phase]), ('IC', ic_ell[g][phase])]:
                    ws.cell(row=r, column=1, value=f'{g}_{phase}_{sub_label}').font = Font(bold=True)
                    r += 1
                    headers = ['n值', f'{short}_均值', f'{short}_标准差']
                    for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
                    r += 1
                    by_n = group_by_n(rows)
                    for nv in sorted(by_n.keys()):
                        vals = [float(row[col_key]) for row in by_n[nv] if row.get(col_key) is not None]
                        m, s = mean_std(vals)
                        _write_cell(ws, r, 1, nv)
                        _write_cell(ws, r, 2, m, '0.0000')
                        _write_cell(ws, r, 3, s, '0.0000')
                        r += 1
                    r += 1
            r += 1

    # Block C: Delta 按 n
    r = _write_delta_block_c(ws, r, 'Block C: Delta 按 n', all_pairs_data,
                             ['ΔP', 'ΔA', 'ΔSI', 'ΔEavg'])

    # Block D: C1/C2
    ws.cell(row=r, column=1, value='Block D: C1/C2 拟合 (final-initial)').font = TITLE_FONT
    r += 1
    headers = ['组', '参数', 'MC', 'IC']
    for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
    r += 1
    for g in gnames:
        results = c1_c2_results[g]
        for param_name, key in [('C1', 'C1'), ('C2', 'C2'), ('RMSE', 'RMSE'),
                                ('R2_base', 'R2_0'), ('R2_corr', 'R2_1'),
                                ('F', 'F'), ('p_F', 'p_F'), ('dAIC', 'dAIC'),
                                ('C1_修正', 'C1_c'), ('C2_修正', 'C2_c'),
                                ('C2:C1_修正', 'C_ratio_c'), ('漂移(类均值ΔA)', 'drift'),
                                ('细胞数', 'n_cells')]:
            _write_cell(ws, r, 1, g)
            _write_cell(ws, r, 2, param_name)
            for ci, label in enumerate(['MC', 'IC']):
                val = results.get(label, {}).get(key, 0)
                fmt = '0.00E+00' if key == 'p_F' else ('0.000000' if isinstance(val, float) else None)
                _write_cell(ws, r, 3 + ci, int(val) if key == 'n_cells' else val, fmt)
            r += 1
    r += 1

    # ===== edgeAngle 原始 =====
    ws = wb.create_sheet('edgeAngle')
    titles_ea, data_ea = [], []
    for g in gnames:
        for phase in phases:
            titles_ea += [f'{g}_{phase}_MC', f'{g}_{phase}_IC']
            data_ea += [mc_ea[g][phase], ic_ea[g][phase]]
    write_raw_block(ws, titles_ea, data_ea,
                    ['run', 'No.', 'n_ea', 'mn', 'alpha', 'edge1', 'layer'])

    # ===== edgeAngle_统计 =====
    ws = wb.create_sheet('edgeAngle_统计')
    r = 1
    for col_key, label in [('alpha', '内角[度]'), ('edge1', '夹边1')]:
        ws.cell(row=r, column=1, value=f'Block A: 整体 ({label}, init 合并)').font = TITLE_FONT
        r += 1
        headers = ['分类', 'init_均值', 'init_标准差']
        for g in gnames:
            headers += [f'{g}_final_均值', f'{g}_final_标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        for sub_label, mask_fn in [('MC', lambda rr: int(rr.get('layer', 0)) == cfg['mc_layer']),
                                    ('IC', lambda rr: int(rr.get('layer', 0)) >= cfg['mc_layer'] + 1)]:
            _write_cell(ws, r, 1, sub_label)
            col = 2
            m, s = mean_std([row.get(col_key) for row in ea_init_pool if mask_fn(row)])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
            for g in gnames:
                rows = [row for row in ea[g]['final'] if mask_fn(row)]
                m, s = mean_std([row.get(col_key) for row in rows])
                _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
                col += 2
            r += 1
        r += 1
    # 分布块
    groups_ea = {'init_MC': [row for row in ea_init_pool if int(row.get('layer', 0)) == cfg['mc_layer']],
                 'init_IC': [row for row in ea_init_pool if int(row.get('layer', 0)) >= cfg['mc_layer'] + 1]}
    for g in gnames:
        for sub_label, rows in [('MC', mc_ea[g]['final']), ('IC', ic_ea[g]['final'])]:
            groups_ea[f'{g}_final_{sub_label}'] = rows
    r = _write_dist_alt(ws, r, 'Block B: 边长分布 (edge1)', groups_ea, 'edge1',
                        length_bin, cfg['length_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block C: 角度分布 (alpha, 单位: 度)', groups_ea, 'alpha',
                        angle_bin, cfg['angle_labels'], cfg)

    # ===== ME_MA 原始 =====
    ws = wb.create_sheet('ME_MA')
    titles_mm, data_mm = [], []
    for g in gnames:
        for phase in phases:
            titles_mm += [f'{g}_{phase}_MC']
            data_mm += [mc_mm[g][phase]]
    write_raw_block(ws, titles_mm, data_mm,
                    ['run', 'No.', 'ME', 'MA1', 'MA2', 'layer'])

    # ===== ME_MA_统计 =====
    ws = wb.create_sheet('ME_MA_统计')
    r = 1
    for col_key, label in [('ME', 'ME'), ('MA1', 'MA1'), ('MA2', 'MA2')]:
        ws.cell(row=r, column=1, value=f'Block A: 整体 ({label}, init 合并)').font = TITLE_FONT
        r += 1
        headers = ['init_均值', 'init_标准差']
        for g in gnames:
            headers += [f'{g}_final_均值', f'{g}_final_标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        col = 1
        m, s = mean_std([row.get(col_key) for row in mm_init_pool])
        _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
        col += 2
        for g in gnames:
            rows = mc_mm[g]['final']
            m, s = mean_std([row.get(col_key) for row in rows])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
        r += 1
    groups_mm = {'init_MC': mm_init_pool}
    for g in gnames:
        groups_mm[f'{g}_final_MC'] = mc_mm[g]['final']
    r = _write_dist_alt(ws, r, 'Block B: ME 分布', groups_mm, 'ME',
                        length_bin, cfg['length_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block C: MA1 分布 (单位: 度)', groups_mm, 'MA1',
                        angle_bin, cfg['angle_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block D: MA2 分布 (单位: 度)', groups_mm, 'MA2',
                        angle_bin, cfg['angle_labels'], cfg)

    # Block E: ΔME/ΔMA1/ΔMA2 按组（边缘参数变化）
    ws.cell(row=r, column=1, value='Block E: ΔME/ΔMA1/ΔMA2 (final-init, 逐细胞匹配)').font = TITLE_FONT
    r += 1
    headers = ['组', '指标', '均值', '标准差', '细胞数']
    for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
    r += 1
    for g in gnames:
        for key in ('ΔME', 'ΔMA1', 'ΔMA2'):
            m, s = mean_std([row.get(key) for row in mm_delta[g]])
            _write_cell(ws, r, 1, g)
            _write_cell(ws, r, 2, key)
            _write_cell(ws, r, 3, m, '0.0000')
            _write_cell(ws, r, 4, s, '0.0000')
            _write_cell(ws, r, 5, len(mm_delta[g]))
            r += 1
    r += 1

    # ===== EMIP_按n（本脚本新增核心）=====
    ws = wb.create_sheet('EMIP_按n')
    r = 1
    # Block A: ρ 按 n（组 × MC/IC × init/final）
    ws.cell(row=r, column=1, value='Block A: EMIP 接近度 ρ = A/EMIP 按 n 分组（组 × MC/IC × init/final；ρ→1 越接近 EMIP）').font = TITLE_FONT
    r += 1
    for g in gnames:
        ws.cell(row=r, column=1, value=g).font = Font(bold=True)
        r += 1
        headers = ['n值',
                   'MC_init_均值', 'MC_init_标准差',
                   'MC_final_均值', 'MC_final_标准差',
                   'IC_init_均值', 'IC_init_标准差',
                   'IC_final_均值', 'IC_final_标准差',
                   'MC_细胞数', 'IC_细胞数']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
        r += 1
        by_n = {}
        for phase in phases:
            for row in ell[g][phase]:
                by_n.setdefault(int(row.get('n', 0)), {}).setdefault(phase, []).append(row)
        for nv in sorted(by_n.keys()):
            _write_cell(ws, r, 1, nv)
            col = 2
            for grp_label in ('MC', 'IC'):
                for phase in phases:
                    rows = [x for x in by_n[nv].get(phase, [])
                            if (int(x.get('layer', 0)) == cfg['mc_layer']) == (grp_label == 'MC')
                            and int(x.get('layer', 0)) != 0]
                    m, s = mean_std([x.get('rho') for x in rows])
                    _write_cell(ws, r, col, m, '0.0000')
                    _write_cell(ws, r, col + 1, s, '0.0000')
                    col += 2
            mc_cnt = len([x for x in by_n[nv].get('final', []) if int(x.get('layer', 0)) == cfg['mc_layer']])
            ic_cnt = len([x for x in by_n[nv].get('final', []) if int(x.get('layer', 0)) >= cfg['mc_layer'] + 1])
            _write_cell(ws, r, col, mc_cnt)
            _write_cell(ws, r, col + 1, ic_cnt)
            r += 1
        r += 1

    # Block B: Δρ 逐细胞匹配按 n（MC/IC × 组）
    rho_pairs = [(g, mc_ic(rho_delta[g], cfg)[0], mc_ic(rho_delta[g], cfg)[1]) for g in gnames]
    r = _write_delta_block_c(ws, r, 'Block B: Δρ = ρ(final)−ρ(init) 逐细胞匹配按 n (MC/IC)', rho_pairs, ['Δrho'])

    # Block C: EMIP 面积按 n（final, MC/IC × 组）
    ws.cell(row=r, column=1, value='Block C: EMIP 面积按 n 分组 (final)').font = TITLE_FONT
    r += 1
    for g in gnames:
        ws.cell(row=r, column=1, value=g).font = Font(bold=True)
        r += 1
        headers = ['n值', 'MC_均值', 'MC_标准差', 'IC_均值', 'IC_标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
        r += 1
        by_n = group_by_n(ell[g]['final'])
        for nv in sorted(by_n.keys()):
            _write_cell(ws, r, 1, nv)
            col = 2
            for grp_label in ('MC', 'IC'):
                rows = [x for x in by_n[nv]
                        if (int(x.get('layer', 0)) == cfg['mc_layer']) == (grp_label == 'MC')]
                m, s = mean_std([x.get('EMIP') for x in rows])
                _write_cell(ws, r, col, m, '0.0000')
                _write_cell(ws, r, col + 1, s, '0.0000')
                col += 2
            r += 1
        r += 1

    # 列宽
    for ws in wb.worksheets:
        for cc in range(1, ws.max_column + 1):
            ws.column_dimensions[get_column_letter(cc)].width = 14

    wb.save(out_path)
    print(f'  Saved: {out_path}')

    # ---- 跨组对比 ----
    generate_mode_summary(cfg, sdef, gnames, c1_c2_results, ic_ea, mc_mm, ell)


def generate_mode_summary(cfg, sdef, gnames, c1_c2_results, ic_ea, mc_mm, ell):
    """跨组关键指标对比（含 EMIP ρ 与按 n 的 ρ）。"""
    out_path = os.path.join(cfg['results_root'], f"{sdef['name']}_模式对比.xlsx")
    wb = Workbook(); wb.remove(wb.active)
    ws = wb.create_sheet('模式对比')
    headers = ['组', 'C1_MC', 'C1_IC', 'C2_MC', 'C2_IC',
               'RMSE_MC', 'RMSE_IC', 'R2_base_MC', 'R2_base_IC',
               'R2_corr_MC', 'R2_corr_IC', 'p_F_MC', 'p_F_IC',
               'dAIC_MC', 'dAIC_IC', '细胞数_MC', '细胞数_IC',
               'IC_内角final_均值', 'IC_内角final_标准差',
               'MC_ME_final_均值', 'MC_MA1_final_均值', 'MC_MA2_final_均值',
               'ρ_MC_final_均值', 'ρ_MC_final_标准差',
               'ρ_IC_final_均值', 'ρ_IC_final_标准差']
    for nv in cfg['rho_n_values']:
        headers += [f'ρ_n{nv}_MC_均值', f'ρ_n{nv}_MC_标准差',
                    f'ρ_n{nv}_IC_均值', f'ρ_n{nv}_IC_标准差']
    headers += ['C1_修正_MC', 'C1_修正_IC', 'C2_修正_MC', 'C2_修正_IC',
                'C2:C1_修正_MC', 'C2:C1_修正_IC', '漂移_MC', '漂移_IC']
    for cc in range(1, len(headers) + 1):
        ws.column_dimensions[get_column_letter(cc)].width = 16
    for j, h in enumerate(headers): style_header(ws.cell(row=1, column=j + 1, value=h))
    r = 2
    for g in gnames:
        res = c1_c2_results[g]
        _write_cell(ws, r, 1, g)
        for ci, key in enumerate(['C1', 'C2', 'RMSE', 'R2_0', 'R2_1', 'p_F', 'dAIC']):
            for li, label in enumerate(['MC', 'IC']):
                val = res.get(label, {}).get(key, 0)
                fmt = '0.00E+00' if key == 'p_F' else '0.000000'
                _write_cell(ws, r, 2 + ci * 2 + li, val, fmt)
        for li, label in enumerate(['MC', 'IC']):
            val = res.get(label, {}).get('n_cells', 0)
            _write_cell(ws, r, 2 + 7 * 2 + li, int(val))
        m, s = mean_std([row.get('alpha') for row in ic_ea[g]['final']])
        _write_cell(ws, r, 18, m, '0.0000'); _write_cell(ws, r, 19, s, '0.0000')
        m1, _ = mean_std([row.get('ME') for row in mc_mm[g]['final']])
        ma1, _ = mean_std([row.get('MA1') for row in mc_mm[g]['final']])
        ma2, _ = mean_std([row.get('MA2') for row in mc_mm[g]['final']])
        _write_cell(ws, r, 20, m1, '0.0000')
        _write_cell(ws, r, 21, ma1, '0.0000')
        _write_cell(ws, r, 22, ma2, '0.0000')
        for (grp, base_col) in [('MC', 23), ('IC', 25)]:
            rows = [row for row in ell[g]['final']
                    if (int(row.get('layer', 0)) == cfg['mc_layer']) == (grp == 'MC')
                    and int(row.get('layer', 0)) != 0]
            m, s = mean_std([row.get('rho') for row in rows])
            _write_cell(ws, r, base_col, m, '0.0000')
            _write_cell(ws, r, base_col + 1, s, '0.0000')
        # EMIP 接近度按 n 分列（MC/IC 各 均值|标准差）
        col = 27
        for nv in cfg['rho_n_values']:
            for grp_label in ('MC', 'IC'):
                rows = [row for row in ell[g]['final']
                        if int(row.get('n', 0)) == nv
                        and (int(row.get('layer', 0)) == cfg['mc_layer']) == (grp_label == 'MC')
                        and int(row.get('layer', 0)) != 0]
                m, s = mean_std([row.get('rho') for row in rows])
                _write_cell(ws, r, col, m, '0.0000')
                _write_cell(ws, r, col + 1, s, '0.0000')
                col += 2
        # 基于修正数据的 C1/C2（V2：扣除类均值漂移）
        base = 27 + 4 * len(cfg['rho_n_values'])
        for ci, key in enumerate(['C1_c', 'C2_c', 'C_ratio_c', 'drift']):
            for li, label in enumerate(['MC', 'IC']):
                val = res.get(label, {}).get(key)
                fmt = '0.0000' if key == 'C_ratio_c' else '0.000000'
                _write_cell(ws, r, base + ci * 2 + li, val, fmt)
        r += 1
    wb.save(out_path)
    print(f'  Saved: {out_path}')

# ============================================================================
# 入口
# ============================================================================
if __name__ == '__main__':
    cfg = CONFIG
    for sdef in cfg['sets']:
        print(f"实验集: {sdef['name']}（{sdef['dim']} 扫描，组 = 模式×{sdef['dim']}）")
        process_set(sdef, cfg)
        print('-' * 50)
    print('ALL DONE!')
