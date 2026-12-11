# -*- coding: utf-8 -*-
"""
_summarize_switch_matrix.py — 开关组合矩阵批量退火数据汇总（纯 openpyxl + numpy）。

参考 _summarize_data.py 同构改写。与旧脚本的差异：
  - 数据布局: data/{label}/{label}_{phase}_{type}.xlsx，
    label = grid1_{combo}_rep{r}（batch_switch_matrix.py 的输出）
  - 组变量 = 开关组合 M{m}_G{g}（边缘顶点参与 × 内角平方和守卫，4 种），
    替代旧脚本的 λ；组内 10 个 rep
  - 列名为英文（界面默认语言已改英语），映射见 CONFIG['col_map']
  - 内角/边缘角已确认为度，无弧度转换
  - 同 rep 跨组合共享同一初始网络，init 数据内容跨组合完全相同
  - 新增 Block E: ΔME/ΔMA1/ΔMA2 按组合（量化边缘开关对边缘细胞的影响）

输出:
  data/grid1_switch_matrix_汇总.xlsx   （单网络全部分析块）
  data/switch_matrix_组合对比.xlsx     （跨组合关键指标对比，替代旧跨 net C1_C2 对比）

运行: .venv\\Scripts\\python.exe _summarize_switch_matrix.py
"""
import os, sys
import numpy as np
from scipy import stats
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

# ============================================================================
# CONFIG
# ============================================================================
CONFIG = {
    # ---- 路径 ----
    'base_dir': 'data',
    'net': 'grid1',
    'runs': list(range(10)),             # rep 编号列表（rep0..rep9）

    # ---- 开关组合（边缘顶点参与 M × 内角平方和守卫 G）----
    'combos': ['M1_G1', 'M1_G0', 'M0_G1', 'M0_G0'],

    # ---- 迭代阶段 ----
    'phases': ['init', 'final'],

    # ---- 文件类型（annealing GUI 导出的三种 xlsx）----
    'file_types': ['ellipse', 'edgeAngle', 'ME_MA'],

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
    # 把英文列名映射为内部 key
    return [{cm.get(h, h): row[j] for j, h in enumerate(header)} for row in rows[1:]]

def collect(combo, phase, typ, cfg):
    """汇总某组合某阶段某类型的全部 run 数据。
    文件: {base}/{net}_{combo}_rep{r}/{net}_{combo}_rep{r}_{phase}_{typ}.xlsx"""
    base, net, runs = cfg['base_dir'], cfg['net'], cfg['runs']
    frames = []
    for rep in runs:
        label = f'{net}_{combo}_rep{rep}'
        path = os.path.join(base, label, f'{label}_{phase}_{typ}.xlsx')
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
        results[label] = {'C1': c1, 'C2': best_c2, 'RMSE': best_rmse,
                           'n_cells': n_sub, 'An': An, 'details': sub,
                           'R2_0': r2_0, 'R2_1': r2_1,
                           'F': f_stat, 'p_F': p_f, 'dAIC': float(aic1 - aic0)}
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

def _write_delta_block_c(ws, start_r, title, all_pairs_data):
    ws.cell(row=start_r, column=1, value=title).font = TITLE_FONT
    r = start_r + 1
    delta_metrics = ['ΔP', 'ΔA', 'ΔSI', 'ΔEavg']
    pair_names = [p[0] for p in all_pairs_data]
    for (mc_label, rows_list) in [('MC', [p[1] for p in all_pairs_data]),
                                   ('IC', [p[2] for p in all_pairs_data])]:
        for metric in delta_metrics:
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
def process(base, cfg):
    net = cfg['net']
    combos = cfg['combos']
    phases = cfg['phases']
    out_path = os.path.join(base, f'{net}_switch_matrix_汇总.xlsx')

    # ---- 加载 ----
    ell, ea, mm = {}, {}, {}
    for combo in combos:
        ell[combo], ea[combo], mm[combo] = {}, {}, {}
        for phase in phases:
            ell[combo][phase] = collect(combo, phase, 'ellipse', cfg)
            ea[combo][phase] = collect(combo, phase, 'edgeAngle', cfg)
            mm[combo][phase] = collect(combo, phase, 'ME_MA', cfg)

    # ---- 分类 ----
    mc_ell, ic_ell = {}, {}
    mc_ea, ic_ea = {}, {}
    mc_mm = {}
    for combo in combos:
        mc_ell[combo], ic_ell[combo] = {}, {}
        mc_ea[combo], ic_ea[combo] = {}, {}
        mc_mm[combo] = {}
        for phase in phases:
            mc_ell[combo][phase], ic_ell[combo][phase] = mc_ic(ell[combo][phase], cfg)
            mc_ea[combo][phase], ic_ea[combo][phase] = mc_ic(ea[combo][phase], cfg)
            mc_mm[combo][phase] = mm[combo][phase]  # ME_MA 导出仅含层1细胞

    # init 合并池（同 rep 跨组合共享同一初始网络，数值与仅用 10 个初始网络等价）
    ell_init_pool, ea_init_pool, mm_init_pool = [], [], []
    for combo in combos:
        ell_init_pool += ell[combo]['init']
        ea_init_pool += ea[combo]['init']
        mm_init_pool += mc_mm[combo]['init']
    tway_pool = three_way(ell_init_pool, cfg)

    # ---- Delta + C1C2 + 边缘 Δ ----
    all_pairs_data = []
    c1_c2_results = {}
    mm_delta = {}
    for combo in combos:
        delta = compute_delta_rows(ell[combo]['init'], ell[combo]['final'])
        mc_d, ic_d = mc_ic(delta, cfg)
        all_pairs_data.append((combo, mc_d, ic_d))
        c1_c2_results[combo] = fit_c1_c2(delta, cfg)
        mm_delta[combo] = compute_mm_delta_rows(mc_mm[combo]['init'], mc_mm[combo]['final'])

    # ---- 写 workbook ----
    wb = Workbook(); wb.remove(wb.active)

    # ===== ellipse 原始 =====
    ws = wb.create_sheet('ellipse')
    titles_raw, data_raw = [], []
    for combo in combos:
        for phase in phases:
            titles_raw += [f'{combo}_{phase}_MC', f'{combo}_{phase}_IC']
            data_raw += [mc_ell[combo][phase], ic_ell[combo][phase]]
    write_raw_block(ws, titles_raw, data_raw,
                    ['run', 'No.', 'a', 'b', 'mn', 'n', 'P', 'A', 'layer'])

    # ===== delta_detail =====
    ws = wb.create_sheet('delta_detail')
    write_delta_detail_block(ws, all_pairs_data)

    # ===== ellipse_统计 =====
    ws = wb.create_sheet('ellipse_统计')
    r = 1
    LBL = cfg['three_way']

    # Block A-1: mn 三分类（init 合并）
    ws.cell(row=r, column=1, value=f'Block A-1: mn 三分类 (MC/NC-MC/IC≥3, init 合并{len(combos)}组合×{len(cfg["runs"])}reps)').font = TITLE_FONT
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

    # Block A-2: n/P/A（init 合并, final × 组合）
    for col_key, short in [('n', 'n'), ('P', 'P'), ('A', 'A')]:
        ws.cell(row=r, column=1, value=f'Block A-2-{short}: {short}').font = TITLE_FONT
        r += 1
        headers_a2 = ['分类', 'init_均值', 'init_标准差']
        for combo in combos:
            headers_a2 += [f'{combo}_final_均值', f'{combo}_final_标准差']
        for j, h in enumerate(headers_a2): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        for sub_label, mask_fn in [('MC', lambda rr: int(rr.get('layer', 0)) == cfg['mc_layer']),
                                    ('IC', lambda rr: int(rr.get('layer', 0)) >= cfg['mc_layer'] + 1)]:
            _write_cell(ws, r, 1, sub_label)
            col = 2
            m, s = mean_std([row.get(col_key) for row in ell_init_pool if mask_fn(row)])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
            for combo in combos:
                rows = [row for row in ell[combo]['final'] if mask_fn(row)]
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

    # Block B: P/A 按 n 分组（全组合 × 全阶段 × MC/IC）
    for col_key, short in [('P', 'P'), ('A', 'A')]:
        ws.cell(row=r, column=1, value=f'Block B-{short}: {short} 按 n 分组').font = TITLE_FONT
        r += 1
        for combo in combos:
            for phase in phases:
                for sub_label, rows in [('MC', mc_ell[combo][phase]), ('IC', ic_ell[combo][phase])]:
                    ws.cell(row=r, column=1, value=f'{combo}_{phase}_{sub_label}').font = Font(bold=True)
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
    r = _write_delta_block_c(ws, r, 'Block C: Delta 按 n', all_pairs_data)

    # Block D: C1/C2
    ws.cell(row=r, column=1, value='Block D: C1/C2 拟合 (final-initial)').font = TITLE_FONT
    r += 1
    headers = ['组合', '参数', 'MC', 'IC']
    for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
    r += 1
    for combo in combos:
        results = c1_c2_results[combo]
        for param_name, key in [('C1', 'C1'), ('C2', 'C2'), ('RMSE', 'RMSE'),
                                ('R2_base', 'R2_0'), ('R2_corr', 'R2_1'),
                                ('F', 'F'), ('p_F', 'p_F'), ('dAIC', 'dAIC'),
                                ('细胞数', 'n_cells')]:
            _write_cell(ws, r, 1, combo)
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
    for combo in combos:
        for phase in phases:
            titles_ea += [f'{combo}_{phase}_MC', f'{combo}_{phase}_IC']
            data_ea += [mc_ea[combo][phase], ic_ea[combo][phase]]
    write_raw_block(ws, titles_ea, data_ea,
                    ['run', 'No.', 'n_ea', 'mn', 'alpha', 'edge1', 'layer'])

    # ===== edgeAngle_统计 =====
    ws = wb.create_sheet('edgeAngle_统计')
    r = 1
    for col_key, label in [('alpha', '内角[度]'), ('edge1', '夹边1')]:
        ws.cell(row=r, column=1, value=f'Block A: 整体 ({label}, init 合并)').font = TITLE_FONT
        r += 1
        headers = ['分类', 'init_均值', 'init_标准差']
        for combo in combos:
            headers += [f'{combo}_final_均值', f'{combo}_final_标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        for sub_label, mask_fn in [('MC', lambda rr: int(rr.get('layer', 0)) == cfg['mc_layer']),
                                    ('IC', lambda rr: int(rr.get('layer', 0)) >= cfg['mc_layer'] + 1)]:
            _write_cell(ws, r, 1, sub_label)
            col = 2
            m, s = mean_std([row.get(col_key) for row in ea_init_pool if mask_fn(row)])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
            for combo in combos:
                rows = [row for row in ea[combo]['final'] if mask_fn(row)]
                m, s = mean_std([row.get(col_key) for row in rows])
                _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
                col += 2
            r += 1
        r += 1
    # 分布块
    groups_ea = {'init_MC': [row for row in ea_init_pool if int(row.get('layer', 0)) == cfg['mc_layer']],
                 'init_IC': [row for row in ea_init_pool if int(row.get('layer', 0)) >= cfg['mc_layer'] + 1]}
    for combo in combos:
        for sub_label, rows in [('MC', mc_ea[combo]['final']), ('IC', ic_ea[combo]['final'])]:
            groups_ea[f'{combo}_final_{sub_label}'] = rows
    r = _write_dist_alt(ws, r, 'Block B: 边长分布 (edge1)', groups_ea, 'edge1',
                        length_bin, cfg['length_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block C: 角度分布 (alpha, 单位: 度)', groups_ea, 'alpha',
                        angle_bin, cfg['angle_labels'], cfg)

    # ===== ME_MA 原始 =====
    ws = wb.create_sheet('ME_MA')
    titles_mm, data_mm = [], []
    for combo in combos:
        for phase in phases:
            titles_mm += [f'{combo}_{phase}_MC']
            data_mm += [mc_mm[combo][phase]]
    write_raw_block(ws, titles_mm, data_mm,
                    ['run', 'No.', 'ME', 'MA1', 'MA2', 'layer'])

    # ===== ME_MA_统计 =====
    ws = wb.create_sheet('ME_MA_统计')
    r = 1
    for col_key, label in [('ME', 'ME'), ('MA1', 'MA1'), ('MA2', 'MA2')]:
        ws.cell(row=r, column=1, value=f'Block A: 整体 ({label}, init 合并)').font = TITLE_FONT
        r += 1
        headers = ['init_均值', 'init_标准差']
        for combo in combos:
            headers += [f'{combo}_final_均值', f'{combo}_final_标准差']
        for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j + 1, value=h))
        r += 1
        col = 1
        m, s = mean_std([row.get(col_key) for row in mm_init_pool])
        _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
        col += 2
        for combo in combos:
            rows = mc_mm[combo]['final']
            m, s = mean_std([row.get(col_key) for row in rows])
            _write_cell(ws, r, col, m, '0.0000'); _write_cell(ws, r, col + 1, s, '0.0000')
            col += 2
        r += 1
    groups_mm = {'init_MC': mm_init_pool}
    for combo in combos:
        groups_mm[f'{combo}_final_MC'] = mc_mm[combo]['final']
    r = _write_dist_alt(ws, r, 'Block B: ME 分布', groups_mm, 'ME',
                        length_bin, cfg['length_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block C: MA1 分布 (单位: 度)', groups_mm, 'MA1',
                        angle_bin, cfg['angle_labels'], cfg)
    r = _write_dist_alt(ws, r, 'Block D: MA2 分布 (单位: 度)', groups_mm, 'MA2',
                        angle_bin, cfg['angle_labels'], cfg)

    # Block E: ΔME/ΔMA1/ΔMA2 按组合（本实验核心：边缘开关效果）
    ws.cell(row=r, column=1, value='Block E: ΔME/ΔMA1/ΔMA2 (final-init, 逐细胞匹配)').font = TITLE_FONT
    r += 1
    headers = ['组合', '指标', '均值', '标准差', '细胞数']
    for j, h in enumerate(headers): style_header(ws.cell(row=r, column=j+1, value=h))
    r += 1
    for combo in combos:
        for key in ('ΔME', 'ΔMA1', 'ΔMA2'):
            m, s = mean_std([row.get(key) for row in mm_delta[combo]])
            _write_cell(ws, r, 1, combo)
            _write_cell(ws, r, 2, key)
            _write_cell(ws, r, 3, m, '0.0000')
            _write_cell(ws, r, 4, s, '0.0000')
            _write_cell(ws, r, 5, len(mm_delta[combo]))
            r += 1
    r += 1

    # 列宽
    for ws in wb.worksheets:
        for cc in range(1, ws.max_column + 1):
            ws.column_dimensions[get_column_letter(cc)].width = 14

    wb.save(out_path)
    print(f'  Saved: {out_path}')

    # ---- 跨组合对比 ----
    generate_combo_summary(base, cfg, c1_c2_results,
                           ic_ea, mc_mm, ell, mc_ell)


def generate_combo_summary(base, cfg, c1_c2_results, ic_ea, mc_mm, ell, mc_ell):
    """跨组合关键指标对比（替代旧跨 net C1_C2 对比，本实验只有 grid1 一个网络）。"""
    out_path = os.path.join(base, 'switch_matrix_组合对比.xlsx')
    wb = Workbook(); wb.remove(wb.active)
    ws = wb.create_sheet('组合对比')
    headers = ['组合', 'C1_MC', 'C1_IC', 'C2_MC', 'C2_IC',
               'RMSE_MC', 'RMSE_IC', 'R2_base_MC', 'R2_base_IC',
               'R2_corr_MC', 'R2_corr_IC', 'p_F_MC', 'p_F_IC',
               'dAIC_MC', 'dAIC_IC', '细胞数_MC', '细胞数_IC',
               'IC_内角final_均值', 'IC_内角final_标准差',
               'MC_ME_final_均值', 'MC_MA1_final_均值', 'MC_MA2_final_均值']
    for cc in range(1, len(headers) + 1):
        ws.column_dimensions[get_column_letter(cc)].width = 16
    for j, h in enumerate(headers): style_header(ws.cell(row=1, column=j + 1, value=h))
    r = 2
    for combo in cfg['combos']:
        res = c1_c2_results[combo]
        _write_cell(ws, r, 1, combo)
        for ci, key in enumerate(['C1', 'C2', 'RMSE', 'R2_0', 'R2_1', 'p_F', 'dAIC']):
            for li, label in enumerate(['MC', 'IC']):
                val = res.get(label, {}).get(key, 0)
                fmt = '0.00E+00' if key == 'p_F' else '0.000000'
                _write_cell(ws, r, 2 + ci * 2 + li, val, fmt)
        for li, label in enumerate(['MC', 'IC']):
            val = res.get(label, {}).get('n_cells', 0)
            _write_cell(ws, r, 2 + 7 * 2 + li, int(val))
        m, s = mean_std([row.get('alpha') for row in ic_ea[combo]['final']])
        _write_cell(ws, r, 18, m, '0.0000'); _write_cell(ws, r, 19, s, '0.0000')
        m1, _ = mean_std([row.get('ME') for row in mc_mm[combo]['final']])
        ma1, _ = mean_std([row.get('MA1') for row in mc_mm[combo]['final']])
        ma2, _ = mean_std([row.get('MA2') for row in mc_mm[combo]['final']])
        _write_cell(ws, r, 20, m1, '0.0000')
        _write_cell(ws, r, 21, ma1, '0.0000')
        _write_cell(ws, r, 22, ma2, '0.0000')
        r += 1
    wb.save(out_path)
    print(f'Saved: {out_path}')

# ============================================================================
# 入口
# ============================================================================
if __name__ == '__main__':
    cfg = CONFIG
    base = cfg['base_dir']
    print(f'网络: {cfg["net"]}')
    print(f'组合: {cfg["combos"]}')
    print(f'Rep 范围: {cfg["runs"][0]}-{cfg["runs"][-1]}')
    print('-' * 50)
    process(base, cfg)
    print('-' * 50)
    print('ALL DONE!')
