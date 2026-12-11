# -*- coding: utf-8 -*-
"""
_area_shift_recovery.py — 面积漂移修正：平均面积变化幅度 C 修正 A(n)，检验 n=5/n=6 能否找回。

背景：退火使 MC 平均面积增大、IC 平均面积减小，A(n) 数据点整体漂移。
方案（每组逐细胞匹配 ΔA = A_final − A_init，A* = A_final − C）：
  V0: C=0（不修正，基线）
  V1: C = mean(ΔA)（全细胞均值，面积守恒下≈0，对照）
  V2: C = mean(ΔA|MC)（若 MC）/ mean(ΔA|IC)（若 IC）——主方案：分类平均变化幅度
  V3: C = mean(ΔA|同 n)——按 n 均值，上限参考（必然完全找回）
评价：A(n) 对照表（init/V0/V1/V2/V3）、偏离与找回率 R(n)=1−|A*−A_init|/|A_final−A_init|、
      Lewis 线性拟合（斜率/截距/R²）对比；全细胞与 IC-only 两种口径。

输出：results/mu_面积修正找回.xlsx、results/lam_面积修正找回.xlsx
运行: .venv\\Scripts\\python.exe _area_shift_recovery.py
"""
import os
import numpy as np
from openpyxl import Workbook
from openpyxl.utils import get_column_letter

import _summarize_mu_emip as SM   # 复用 CONFIG / collect / 样式 / 写入助手

FMT = '0.0000'

# ============================================================================
# 组装
# ============================================================================
def matched_pairs(base, label, cfg):
    """返回 [(init_row, final_row)] 逐细胞匹配列表。"""
    init = SM.collect(base, label, 'init', 'ellipse', cfg)
    final = SM.collect(base, label, 'final', 'ellipse', cfg)
    imap = {(int(r['run']), int(r['No.'])): r for r in init}
    fmap = {(int(r['run']), int(r['No.'])): r for r in final}
    keys = sorted(set(imap.keys()) & set(fmap.keys()))
    return [(imap[k], fmap[k]) for k in keys]

def variant_areas(pairs, cfg):
    """对一组匹配细胞计算各修正档的 A*。返回 (cells, cvals)。
    cells: [{'n','layer','A_init','A_final','A_v1','A_v2','A_v3'}]"""
    mc_layer = cfg['mc_layer']
    d_all = [float(f['A']) - float(i['A']) for i, f in pairs]
    d_mc = [float(f['A']) - float(i['A']) for i, f in pairs
            if int(i.get('layer', 0)) == mc_layer]
    d_ncmc = [float(f['A']) - float(i['A']) for i, f in pairs
              if int(i.get('layer', 0)) == mc_layer + 1]
    d_ic = [float(f['A']) - float(i['A']) for i, f in pairs
            if int(i.get('layer', 0)) >= mc_layer + 1]
    d_ic3 = [float(f['A']) - float(i['A']) for i, f in pairs
             if int(i.get('layer', 0)) >= mc_layer + 2]
    d_n = {}
    for i, f in pairs:
        d_n.setdefault(int(i.get('n', 0)), []).append(float(f['A']) - float(i['A']))
    c_all = float(np.mean(d_all)) if d_all else 0.0
    c_mc = float(np.mean(d_mc)) if d_mc else 0.0
    c_ncmc = float(np.mean(d_ncmc)) if d_ncmc else 0.0
    c_ic = float(np.mean(d_ic)) if d_ic else 0.0
    c_ic3 = float(np.mean(d_ic3)) if d_ic3 else 0.0
    c_n = {k: float(np.mean(v)) for k, v in d_n.items()}
    cells = []
    for i, f in pairs:
        Ai = float(i['A']); Af = float(f['A'])
        nv = int(i.get('n', 0))
        is_mc = int(i.get('layer', 0)) == mc_layer
        cells.append({'n': nv,
                      'layer': int(i.get('layer', 0)),
                      'A_init': Ai,
                      'A_final': Af,
                      'A_v1': Af - c_all,
                      'A_v2': Af - (c_mc if is_mc else c_ic),
                      'A_v3': Af - c_n.get(nv, 0.0)})
    cvals = {'C_V1': c_all, 'C_MC': c_mc, 'C_NCMC': c_ncmc,
             'C_IC': c_ic, 'C_IC3': c_ic3, 'C_n': c_n}
    return cells, cvals

def a_by_n(cells, key):
    d = {}
    for c in cells:
        d.setdefault(c['n'], []).append(c[key])
    return {k: SM.mean_std(v) for k, v in d.items()}

# ============================================================================
# 写表
# ============================================================================
def write_group_block(ws, r, gname, cells, cvals, cfg, ic_only=False):
    ws.cell(row=r, column=1, value=gname).font = SM.TITLE_FONT
    r += 1
    if not ic_only:
        ws.cell(row=r, column=1, value=(f"C_V1={cvals['C_V1']:.4f}  "
                                        f"C_MC={cvals['C_MC']:+.4f}  "
                                        f"C_IC={cvals['C_IC']:+.4f}"))
    else:
        ws.cell(row=r, column=1, value=f"C_IC={cvals['C_IC']:+.4f}")
    r += 1
    headers = ['n值', '细胞数',
               'A_init_均值', 'A_init_标准差',
               'A_final(V0)_均值', 'A_final(V0)_标准差']
    for v in ('V1', 'V2', 'V3'):
        headers += [f'A_{v}_均值', f'A_{v}_标准差']
    headers += ['偏离V0', '偏离V1', '偏离V2', '偏离V3',
                '找回率V1', '找回率V2', '找回率V3']
    for j, h in enumerate(headers):
        SM.style_header(ws.cell(row=r, column=j + 1, value=h))
    r += 1
    a_init = a_by_n(cells, 'A_init')
    a_v0 = a_by_n(cells, 'A_final')
    a_v1 = a_by_n(cells, 'A_v1')
    a_v2 = a_by_n(cells, 'A_v2')
    a_v3 = a_by_n(cells, 'A_v3')
    for nv in sorted(a_init.keys()):
        mi, si = a_init[nv]
        m0, s0 = a_v0.get(nv, (None, None))
        cnt = sum(1 for c in cells if c['n'] == nv)
        SM._write_cell(ws, r, 1, nv)
        SM._write_cell(ws, r, 2, cnt)
        SM._write_cell(ws, r, 3, mi, FMT); SM._write_cell(ws, r, 4, si, FMT)
        SM._write_cell(ws, r, 5, m0, FMT); SM._write_cell(ws, r, 6, s0, FMT)
        col = 7
        for amap in (a_v1, a_v2, a_v3):
            m, s = amap.get(nv, (None, None))
            SM._write_cell(ws, r, col, m, FMT)
            SM._write_cell(ws, r, col + 1, s, FMT)
            col += 2
        devs, recs = [], []
        for amap in (a_v0, a_v1, a_v2, a_v3):
            m, _ = amap.get(nv, (None, None))
            devs.append(None if (m is None or mi is None) else m - mi)
        d0 = devs[0]
        # 偏离列
        col = 13
        for dv in devs:
            SM._write_cell(ws, r, col, dv, FMT)
            col += 1
        # 找回率列
        col = 17
        for k in (1, 2, 3):
            m, _ = (a_v1, a_v2, a_v3)[k - 1].get(nv, (None, None))
            if d0 is not None and m is not None and mi is not None and abs(d0) > 1e-9:
                rec = 1.0 - abs(m - mi) / abs(d0)
                SM._write_cell(ws, r, col, rec, '0.00%')
            else:
                SM._write_cell(ws, r, col, None)
            col += 1
        r += 1
    return r + 1

def lewis_fit(cells):
    n_arr = np.array([c['n'] for c in cells], dtype=float)
    if len(cells) < 3 or len(set(n_arr.tolist())) < 2:
        return None
    def fit(key):
        a_arr = np.array([c[key] for c in cells], dtype=float)
        k, b = np.polyfit(n_arr, a_arr, 1)
        r2 = float(np.corrcoef(n_arr, a_arr)[0, 1] ** 2)
        return float(k), float(b), r2
    return fit

def write_da_block(ws, r, gname, cells, cvals, cfg):
    """核心表：分类级 ΔA 对比 + 分类 × n 的 ΔA 统计。
    分类：MC(层1) / NC-MC(层2) / IC(≥2)=NC-MC+IC≥3 / IC≥3(层≥3)
    V2修正ΔA = ΔA − C（MC 用 C_MC，其余类用 C_IC(≥2)，保持 MC/IC 二分定义）
    """
    mc_layer = cfg['mc_layer']
    cls_defs = [('MC', lambda c: c['layer'] == mc_layer),
                ('NC-MC', lambda c: c['layer'] == mc_layer + 1),
                ('IC(≥2)', lambda c: c['layer'] >= mc_layer + 1),
                ('IC≥3', lambda c: c['layer'] >= mc_layer + 2)]
    ws.cell(row=r, column=1, value=gname).font = SM.TITLE_FONT
    r += 1
    ws.cell(row=r, column=1, value=(f"C_MC={cvals['C_MC']:+.4f}  C_NCMC={cvals['C_NCMC']:+.4f}  "
                                    f"C_IC(≥2)={cvals['C_IC']:+.4f}  C_IC3={cvals['C_IC3']:+.4f}  "
                                    f"（V2 修正ΔA = ΔA − C：MC 用 C_MC，其余类用 C_IC）"))
    r += 1
    # ---- 分类级 ΔA 对比块 ----
    ws.cell(row=r, column=1, value='分类级 ΔA 对比').font = SM.HEADER_FONT
    r += 1
    for j, h in enumerate(['分类', '细胞数', 'ΔA_均值', 'ΔA_标准差']):
        SM.style_header(ws.cell(row=r, column=j + 1, value=h))
    r += 1
    for cls_label, mask_fn in cls_defs:
        sub = [c for c in cells if mask_fn(c) and c['layer'] != 0]
        da = [c['A_final'] - c['A_init'] for c in sub]
        m, s = SM.mean_std(da)
        SM._write_cell(ws, r, 1, cls_label)
        SM._write_cell(ws, r, 2, len(sub))
        SM._write_cell(ws, r, 3, m, FMT)
        SM._write_cell(ws, r, 4, s, FMT)
        r += 1
    r += 1
    # ---- 分类 × n 明细块 ----
    for j, h in enumerate(['分类', 'n值', '细胞数',
                           'ΔA_均值', 'ΔA_标准差',
                           'V2修正ΔA_均值', 'V2修正ΔA_标准差']):
        SM.style_header(ws.cell(row=r, column=j + 1, value=h))
    r += 1
    for cls_label, mask_fn in cls_defs:
        cls_cells = [c for c in cells if mask_fn(c) and c['layer'] != 0]
        c_cls = cvals['C_MC'] if cls_label == 'MC' else cvals['C_IC']
        ns = sorted({c['n'] for c in cls_cells})
        for nv in ['全部'] + ns:
            sub = cls_cells if nv == '全部' else [c for c in cls_cells if c['n'] == nv]
            SM._write_cell(ws, r, 1, cls_label)
            SM._write_cell(ws, r, 2, nv)
            SM._write_cell(ws, r, 3, len(sub))
            da = [c['A_final'] - c['A_init'] for c in sub]
            m, s = SM.mean_std(da)
            SM._write_cell(ws, r, 4, m, FMT)
            SM._write_cell(ws, r, 5, s, FMT)
            v2 = [c['A_final'] - c['A_init'] - c_cls for c in sub]
            m2, s2 = SM.mean_std(v2)
            SM._write_cell(ws, r, 6, m2, FMT)
            SM._write_cell(ws, r, 7, s2, FMT)
            r += 1
        r += 1
    return r + 1

def write_lewis_sheet(ws, groups_data):
    headers = ['组', '细胞数',
               'init_斜率', 'init_截距', 'init_R2',
               'V0_斜率', 'V0_截距', 'V0_R2',
               'V2_斜率', 'V2_截距', 'V2_R2',
               'V3_斜率', 'V3_截距', 'V3_R2']
    for j, h in enumerate(headers):
        SM.style_header(ws.cell(row=1, column=j + 1, value=h))
    r = 2
    for gname, cells, cvals in groups_data:
        SM._write_cell(ws, r, 1, gname)
        SM._write_cell(ws, r, 2, len(cells))
        fits = lewis_fit(cells)
        col = 3
        for key in ('A_init', 'A_final', 'A_v2', 'A_v3'):
            k, b, r2 = fits(key)
            SM._write_cell(ws, r, col, k, FMT)
            SM._write_cell(ws, r, col + 1, b, FMT)
            SM._write_cell(ws, r, col + 2, r2, FMT)
            col += 3
        r += 1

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
                'label': sdef['label_fmt'].format(v=v),
            })
    groups_data = []
    for g in groups:
        pairs = matched_pairs(g['base'], g['label'], cfg)
        cells, cvals = variant_areas(pairs, cfg)
        groups_data.append((g['name'], cells, cvals))
        # 控制台简报：n=5/6 找回率（V2）
        n56 = []
        for nv in (5, 6):
            sub = [c for c in cells if c['n'] == nv]
            if sub:
                mi = float(np.mean([c['A_init'] for c in sub]))
                m0 = float(np.mean([c['A_final'] for c in sub]))
                m2 = float(np.mean([c['A_v2'] for c in sub]))
                if abs(m0 - mi) > 1e-9:
                    rec = 1 - abs(m2 - mi) / abs(m0 - mi)
                    n56.append(f'n={nv}: V0偏离{m0-mi:+.4f} V2偏离{m2-mi:+.4f} 找回率{rec:.0%}')
        print(f"  {g['name']}: C_MC={cvals['C_MC']:+.4f} C_NCMC={cvals['C_NCMC']:+.4f} "
              f"C_IC(≥2)={cvals['C_IC']:+.4f} C_IC3={cvals['C_IC3']:+.4f}")
        for s in n56: print('    ' + s)

    out_path = os.path.join(cfg['results_root'], f"{sdef['name']}_面积修正找回.xlsx")
    wb = Workbook(); wb.remove(wb.active)

    # Sheet 1: ΔA 统计（分类 × n）——核心表
    ws0 = wb.create_sheet('ΔA统计_分类×n')
    r = 1
    for gname, cells, cvals in groups_data:
        r = write_da_block(ws0, r, gname, cells, cvals, cfg)
    # Sheet 2: 全细胞口径
    ws = wb.create_sheet('全细胞口径')
    r = 1
    for gname, cells, cvals in groups_data:
        r = write_group_block(ws, r, gname, cells, cvals, cfg, ic_only=False)
    # Sheet 3: IC 口径
    ws2 = wb.create_sheet('IC口径')
    r = 1
    mc_layer = cfg['mc_layer']
    for gname, cells, cvals in groups_data:
        ic_cells = [c for c in cells if c['layer'] >= mc_layer + 1]
        r = write_group_block(ws2, r, gname, ic_cells, cvals, cfg, ic_only=True)
    # Sheet 4: Lewis 拟合
    ws3 = wb.create_sheet('Lewis拟合对比')
    write_lewis_sheet(ws3, groups_data)

    for ws in wb.worksheets:
        for cc in range(1, ws.max_column + 1):
            ws.column_dimensions[get_column_letter(cc)].width = 14
    wb.save(out_path)
    print(f'  Saved: {out_path}')

if __name__ == '__main__':
    for sdef in SM.CONFIG['sets']:
        print(f"实验集: {sdef['name']}（{sdef['dim']} 扫描）")
        process_set(sdef, SM.CONFIG)
        print('-' * 50)
    print('ALL DONE!')
