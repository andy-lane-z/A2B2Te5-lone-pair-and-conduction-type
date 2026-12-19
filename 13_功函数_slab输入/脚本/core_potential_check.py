#!/usr/bin/env python3
"""芯区静电势（OUTCAR "average (electrostatic) potential at core"）交叉核对真空对齐。

原则：同一泛函内比较。E_VBM 与 V_core 取自同一个体相计算；真空对齐 ΔIP 也取同一泛函。
  ΔIP_core = −Δ(E_VBM − V_core(Te))        （假设 Te 芯区势相对真空不随取代变化）
  δ_dipole = ΔIP_vac − ΔIP_core            （同泛函；表面偶极 + 芯区势化学位移的合计）
再把 δ 用于 HSE 真空对齐的谷移动，给出芯区对齐下的谷移动（稳健性区间）：
  ΔIP_HSE,core = ΔIP_HSE,vac − δ_PBE

输入：芯区静电势核对.csv（V_core 列）、功函数结果.json、谷绝对位置.json（同目录）
用法：python3 core_potential_check.py <结果目录>
"""
import csv
import json
import sys
from pathlib import Path

d = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
rows = {(r["材料"], r["计算"]): r for r in csv.DictReader(open(d / "芯区静电势核对.csv", encoding="utf-8"))}
wf = json.loads((d / "功函数结果.json").read_text())
va = json.loads((d / "谷绝对位置.json").read_text())
SITES = ["中心Te", "内层Te", "外层Te", "全Te均"]
PAIRS = [("Sn→Pb（Sb 系）", "Sn2Sb2Te5", "Pb2Sb2Te5"), ("Sn→Pb（Bi 系）", "Sn2Bi2Te5", "Pb2Bi2Te5"),
         ("Sb→Bi（Sn 系）", "Sn2Sb2Te5", "Sn2Bi2Te5"), ("Sb→Bi（Pb 系）", "Pb2Sb2Te5", "Pb2Bi2Te5")]


def x(m, b, s):
    """同一计算内的 E_VBM − V_core；E_VBM 取该计算自己的网格 VBM。"""
    r = rows[(m, b)]
    if r["V_core_" + s] in ("", "缺"):
        return None
    return wf[m]["bulk"][b]["E_VBM"] - float(r["V_core_" + s])


def ip_vac(m, b):
    return wf[m]["IP_EA"][f"slab_2NL|{b}"]["IP"]


# 1) 修正后的 E_VBM − V_core 表
fix = []
for (m, b), r in rows.items():
    out = {"材料": m, "计算": b}
    if r["V_core_中心Te"] in ("", "缺"):
        out.update({k: "缺" for k in ["E_VBM_eV"] + [f"EVBM_minus_Vcore_{s}" for s in SITES]})
    else:
        out["E_VBM_eV"] = round(wf[m]["bulk"][b]["E_VBM"], 4)
        for s in SITES:
            out["V_core_" + s] = r["V_core_" + s]
            out[f"EVBM_minus_Vcore_{s}"] = round(x(m, b, s), 4)
    fix.append(out)
fields = ["材料", "计算", "E_VBM_eV"] + [k for s in SITES for k in ("V_core_" + s, f"EVBM_minus_Vcore_{s}")]
with open(d / "芯区静电势核对.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, restval="缺")
    w.writeheader(); w.writerows(fix)

# 2) 同泛函对比 + 偶极/位点项 δ
cmp_rows, delta = [], {}
for lab, a, b in PAIRS:
    for basis in ("PBE_SOC", "HSE_SOC"):
        if x(a, basis, "中心Te") is None or x(b, basis, "中心Te") is None:
            continue
        core = {s: -(x(b, basis, s) - x(a, basis, s)) for s in SITES}
        vac = ip_vac(b, basis) - ip_vac(a, basis)
        row = dict(direction=lab, basis=basis, dIP_vacuum=round(vac, 4))
        for s in SITES:
            row[f"dIP_core_{s}"] = round(core[s], 4)
            row[f"delta_{s}"] = round(vac - core[s], 4)
        row["同号"] = "是" if all(c * vac > 0 for c in core.values()) else "否"
        cmp_rows.append(row)
        if basis == "PBE_SOC":
            delta[lab] = {s: vac - core[s] for s in SITES}
with open(d / "芯区静电势核对_取代.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(cmp_rows[0]))
    w.writeheader(); w.writerows(cmp_rows)

# 3) 谷移动的稳健性：真空对齐 vs 芯区对齐（HSE 谷 + PBE δ）
S = {m: v["summary"] for m, v in va.items()}
rob = []
for lab, a, b in PAIRS:
    dip = S[b]["IP"] - S[a]["IP"]
    dP_rel = S[b]["P_rel"] - S[a]["P_rel"]
    dS_rel = S[b]["S_rel"] - S[a]["S_rel"]
    row = dict(direction=lab, dIP_HSE_vac=round(dip, 4),
               dP_vac=round(-dip + dP_rel, 4), dS_vac=round(-dip + dS_rel, 4))
    for s in ("外层Te", "全Te均"):
        dc = dip - delta[lab][s]
        row[f"dP_core_{s}"] = round(-dc + dP_rel, 4)
        row[f"dS_core_{s}"] = round(-dc + dS_rel, 4)
    vals_P = [row[k] for k in row if k.startswith("dP_")]
    vals_S = [row[k] for k in row if k.startswith("dS_")]
    row["P谷下沉_稳健"] = "是" if max(vals_P) < 0 else "否"
    row["S谷下沉_稳健"] = "是" if max(vals_S) < 0 else "否"
    row["主导谷_稳健"] = ("S" if all(s < p for s, p in zip(vals_S, vals_P)) else
                       "P" if all(p < s for s, p in zip(vals_S, vals_P)) else "不定")
    rob.append(row)
with open(d / "谷移动_对齐稳健性.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rob[0]))
    w.writeheader(); w.writerows(rob)
for r in cmp_rows + rob:
    print(r)
