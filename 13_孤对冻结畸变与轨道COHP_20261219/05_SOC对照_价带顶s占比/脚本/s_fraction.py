#!/usr/bin/env python3
"""L0-2 SOC / 无 SOC 下价带顶的 A-s / B-s / Te-p 占比。

无 SOC: 13_.../03_轨道分解COHP/<m>/lambda_1.00/vasprun.xml 的 <partial> 投影态密度 (LORBIT=11)
SOC:    05_SOC_AMSET补算/<m>/04_AMSET输运 的致密网格 SOC 计算 vasprun.xml
        (本环境未找到: 仓库/三个集群都没有该 vasprun.xml -> 仅出无 SOC 一列)

积分窗口: [E_VBM - w, E_VBM], w = 0.2 / 0.5 / 1.0 eV; E_VBM = efermi + VBM_minus_EF (结果.json)。
占比 = 该分量在窗口内的积分 / 总 DOS 在窗口内的积分。
"""
import csv, gzip, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

def open_vasprun(p):
    return gzip.open(p, "rb") if str(p).endswith(".gz") else open(p, "rb")

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
OUT = L13 / "05_SOC对照_价带顶s占比"
OUT.mkdir(parents=True, exist_ok=True)
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
WINDOWS = (0.2, 0.5, 1.0)
A_OF = {"Sn2Sb2Te5": "Sn", "Sn2Bi2Te5": "Sn", "Pb2Sb2Te5": "Pb", "Pb2Bi2Te5": "Pb"}
B_OF = {"Sn2Sb2Te5": "Sb", "Sn2Bi2Te5": "Bi", "Pb2Sb2Te5": "Sb", "Pb2Bi2Te5": "Bi"}

def parse_vasprun(path):
    with open_vasprun(path) as fh:
        root = ET.parse(fh).getroot()
    atoms = root.find("atominfo/array[@name='atoms']")
    labels = []
    if atoms is not None:
        for rc in atoms.findall("set/rc"):
            cs = rc.findall("c")
            if cs: labels.append(cs[0].text.strip())
    dos = next(root.iter("dos"))
    efermi = float(dos.find("i[@name='efermi']").text)
    # total DOS: dos/total/array/set/set/r
    tot_sets = dos.findall("total/array/set/set")
    E = []; T = []
    for r in tot_sets[0].findall("r"):
        v = [float(x) for x in r.text.split()]
        E.append(v[0]); T.append(v[1])
    E = np.array(E); T = np.array(T)
    part = dos.find("partial/array")
    fields = [f.text.strip() for f in part.findall("field")]
    idx = {f: i for i, f in enumerate(fields)}
    outer = part.find("set")
    ions = []
    for ion_set in outer.findall("set"):
        spin_sets = ion_set.findall("set")
        spin0 = spin_sets[0]
        rows = [[float(x) for x in r.text.split()] for r in spin0.findall("r")]
        ions.append(np.array(rows))
    return E, T, idx, ions, labels, efermi

def fractions(vbm, windows, A, B, labels, E, T, idx, ions):
    out = {}
    for w in windows:
        m = (E >= vbm - w) & (E <= vbm)
        if m.sum() < 2:
            out[w] = None; continue
        integ = lambda y: float(np.trapz(y[m], E[m]))
        tot = integ(T)
        a_s = b_s = te_p = 0.0
        for i, arr in enumerate(ions):
            el = "".join(ch for ch in (labels[i] if i < len(labels) else "") if ch.isalpha())
            s = integ(arr[:, idx["s"]]) if "s" in idx else 0.0
            p = sum(integ(arr[:, idx[k]]) for k in ("px", "py", "pz") if k in idx)
            if el == A: a_s += s
            elif el == B: b_s += s
            elif el == "Te": te_p += p
        out[w] = dict(total=tot, A_s=a_s, B_s=b_s, Te_p=te_p)
    return out

res0 = json.loads((L13 / "03_轨道分解COHP/结果.json").read_text(encoding="utf-8"))
rows = []
for m in MATS:
    vr = L13 / "03_轨道分解COHP" / m / "lambda_1.00" / "vasprun.xml"
    if not vr.exists():
        vr = OUT / "输入" / f"{m}.vasprun.xml.gz"
    if not vr.exists():
        print("missing", vr); continue
    try:
        E, T, idx, ions, labels, efermi = parse_vasprun(vr)
    except Exception as e:
        print("skip", m, "no projected DOS:", type(e).__name__)
        continue
    if idx.get("s") is None:
        print("skip", m, "no partial DOS (LORBIT) in", vr)
        continue
    vbm_rel = res0[m]["VBM_minus_EF_eV"]
    vbm = efermi + vbm_rel
    fr = fractions(vbm, WINDOWS, A_OF[m], B_OF[m], labels, E, T, idx, ions)
    for w in WINDOWS:
        r = fr[w]
        if r is None or r["total"] <= 0: continue
        rows.append({
            "material": m, "basis": "PBE(no SOC)", "window_eV": w,
            "E_VBM_eV": round(vbm, 4), "E_Fermi_eV": round(efermi, 4),
            "A_s_percent": round(100*r["A_s"]/r["total"], 2),
            "B_s_percent": round(100*r["B_s"]/r["total"], 2),
            "Te_p_percent": round(100*r["Te_p"]/r["total"], 2),
            "total_DOS_integral": round(r["total"], 4),
        })
        print(m, w, rows[-1]["A_s_percent"], rows[-1]["B_s_percent"], rows[-1]["Te_p_percent"])
with open(OUT / "s占比.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
json.dump(rows, open(OUT / "s占比.json", "w"), ensure_ascii=False, indent=2)
summary = dict(
    note="SOC 列缺失: 05_SOC_AMSET补算 的致密网格 SOC 计算 vasprun.xml 在仓库与三个集群 (HanHai / jzzn / hf) 都找不到; 依任务单只出无 SOC 一列, 不重跑 SOC。",
    rows=rows)
json.dump(summary, open(OUT / "s占比_说明.json", "w"), ensure_ascii=False, indent=2)
print("wrote", OUT / "s占比.csv")