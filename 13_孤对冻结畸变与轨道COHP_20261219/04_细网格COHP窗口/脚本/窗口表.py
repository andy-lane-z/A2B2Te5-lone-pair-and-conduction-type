#!/usr/bin/env python3
"""L0-1 LOBSTER 细能量网格 (COHPSteps 3001, 0.005 eV) 的窗口表。

与 14_.../脚本/verify_thread_evidence.py 的 lobster() 同一算法, 但窗口改为 (0.1,0.2,0.3,0.5,1.0),
且读取本目录的细网格 COHPCAR (04_细网格COHP窗口/<m>/COHPCAR.lobster.gz)。
VBM 取 13_.../03_轨道分解COHP/结果.json 的 VBM_minus_EF_eV。
"""
import csv, gzip, json, re, sys
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
OUT = L13 / "04_细网格COHP窗口"
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
WINDOWS = (0.1, 0.2, 0.3, 0.5, 1.0)
LAB = re.compile(r"No\.(\d+):([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?->([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?\(([\d.]+)\)")

def A_of(m): return "Sn" if m.startswith("Sn") else "Pb"
def B_of(m): return "Sb" if "Sb" in m else "Bi"

res = json.loads((L13 / "03_轨道分解COHP/结果.json").read_text(encoding="utf-8"))
rows = []
for m in MATS:
    lines = gzip.open(OUT / m / "COHPCAR.lobster.gz", "rt").read().splitlines()
    ncohp, _, ne = (int(x) for x in lines[1].split()[:3])
    labels = lines[2:2+ncohp]
    D = np.array([list(map(float, l.split())) for l in lines[2+ncohp:2+ncohp+ne]])
    E = D[:, 0]
    vbm = res[m]["VBM_minus_EF_eV"]
    A, B = A_of(m), B_of(m)
    for w in WINDOWS:
        tot = a_sp = b_sp = tete = 0.0
        nb = 0
        for i, lab in enumerate(labels[1:], start=1):
            mm = LAB.match(lab)
            if not mm or mm.group(4) is None:
                continue
            e1, o1, e2, o2 = mm.group(2), mm.group(4), mm.group(5), mm.group(7)
            I = D[:, 2+2*i]
            val = np.interp(0.0, E, I) - np.interp(vbm - w, E, I)
            tot += val; nb += 1
            if e1 == "Te" and e2 == "Te":
                tete += val; continue
            cat, co, to = (e1, o1, o2) if e1 != "Te" else (e2, o2, o1)
            if co[1] == "s" and to[1] == "p":
                if cat == A: a_sp += val
                elif cat == B: b_sp += val
        rows.append({
            "material": m, "window_eV": w,
            "grid_points_in_window": int(np.sum((E >= vbm - w) & (E <= 0))),
            "total_antibonding_eV_per_cell": round(tot, 3),
            "A_s-Te_p_eV_per_linear": round(a_sp, 3),
            "B_s-Te_p_eV_per_linear": round(b_sp, 3),
            "Te1-Te1_eV_per_cell": round(tete, 3),
            "cation_s-Te_p_percent": round(100*(a_sp+b_sp)/tot, 1) if tot > 0 else None,
            "A_share_of_cation_s-p_percent": round(100*a_sp/(a_sp+b_sp), 1) if (a_sp+b_sp) > 0 else None,
            "A_element": A, "B_element": B,
            "A_s-p_per_bond_eV": round(a_sp/12, 4), "B_s-p_per_bond_eV": round(b_sp/12, 4),
            "reliable": w >= 0.5,
        })
with open(OUT / "窗口表.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r["material"], r["window_eV"], r["grid_points_in_window"], r["cation_s-Te_p_percent"], r["B_s-Te_p_eV_per_linear"], r["A_s-Te_p_eV_per_linear"], r["total_antibonding_eV_per_cell"])