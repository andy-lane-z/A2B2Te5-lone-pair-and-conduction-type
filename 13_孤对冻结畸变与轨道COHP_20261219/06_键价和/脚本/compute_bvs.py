#!/usr/bin/env python3
"""L0-3 键价和 (bond valence sum, BVS).

输入: 13_.../01_冻结畸变结构/<m>/lambda_0.00/POSCAR 和 lambda_1.00/POSCAR
参数: R0 取自 IUCr bvparm 表, B = 0.37, 截断 3.6 A
  (本机无法访问 iucr.org 的 bvparm2020.cif — Cloudflare 403; 使用 github.com/langner/bvparm 的
   bvparm2013.cif (IUCr, I.D. Brown); Sb/Bi/Sn/Pb-Te 条目价态列为 9 (未指定), ref b =
   Brese & OKeeffe (1991) Acta Cryst. B47, 192-197 (extrapolated).
   2020 版如对这几条有更新，需复核 (见 说明.md)。

Te 位点标签: 由 lambda=1 结构确定 (Te 坐标与 lambda 无关, 只有 B 沿 c 移动):
  每个 B 的 6 个最近邻 Te -> 短键 3 条对应的 Te(2 个) = Te1, 长键 = Te2, 其余(z=0) = Te3。
  该标签直接套用到 lambda=0.00。
"""
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "01_冻结畸变结构"
OUT = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "06_键价和"
OUT.mkdir(parents=True, exist_ok=True)

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
B_OF = {"Sn2Sb2Te5": "Sb", "Sn2Bi2Te5": "Bi", "Pb2Sb2Te5": "Sb", "Pb2Bi2Te5": "Bi"}
A_OF = {"Sn2Sb2Te5": "Sn", "Sn2Bi2Te5": "Sn", "Pb2Sb2Te5": "Pb", "Pb2Bi2Te5": "Pb"}
R0 = {("Sb","Te"): 2.78, ("Bi","Te"): 2.87, ("Sn","Te"): 2.76, ("Pb","Te"): 2.84}
BVAL = 0.37
CUT = 3.6

def read_poscar(p):
    L = Path(p).read_text().splitlines()
    scale = float(L[1])
    lat = np.array([[float(x) for x in L[2+i].split()[:3]] for i in range(3)]) * scale
    sp = L[5].split(); cnt = [int(x) for x in L[6].split()]
    n = sum(cnt)
    coords = np.array([[float(x) for x in L[8+i].split()[:3]] for i in range(n)])
    names = [s for s, c in zip(sp, cnt) for _ in range(c)]
    return lat, names, coords

def dists(lat, coords, i, j, cut):
    out = []
    fi, fj = coords[i], coords[j]
    for nx in (-1,0,1):
        for ny in (-1,0,1):
            for nz in (-1,0,1):
                v = (fj + np.array([nx,ny,nz]) - fi) @ lat
                dd = float(np.linalg.norm(v))
                if dd < cut: out.append(dd)
    return out

def site_labels(lat1, names1, coords1, ib, it):
    short, long_ = set(), set()
    for b in ib:
        cand = []
        for t in it:
            for dd in dists(lat1, coords1, b, t, CUT):
                cand.append((dd, t))
        cand.sort()
        six = cand[:6]
        ds = sorted(x[0] for x in six)
        mid = 0.5 * (ds[2] + ds[3])
        for dd, t in six:
            (short if dd < mid else long_).add(t)
    lab = {}
    for t in it:
        lab[t] = "Te1" if t in short else ("Te2" if t in long_ else "Te3")
    return lab

def analyse(mat, lam, lab):
    lat, names, coords = read_poscar(L13 / mat / f"lambda_{lam:.2f}" / "POSCAR")
    A, B = A_OF[mat], B_OF[mat]
    ia = [i for i, s in enumerate(names) if s == A]
    ib = [i for i, s in enumerate(names) if s == B]
    it = [i for i, s in enumerate(names) if s == "Te"]
    bvs, nb = {}, {}
    for i in range(len(names)):
        s_i = names[i]
        tot = 0.0; n = 0
        for j in range(len(names)):
            s_j = names[j]
            if s_i == s_j: continue
            key = (s_j, "Te") if s_i == "Te" else (s_i, "Te")
            if key not in R0: continue
            for dd in dists(lat, coords, i, j, CUT):
                tot += float(np.exp((R0[key] - dd) / BVAL)); n += 1
        bvs[i] = tot; nb[i] = n
    def row(site, idxs):
        return dict(material=mat, lambda_=lam, site=site, n_atoms=len(idxs),
                    BVS_mean=round(float(np.mean([bvs[i] for i in idxs])), 3),
                    BVS_min=round(float(np.min([bvs[i] for i in idxs])), 3),
                    BVS_max=round(float(np.max([bvs[i] for i in idxs])), 3),
                    n_bonds_mean=round(float(np.mean([nb[i] for i in idxs])), 1))
    rows = []
    for s in ("Te1", "Te2", "Te3"):
        idxs = [t for t in it if lab[t] == s]
        if idxs: rows.append(row(s, idxs))
    rows.append(row("A", ia)); rows.append(row("B", ib))
    return rows

rows = []
for m in MATS:
    lat1, names1, coords1 = read_poscar(L13 / m / "lambda_1.00" / "POSCAR")
    ib = [i for i, s in enumerate(names1) if s == B_OF[m]]
    it = [i for i, s in enumerate(names1) if s == "Te"]
    lab = site_labels(lat1, names1, coords1, ib, it)
    for lam in (0.0, 1.0):
        rows += analyse(m, lam, lab)

order = {"Te1": 0, "Te2": 1, "Te3": 2, "A": 3, "B": 4}
rows.sort(key=lambda r: (MATS.index(r["material"]), r["lambda_"], order[r["site"]]))
with open(OUT / "键价和.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

chg = []
for m in MATS:
    for site in ("Te1", "Te2", "Te3", "A", "B"):
        a = [r for r in rows if r["material"] == m and r["lambda_"] == 0.0 and r["site"] == site]
        b = [r for r in rows if r["material"] == m and r["lambda_"] == 1.0 and r["site"] == site]
        if not a or not b: continue
        chg.append(dict(material=m, site=site, BVS_lambda0=a[0]["BVS_mean"], BVS_lambda1=b[0]["BVS_mean"],
                        delta=round(b[0]["BVS_mean"] - a[0]["BVS_mean"], 3)))
with open(OUT / "键价和_变化.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(chg[0].keys())); w.writeheader(); w.writerows(chg)

json.dump(dict(params={f"{k[0]}-{k[1]}": v for k, v in R0.items()}, B=BVAL, cutoff_A=CUT,
               source="IUCr bvparm2013.cif (github.com/langner/bvparm mirror); Sb/Bi/Sn/Pb-Te entries (valence 9 = unspecified), ref b = Brese & OKeeffe 1991",
               rows=rows, change=chg), open(OUT / "键价和.json", "w"), ensure_ascii=False, indent=2)

for r in rows: print(r)
print()
for r in chg: print(r)