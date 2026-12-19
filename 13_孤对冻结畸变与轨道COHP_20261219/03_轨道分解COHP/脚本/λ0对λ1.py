#!/usr/bin/env python3
"""L1-3 lambda=0 的 LOBSTER 与 lambda=1 对比（B-Te 键 1 eV / 0.5 eV 窗口内的每键 s-Te p 反键）。

定义与 03_轨道分解COHP/脚本/analyze_lobster.py 一致：窗口 [E_VBM - w, E_F]，
running integral 的插值差，每键 = 组内平均。
键的分类（B-Te1 短 / B-Te2 长 / A-Te2 / A-Te3 / Te1...Te1）由 lambda=1 的键长决定；
lambda=0 与 lambda=1 的 COHP# 编号一一对应（同一 POSCAR 除 B 的 z 外几何相同），按同一编号套用分类。
"""
import gzip, json, re, csv, sys
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
D03 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "03_轨道分解COHP"
MATS = ("Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5")
A_EL = {"Sn2Sb2Te5": "Sn", "Sn2Bi2Te5": "Sn", "Pb2Sb2Te5": "Pb", "Pb2Bi2Te5": "Pb"}
B_EL = {"Sn2Sb2Te5": "Sb", "Sn2Bi2Te5": "Bi", "Pb2Sb2Te5": "Sb", "Pb2Bi2Te5": "Bi"}
W = (0.5, 1.0)

def parse_eigenval(path):
    lines = Path(path).read_text().splitlines()
    nelect, nk, nb = [int(x) for x in lines[5].split()[:3]]
    ev = []; oc = []
    for l in lines[6:]:
        p = l.split()
        if len(p) == 3:
            ev.append(float(p[1])); oc.append(float(p[2]))
    ev = np.array(ev); oc = np.array(oc)
    return float(ev[oc > 0.5].max()), float(ev[oc < 0.5].min())

def parse_icohplist(path):
    bonds = {}; orb = {}
    for l in Path(path).read_text().splitlines():
        p = l.split()
        if len(p) < 8 or not p[0].isdigit(): continue
        k = int(p[0]); a, b = p[1], p[2]; dist = float(p[3]); val = float(p[-1])
        if "_" in a or "_" in b:
            orb.setdefault(k, []).append((a, b, dist, val))
        else:
            bonds[k] = (a, b, dist, val)
    return bonds, orb

def parse_cohpcar(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = fh.read().splitlines()
    Ef_abs = float(lines[1].split()[5])
    labels = []; i = 2
    while i < len(lines):
        l = lines[i]
        if l.startswith("No.") or l.strip() == "Average": labels.append(l); i += 1
        else: break
    data = np.array([[float(x) for x in l.split()] for l in lines[i:] if l.strip()])
    return data[:, 0], data[:, 1:], labels, Ef_abs

def load(mat, lam):
    d = D03 / mat / f"lambda_{lam}"
    vbm, cbm = parse_eigenval(d / "EIGENVAL")
    bonds, orb = parse_icohplist(d / "ICOHPLIST.lobster")
    cp2 = d / "COHPCAR.lobster.gz"
    if not cp2.exists(): cp2 = d / "COHPCAR.lobster"
    E, cols, labels, Ef_abs = parse_cohpcar(cp2)
    return dict(d=d, vbm=vbm, cbm=cbm, bonds=bonds, orb=orb, E=E, cols=cols, labels=labels, Ef_abs=Ef_abs,
                vbm_rel=vbm - Ef_abs)

def class_map_of(mat, L):
    A, B = A_EL[mat], B_EL[mat]
    types = {}
    for k, (a, b, dist, val) in L["bonds"].items():
        e1 = re.sub(r"[0-9]", "", a); e2 = re.sub(r"[0-9]", "", b)
        key = tuple(sorted([e1, e2])) + (round(dist, 3),)
        types.setdefault(key, []).append(k)
    bte = sorted([k for k in types if set(k[:2]) == {B, "Te"}], key=lambda t: t[2])
    ate = sorted([k for k in types if set(k[:2]) == {A, "Te"}], key=lambda t: t[2])
    tete = sorted([k for k in types if set(k[:2]) == {"Te"}], key=lambda t: t[2])
    cm = {}
    for i, k in enumerate(bte): cm[k] = "B-Te1" if i == 0 else "B-Te2"
    for i, k in enumerate(ate): cm[k] = "A-Te2" if i == 0 else "A-Te3"
    for k in tete: cm[k] = "Te1...Te1"
    return cm

def per_bond(mat, L, cm, L1ref, windows=W):
    A, B = A_EL[mat], B_EL[mat]
    idx = {lab: k for k, lab in enumerate(L["labels"])}
    bond_chan = {}; orb_chan = {}
    for lab in L["labels"]:
        m = re.match(r"^No\.(\d+):([A-Za-z]+)\d*(?:\[([^\]]+)\])?->([A-Za-z]+)\d*(?:\[([^\]]+)\])?", lab)
        if not m: continue
        k = int(m.group(1)); o1, o2 = m.group(3), m.group(5)
        if o1 is None and o2 is None: bond_chan[k] = idx[lab]
        else: orb_chan.setdefault(k, []).append((o1, o2, idx[lab]))
    E = L["E"]; cols = L["cols"]; vbm_rel = L["vbm_rel"]
    def integ(ch, a, b):
        c2 = cols[:, 2*ch + 1]
        return float(np.interp(b, E, c2) - np.interp(a, E, c2))
    # 按 lambda=1 的类别（type key）把本 lambda 的键分组
    tkey_of = {}
    for k in L["bonds"]:
        a, b, dist, val = L["bonds"][k]
        e1 = re.sub(r"[0-9]", "", a); e2 = re.sub(r"[0-9]", "", b)
        tkey_of[k] = tuple(sorted([e1, e2])) + (round(dist, 3),)
    def cls_of(k):
        tk = tkey_of[k]
        if tk in cm: return cm[tk]
        # lambda=0: B-Te 距离被合并成一个值 -> 用元素对回退到 lambda=1 的 B-Te 类别集合
        return None
    # lambda=0 的 B-Te 键距离被平均掉: 用 lambda=1 的 cm 按 (元素对, 升序第 i 个) 无法直接比;
    # 改用 lambda=1 的 bond 顺序: COHP# 编号一致 -> 按编号索引 lambda=1 的 cm
    cm_by_k1 = {}
    tkey1 = {}
    for k in L1ref["bonds"]:
        a, b, dist, val = L1ref["bonds"][k]
        e1 = re.sub(r"[0-9]", "", a); e2 = re.sub(r"[0-9]", "", b)
        tkey1[k] = tuple(sorted([e1, e2])) + (round(dist, 3),)
    for k in cm_by_k1: pass
    out = {}
    for cn in sorted(set(cm.values())):
        ks = [k for k in L["bonds"] if (tkey1.get(k) in cm and cm[tkey1[k]] == cn)]
        if not ks: continue
        rec = {"n_bonds": len(ks), "distances": sorted(set(round(L["bonds"][k][2], 3) for k in ks))}
        for w in windows:
            tot = 0.0; nb = 0
            for k in ks:
                for o1, o2, ch in orb_chan.get(k, []):
                    s1 = re.sub(r"[0-9]", "", L["bonds"][k][0]); s2 = re.sub(r"[0-9]", "", L["bonds"][k][1])
                    p1 = o1.split("_")[0][-1]; p2 = o2.split("_")[0][-1]
                    if s1 in (B, A): cat_p, te_p = p1, p2
                    else: cat_p, te_p = p2, p1
                    if cat_p == "s" and te_p == "p":
                        tot += integ(ch, vbm_rel - w, 0.0); nb += 1
            rec[f"w{w}"] = round(tot / len(ks), 5)
        out[cn] = rec
    return out

res = {}; rows = []
for mat in MATS:
    L0 = load(mat, "0.00"); L1 = load(mat, "1.00")
    cm = class_map_of(mat, L1)
    p0 = per_bond(mat, L0, cm, L1); p1 = per_bond(mat, L1, cm, L1)
    res[mat] = {"lambda_0.00": {"E_VBM_rel_EF": L0["vbm_rel"], "groups": p0},
                "lambda_1.00": {"E_VBM_rel_EF": L1["vbm_rel"], "groups": p1}}
    for cn in sorted(p1):
        if cn not in p0: continue
        g0, g1 = p0[cn], p1[cn]
        rows.append({
            "material": mat, "group": cn, "n_bonds": g1["n_bonds"],
            "dist_lambda0_A": ";".join(f"{d:.3f}" for d in g0["distances"]),
            "dist_lambda1_A": ";".join(f"{d:.3f}" for d in g1["distances"]),
            "s-Te_p_per_bond_0.5eV_lambda0": g0["w0.5"], "s-Te_p_per_bond_0.5eV_lambda1": g1["w0.5"],
            "s-Te_p_per_bond_1.0eV_lambda0": g0["w1.0"], "s-Te_p_per_bond_1.0eV_lambda1": g1["w1.0"],
        })
json.dump(res, open(D03 / "结果_λ0.json", "w"), ensure_ascii=False, indent=2)
with open(D03 / "λ0对λ1.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r["material"], r["group"], r["n_bonds"], r["dist_lambda0_A"], r["dist_lambda1_A"],
          "| 0.5eV", r["s-Te_p_per_bond_0.5eV_lambda0"], "->", r["s-Te_p_per_bond_0.5eV_lambda1"],
          "| 1.0eV", r["s-Te_p_per_bond_1.0eV_lambda0"], "->", r["s-Te_p_per_bond_1.0eV_lambda1"])