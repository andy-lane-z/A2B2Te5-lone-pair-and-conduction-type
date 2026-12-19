#!/usr/bin/env python3
"""L3-3: Pb2Bi2Te5 的 LOBSTER 统一设置后处理。

结果.json 的键与 13_.../03_轨道分解COHP/结果.json 相同（只含 Pb2Bi2Te5 一个化合物）；
窗口表用 14_.../脚本/verify_thread_evidence.py 的 lobster() 同一定义，窗口取 (0.3, 0.5, 1.0)，
路径指向本目录的 lobster_细网格/COHPCAR.lobster.gz。
"""
import csv, gzip, json, re, sys
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
D = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "13_Pb2Bi2Te5_LOBSTER统一设置"
MAT = "Pb2Bi2Te5"
A_EL, B_EL = "Pb", "Bi"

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
        if "_" in a or "_" in b: orb.setdefault(k, []).append((a, b, dist, val))
        else: bonds[k] = (a, b, dist, val)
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

def main():
    vbm, cbm = parse_eigenval(D / "EIGENVAL")
    bonds, orb = parse_icohplist(D / "lobster_03设置" / "ICOHPLIST.lobster")
    cp = D / "lobster_03设置" / "COHPCAR.lobster.gz"
    E, cols, labels, Ef_abs = parse_cohpcar(cp)
    vbm_rel = vbm - Ef_abs
    E0 = vbm_rel - 1.0
    idx = {lab: k for k, lab in enumerate(labels)}
    bond_chan = {}; orb_chan = {}
    for lab in labels:
        m = re.match(r"^No\.(\d+):([A-Za-z]+)\d*(?:\[([^\]]+)\])?->([A-Za-z]+)\d*(?:\[([^\]]+)\])?", lab)
        if not m: continue
        k = int(m.group(1)); o1, o2 = m.group(3), m.group(5)
        if o1 is None and o2 is None: bond_chan[k] = idx[lab]
        else: orb_chan.setdefault(k, []).append((o1, o2, idx[lab]))
    def c2_of(k): return cols[:, 2*k + 1]
    def win(ch):
        c2 = c2_of(ch)
        return float(np.interp(0.0, E, c2) - np.interp(E0, E, c2))
    def integ(ch, a, b):
        c2 = c2_of(ch)
        return float(np.interp(b, E, c2) - np.interp(a, E, c2))
    types = {}
    for k, (a, b, dist, val) in bonds.items():
        e1 = re.sub(r"[0-9]", "", a); e2 = re.sub(r"[0-9]", "", b)
        types.setdefault(tuple(sorted([e1, e2])) + (round(dist, 3),), []).append(k)
    bte = sorted([k for k in types if set(k[:2]) == {B_EL, "Te"}], key=lambda t: t[2])
    ate = sorted([k for k in types if set(k[:2]) == {A_EL, "Te"}], key=lambda t: t[2])
    tete = sorted([k for k in types if set(k[:2]) == {"Te"}], key=lambda t: t[2])
    cls_map = {}
    for i, k in enumerate(bte): cls_map[k] = "B-Te1" if i == 0 else "B-Te2"
    for i, k in enumerate(ate): cls_map[k] = "A-Te2" if i == 0 else "A-Te3"
    for k in tete: cls_map[k] = "Te1...Te1"
    lo = (D / "lobster_03设置" / "lobsterout").read_text()
    m = re.search(r"abs\. charge spilling:\s*([0-9.]+)%", lo)
    info = {"VBM_abs_eV": vbm, "CBM_abs_eV": cbm, "gap_eV": cbm - vbm,
            "E_F_abs_eV": Ef_abs, "VBM_minus_EF_eV": vbm_rel, "window_low_rel_eV": E0,
            "groups": {}, "sumrule": {}, "spilling": {"abs_percent": float(m.group(1)) if m else None}}
    for key in sorted(types, key=lambda t: t[2]):
        ks = types[key]; cname = cls_map.get(key, "-".join(key[:2]))
        g = {"elements": list(key[:2]), "distance_A": key[2], "n_bonds": len(ks),
             "icohp_EF_mean_eV": 0.0, "window_mean_eV": 0.0, "orbital_classes": {}}
        for k in ks:
            g["icohp_EF_mean_eV"] += bonds[k][3]; g["window_mean_eV"] += win(bond_chan[k])
        g["icohp_EF_mean_eV"] /= len(ks); g["window_mean_eV"] /= len(ks)
        for k in ks:
            for o1, o2, ch in orb_chan.get(k, []):
                s1 = re.sub(r"[0-9]", "", bonds[k][0]); s2 = re.sub(r"[0-9]", "", bonds[k][1])
                p1 = o1.split("_")[0][-1]; p2 = o2.split("_")[0][-1]
                if s1 in (B_EL, A_EL): cat_p, te_p = p1, p2
                else: cat_p, te_p = p2, p1
                lab = f"cation_{cat_p}-Te_{te_p}"
                g["orbital_classes"].setdefault(lab, {"icohp_EF": 0.0, "window": 0.0})
                g["orbital_classes"][lab]["icohp_EF"] += float(np.interp(0.0, E, c2_of(ch)))
                g["orbital_classes"][lab]["window"] += win(ch)
        for lab, dd in g["orbital_classes"].items():
            dd["icohp_EF"] /= len(ks); dd["window"] /= len(ks)
            dd["fraction_icohp_EF"] = dd["icohp_EF"] / g["icohp_EF_mean_eV"]
            dd["fraction_window"] = dd["window"] / g["window_mean_eV"]
        k0 = ks[0]
        It = integ(bond_chan[k0], -6.0, 2.0)
        Is = sum(integ(ch, -6.0, 2.0) for _, _, ch in orb_chan.get(k0, []))
        info["sumrule"][cname] = {"I_total": It, "I_orbital_sum": Is,
                                  "rel_diff_percent": abs(Is - It) / abs(It) * 100 if abs(It) > 0 else 0.0}
        info["groups"][cname] = g
    (D / "结果.json").write_text(json.dumps({MAT: info}, ensure_ascii=False, indent=2) + "\n")
    print("结果.json: VBM=%.4f CBM=%.4f gap=%.4f E_F=%.4f VBM-EF=%.4f spilling=%.2f%%" % (
          vbm, cbm, cbm - vbm, Ef_abs, vbm_rel, info["spilling"]["abs_percent"] or -1))
    for cn, g in info["groups"].items():
        print("  group", cn, g["elements"], g["distance_A"], "n=", g["n_bonds"], "icohp_EF=%.3f" % g["icohp_EF_mean_eV"])
    # ---- 窗口表: verify_thread_evidence.lobster() 同定义, windows (0.3,0.5,1.0), 细网格 COHPCAR
    LAB = re.compile(r"No\.(\d+):([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?->([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?\(([\d.]+)\)")
    lines = gzip.open(D / "lobster_细网格" / "COHPCAR.lobster.gz", "rt").read().splitlines()
    ncohp, _, ne = (int(x) for x in lines[1].split()[:3])
    labs = lines[2:2 + ncohp]
    DD = np.array([list(map(float, l.split())) for l in lines[2 + ncohp:2 + ncohp + ne]])
    EE = DD[:, 0]
    rows = []
    for w in (0.3, 0.5, 1.0):
        tot = a_sp = b_sp = tete_v = 0.0
        for i, lab in enumerate(labs[1:], start=1):
            mm = LAB.match(lab)
            if not mm or mm.group(4) is None: continue
            e1, o1, e2, o2 = mm.group(2), mm.group(4), mm.group(5), mm.group(7)
            I = DD[:, 2 + 2*i]
            val = np.interp(0.0, EE, I) - np.interp(vbm_rel - w, EE, I)
            tot += val
            if e1 == "Te" and e2 == "Te": tete_v += val; continue
            cat, co, to = (e1, o1, o2) if e1 != "Te" else (e2, o2, o1)
            if co[1] == "s" and to[1] == "p":
                if cat == A_EL: a_sp += val
                elif cat == B_EL: b_sp += val
        rows.append({"material": MAT, "window_eV": w,
                     "grid_points_in_window": int(np.sum((EE >= vbm_rel - w) & (EE <= 0))),
                     "total_antibonding_eV_per_cell": round(tot, 3),
                     "A_s-Te_p_eV_per_cell": round(a_sp, 3), "B_s-Te_p_eV_per_cell": round(b_sp, 3),
                     "Te1-Te1_eV_per_cell": round(tete_v, 3),
                     "cation_s-Te_p_percent": round(100*(a_sp + b_sp)/tot, 1) if tot > 0 else None,
                     "A_share_of_cation_s-p_percent": round(100*a_sp/(a_sp + b_sp), 1) if (a_sp + b_sp) > 0 else None,
                     "A_element": A_EL, "B_element": B_EL,
                     "A_s-p_per_bond_eV": round(a_sp/12, 4), "B_s-p_per_bond_eV": round(b_sp/12, 4),
                     "reliable": w >= 0.5})
        print("  窗口", w, "cation_s-Te_p%=", rows[-1]["cation_s-Te_p_percent"])
    with open(D / "窗口表.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("wrote 结果.json, 窗口表.csv")

if __name__ == "__main__":
    main()