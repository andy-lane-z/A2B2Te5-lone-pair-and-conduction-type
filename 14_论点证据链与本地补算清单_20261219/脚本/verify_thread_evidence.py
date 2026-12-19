#!/usr/bin/env python3
"""
Re-derive, from files already in this repository, every number behind the paper thread:

  "In layered A2B2Te5 both cations carry electronically active s2 lone pairs, but in the
   static structure only the cation next to the van der Waals gap expresses its lone pair
   stereochemically (terminal Te1 vs bridging Te2). This B site hosts acceptor antisites that
   make the compounds p-type. Holes are the more favourable carriers, the strongly polar
   lattice screens the charged antisites, and the A cation (Sn > Pb) sets the hole mobility."

No DFT is run. Usage (from the repository root):

    python 14_论点证据链与本地补算清单_20261219/脚本/verify_thread_evidence.py .

Inputs (all repo-relative):
  13_孤对冻结畸变与轨道COHP_20261219/03_轨道分解COHP/<m>/lambda_1.00/COHPCAR.lobster.gz, 结果.json
  13_孤对冻结畸变与轨道COHP_20261219/02_能量与ELF/结果.json
  13_孤对冻结畸变与轨道COHP_20261219/01_冻结畸变结构/结构检查.json
  06_COGITO成键分析与COHP/结果/<m>/all_atoms.json
  08_介电复核/介电复核.json, 08_介电复核/源数据/<m>/{POSCAR,OUTCAR.gz}
  05_SOC_AMSET补算/<m>/04_AMSET输运/transport.json
  03_缺陷形成能与PN型数据/<m>.zip  (计算结果/全部顶点计算结果.json)
  11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv  (BoltzTraP2 CRTA on the PBE+SOC dense grid)

Outputs: 14_论点证据链与本地补算清单_20261219/结果/*.csv and 证据汇总.json
"""
import csv
import gzip
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219" / "结果"
OUT.mkdir(parents=True, exist_ok=True)

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
KB_300 = 0.025852  # eV


def A_of(m):
    return "Sn" if m.startswith("Sn") else "Pb"


def B_of(m):
    return "Sb" if "Sb" in m else "Bi"


def write_csv(name, rows):
    with open(OUT / name, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- 1. LOBSTER windows
LAB = re.compile(r"No\.(\d+):([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?->([A-Z][a-z]?)(\d+)(?:\[([^\]]+)\])?\(([\d.]+)\)")


def lobster(m, windows=(0.2, 0.5, 1.0)):
    res = json.loads((L13 / "03_轨道分解COHP/结果.json").read_text(encoding="utf-8"))[m]
    lines = gzip.open(L13 / f"03_轨道分解COHP/{m}/lambda_1.00/COHPCAR.lobster.gz", "rt").read().splitlines()
    ncohp, _, ne = (int(x) for x in lines[1].split()[:3])
    labels = lines[2:2 + ncohp]
    D = np.array([list(map(float, l.split())) for l in lines[2 + ncohp:2 + ncohp + ne]])
    E = D[:, 0]                      # eV, relative to E_F
    vbm = res["VBM_minus_EF_eV"]     # E_VBM - E_F
    A, B = A_of(m), B_of(m)
    rows = []
    for w in windows:
        tot = a_sp = b_sp = tete = 0.0
        for i, lab in enumerate(labels[1:], start=1):
            mm = LAB.match(lab)
            if not mm or mm.group(4) is None:   # skip the orbital-summed entries
                continue
            e1, o1, e2, o2 = mm.group(2), mm.group(4), mm.group(5), mm.group(7)
            I = D[:, 2 + 2 * i]                  # integrated pCOHP column (positive = antibonding)
            val = np.interp(0.0, E, I) - np.interp(vbm - w, E, I)
            tot += val
            if e1 == "Te" and e2 == "Te":
                tete += val
                continue
            cat, co, to = (e1, o1, o2) if e1 != "Te" else (e2, o2, o1)
            if co[1] == "s" and to[1] == "p":
                if cat == A:
                    a_sp += val
                elif cat == B:
                    b_sp += val
        rows.append({
            "material": m, "window_eV": w, "grid_points_in_window": int(np.sum((E >= vbm - w) & (E <= 0))),
            "total_antibonding_eV_per_cell": round(tot, 3),
            "A_s-Te_p_eV_per_cell": round(a_sp, 3), "B_s-Te_p_eV_per_cell": round(b_sp, 3),
            "Te1-Te1_eV_per_cell": round(tete, 3),
            "cation_s-Te_p_percent": round(100 * (a_sp + b_sp) / tot, 1) if tot > 0 else None,
            "A_share_of_cation_s-p_percent": round(100 * a_sp / (a_sp + b_sp), 1) if a_sp + b_sp > 0 else None,
            "A_element": A, "B_element": B,
            "A_s-p_per_bond_eV": round(a_sp / 12, 4), "B_s-p_per_bond_eV": round(b_sp / 12, 4),
            "reliable": w >= 0.5,
        })
    g = res["groups"]
    a_keys = [k for k in g if k.startswith("A-")]
    bonds = {
        "material": m, "PBE_gap_eV_noSOC": round(res["gap_eV"], 4), "E_VBM_minus_E_F_eV": round(vbm, 4),
        "abs_charge_spilling_percent": res["spilling"]["abs_percent"],
        "B_short_over_long_ICOHP": round(g["B-Te1"]["icohp_EF_mean_eV"] / g["B-Te2"]["icohp_EF_mean_eV"], 3),
        "A_Te2_over_Te3_ICOHP": round(g["A-Te2"]["icohp_EF_mean_eV"] / g["A-Te3"]["icohp_EF_mean_eV"], 3) if len(a_keys) == 2 else None,
        "Te1-Te1_ICOHP_at_EF_eV": round(g["Te1...Te1"]["icohp_EF_mean_eV"], 3) if "Te1...Te1" in g else None,
    }
    return rows, bonds


# ---------------------------------------------------------------- 2. COGITO on-site quantities
def cogito(m):
    d = json.loads((ROOT / f"06_COGITO成键分析与COHP/结果/{m}/all_atoms.json").read_text())
    atoms = d if isinstance(d, list) else list(d.values())
    out = {}
    for a in atoms:
        e = a["elem"]
        if e == "Te" or e in out:
            continue
        sp = a["orb-orb dict"].get("s-p", {}).get("bond_occup")
        out[e] = {
            "mulliken_s": round(a["mulli_occup"]["s"][0], 3),
            "onsite_s_occupation": round(a["onsite_occup"]["s"][0], 3),
            "s_orbital_energy_eV": round(a["orb_energies"]["s"][0][0], 2),
            "onsite_s-p_mixing": round(float(np.max(np.abs(np.array(sp)))), 4) if sp is not None else 0.0,
        }
    return out


# ---------------------------------------------------------------- 3. frozen distortion + ELF
def frozen(m):
    d = json.loads((L13 / "02_能量与ELF/结果.json").read_text(encoding="utf-8"))["materials"][m]
    s = json.loads((L13 / "01_冻结畸变结构/结构检查.json").read_text(encoding="utf-8"))[m]
    delta = float(np.mean([abs(v) for v in s["delta_B_A"].values()]))  # |delta_B| at lambda = 1
    l0, l05, l1 = d["0.00"], d["0.50"], d["1.00"]
    e0 = l0["E_minus_E1_meV_per_B"] / 1000.0
    f0 = l0["Fz_B_atom1_eV_per_A"]
    k_e = 2 * e0 / delta ** 2
    k_f = f0 / delta
    return {
        "material": m, "delta_B_A": round(delta, 4),
        "E_lambda0_minus_E1_meV_per_B": round(l0["E_minus_E1_meV_per_B"], 2),
        "E(0.5)/E(0)_harmonic=0.25": round(l05["E_minus_E1_meV_per_B"] / l0["E_minus_E1_meV_per_B"], 4),
        "Fz_B_lambda0_eV_per_A": round(f0, 4),
        "k_from_energy_eV_per_A2": round(k_e, 2), "k_from_force_eV_per_A2": round(k_f, 2),
        "thermal_rms_300K_A": round(float(np.sqrt(KB_300 / k_f)), 3),
        "DeltaELF_B_lambda1": round(l1["DeltaELF_B"], 4), "DeltaELF_B_lambda0": round(l0["DeltaELF_B"], 4),
        "DeltaELF_retained_at_lambda0": round(l0["DeltaELF_B"] / l1["DeltaELF_B"], 3),
        "shell_odd_retained_at_lambda0": round(l0["odd_max_B_shell_0.45_1.3"] / l1["odd_max_B_shell_0.45_1.3"], 3),
        "shell_odd_max_at_r_A(lambda0,lambda1)": f'{l0["odd_max_B_at_r"]:.2f},{l1["odd_max_B_at_r"]:.2f}',
        "max_abs_DeltaELF_A": round(max(abs(d[k]["DeltaELF_A"]) for k in d), 4),
    }


# ---------------------------------------------------------------- 4. Born charges + dielectric
def born(m):
    P = (ROOT / f"08_介电复核/源数据/{m}/POSCAR").read_text().splitlines()
    el, n = P[5].split(), list(map(int, P[6].split()))
    species = [e for e, k in zip(el, n) for _ in range(k)]
    z = np.array([float(P[8 + i].split()[2]) for i in range(sum(n))])
    L = gzip.open(ROOT / f"08_介电复核/源数据/{m}/OUTCAR.gz", "rt").read().splitlines()
    i = [j for j, l in enumerate(L) if "BORN EFFECTIVE CHARGES" in l][-1] + 2
    Z = []
    while len(Z) < sum(n):
        if L[i].strip().startswith("ion"):
            Z.append(np.array([list(map(float, L[i + k].split()[1:4])) for k in (1, 2, 3)]))
            i += 4
        else:
            i += 1
    # assign Te sites by distance from the slab centre (Te3 at z=0; Te1 next to the gap at |z|~0.43)
    zz = np.minimum(z % 1.0, 1 - z % 1.0)
    te = sorted([(zz[j], j) for j, s in enumerate(species) if s == "Te"])
    site = {}
    for j, s in enumerate(species):
        if s == A_of(m):
            site[j] = "A"
        elif s == B_of(m):
            site[j] = "B"
    site[te[0][1]] = "Te3"
    for _, j in te[1:3]:
        site[j] = "Te2"
    for _, j in te[3:]:
        site[j] = "Te1"
    out = {}
    for lab in ("A", "B", "Te1", "Te2", "Te3"):
        js = [j for j in site if site[j] == lab]
        xx = float(np.mean([Z[j][0, 0] for j in js]))
        zz_ = float(np.mean([Z[j][2, 2] for j in js]))
        out[lab] = {"Zxx": round(xx, 2), "Zzz": round(zz_, 2), "Zzz/Zxx": round(zz_ / xx, 2)}
    return out


def dielectric(m):
    v = json.loads((ROOT / "08_介电复核/介电复核.json").read_text(encoding="utf-8"))[m]
    out = {"pop_frequency_THz": v["pop_frequency"]}
    for ax, i in (("xx", 0), ("zz", 2)):
        ei, e0, eion = v["eps_inf"][i][i], v["eps_static"][i][i], v["eps_ion"][i][i]
        out[f"eps_inf_{ax}"] = round(ei, 1)
        out[f"eps_ion_{ax}"] = round(eion, 1)
        out[f"eps_0_{ax}"] = round(e0, 1)
        out[f"Frohlich_1/einf-1/e0_{ax}_x1e3"] = round(1e3 * (1 / ei - 1 / e0), 2)
    return out


# ---------------------------------------------------------------- 5. transport (SOC AMSET, 300 K)
def transport(m, T=300):
    d = json.loads((ROOT / f"05_SOC_AMSET补算/{m}/04_AMSET输运/transport.json").read_text())
    it = d["temperatures"].index(T)
    dop = np.array(d["doping"])
    rows = []
    for tgt in (1e19, 1e20, -1e19, -1e20):
        i = int(np.argmin(abs(dop - tgt)))
        S = np.diag(np.array(d["seebeck"])[i, it])
        sg = np.diag(np.array(d["conductivity"])[i, it])
        mob = {k: np.diag(np.array(v)[i, it]) for k, v in d["mobility"].items()}
        rows.append({
            "material": m, "doping_cm3": f"{dop[i]:+.0e}",
            "S_avg_uV_K": round(float(np.mean(np.abs(S))), 1),
            "sigma_avg_S_m": float(f"{np.mean(sg):.3e}"),
            "PF_avg_mW_mK2": round(float(np.mean(sg * S ** 2)) * 1e-12 * 1e3, 3),
            "mu_overall_xx/zz": f'{mob["overall"][0]:.0f}/{mob["overall"][2]:.0f}',
            "mu_POP_xx/zz": f'{mob["POP"][0]:.0f}/{mob["POP"][2]:.0f}',
            "mu_IMP_xx/zz": f'{mob["IMP"][0]:.0f}/{mob["IMP"][2]:.0f}',
            "mu_ADP_xx/zz": f'{mob["ADP"][0]:.0f}/{mob["ADP"][2]:.0f}',
            "IMP_over_POP_xx": round(float(mob["IMP"][0] / mob["POP"][0]), 1),
            "sigma_zz/xx": round(float(sg[2] / sg[0]), 2),
            "mu_overall_avg": round(float(np.mean(mob["overall"])), 0),
        })
    return rows


# ---------------------------------------------------------------- 6. defects (existing, see caveats)
def defects(m):
    A, B = A_of(m), B_of(m)
    z = zipfile.ZipFile(ROOT / f"03_缺陷形成能与PN型数据/{m}.zip")
    out = []
    for v in json.loads(z.read("计算结果/全部顶点计算结果.json")):
        md = v["minimum_defect"]
        host, site = md["name"].split("_")[:2]
        cls = ("A_B" if host == A and site == B else "B_Te" if host == B and site == "Te"
               else "B_A" if host == B and site == A else md["name"])
        out.append({"material": m, "vertex": v["vertex"], "lowest": md["name"], "class": cls,
                    "q": md["q_min"], "Ef_eV": md["formation_energy_eV"],
                    "type": v["carrier_type_model"], "log10_p_over_n": round(float(np.log10(v["p_over_n"])), 2)})
    return out


# ---------------------------------------------------------------- 7. conductivity effective mass (CRTA)
def bt2_masses(T="300.0"):
    """m_c* = |c| e^2 / (sigma/tau), from rows the 2026-10-17 audit marked reliable."""
    e, me = 1.602176634e-19, 9.1093837e-31
    rows = []
    with open(ROOT / "11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r["temperature_K"] != T:
                continue
            c = abs(float(r["target_carrier_conc_cm-3"])) * 1e6

            def mc(key):
                return round(c * e * e / float(r[key]) / me, 3)

            rows.append({"material": r["material"], "target": r["target_label"],
                         "S_uV_K": round(float(r["S_uV_K"]), 1),
                         "m_c_avg_me": mc("sigma_over_tau_S_per_m_s"),
                         "m_c_inplane_me": mc("sigma_in_plane_S_per_m_s"),
                         "m_c_zz_me": mc("sigma_zz_S_per_m_s"),
                         "reliability": r["reliability"]})
    return sorted(rows, key=lambda r: (r["material"], r["target"]))


def main():
    win_rows, bond_rows, fro_rows, onsite_rows, born_rows, diel_rows, tr_rows, def_rows = ([] for _ in range(8))
    for m in MATS:
        w, b = lobster(m)
        win_rows += w
        bond_rows.append(b)
        fro_rows.append(frozen(m))
        for e, v in cogito(m).items():
            onsite_rows.append({"material": m, "element": e, "site": "A" if e == A_of(m) else "B", **v})
        for s, v in born(m).items():
            born_rows.append({"material": m, "site": s, **v})
        diel_rows.append({"material": m, **dielectric(m)})
        tr_rows += transport(m)
        def_rows += defects(m)

    write_csv("01_价带顶反键来源_窗口.csv", win_rows)
    write_csv("02_LOBSTER键比与投影质量.csv", bond_rows)
    write_csv("03_阳离子位上s布居与s-p混合.csv", onsite_rows)
    write_csv("04_冻结畸变与ELF核查.csv", fro_rows)
    write_csv("05_玻恩有效电荷.csv", born_rows)
    write_csv("06_介电常数与Frohlich因子.csv", diel_rows)
    write_csv("07_输运_p与n对比_300K.csv", tr_rows)
    write_csv("08_缺陷顶点汇总.csv", def_rows)
    mass_rows = bt2_masses()
    write_csv("09_电导有效质量_BoltzTraP2.csv", mass_rows)

    # pairwise element ranking of per-bond s-p antibonding (1 eV window)
    rank = []
    for r in win_rows:
        if r["window_eV"] != 1.0:
            continue
        m = r["material"]
        a = r["A_s-p_per_bond_eV"]
        b = r["B_s-p_per_bond_eV"]
        rank.append(f"{m}: {A_of(m) if a > b else B_of(m)} > {B_of(m) if a > b else A_of(m)}")

    p_n = {}
    for m in MATS:
        rr = {r["doping_cm3"]: r for r in tr_rows if r["material"] == m}
        p, n = rr["+1e+20"], rr["-1e+20"]
        p_n[m] = {"PF_p/PF_n": round(p["PF_avg_mW_mK2"] / n["PF_avg_mW_mK2"], 2),
                  "S_p/S_n": round(p["S_avg_uV_K"] / n["S_avg_uV_K"], 2),
                  "sigma_p/sigma_n": round(p["sigma_avg_S_m"] / n["sigma_avg_S_m"], 2)}

    summary = {
        "claim1_both_sites_electronically_active": {
            "window_1eV_cation_s-p_percent": [r["cation_s-Te_p_percent"] for r in win_rows if r["window_eV"] == 1.0],
            "window_0.5eV_cation_s-p_percent": [r["cation_s-Te_p_percent"] for r in win_rows if r["window_eV"] == 0.5],
            "pairwise_per_bond_ranking_1eV": rank,
        },
        "claim2_only_B_expressed": {
            "onsite_s-p_mixing": {f'{r["material"]}:{r["element"]}': r["onsite_s-p_mixing"] for r in onsite_rows},
            "LOBSTER_B_short/long": [b["B_short_over_long_ICOHP"] for b in bond_rows],
            "LOBSTER_A_Te2/Te3": [b["A_Te2_over_Te3_ICOHP"] for b in bond_rows],
            "frozen_distortion": fro_rows,
        },
        "claim5_polar_lattice": {"born": born_rows, "dielectric": diel_rows},
        "claim4_p_vs_n_1e20": p_n,
        "claim3_defects": {
            "class_counts": {c: sum(1 for r in def_rows if r["class"] == c) for c in sorted({r["class"] for r in def_rows})},
            "p_type_vertices": sum(1 for r in def_rows if r["type"] == "p"),
            "vertices": len(def_rows),
            "negative_lowest_Ef": sum(1 for r in def_rows if r["Ef_eV"] < 0),
        },
        "claim6_A_sets_hole_mobility": {
            "hole_mobility_avg_1e20_AMSET": {m: next(r["mu_overall_avg"] for r in tr_rows
                                                     if r["material"] == m and r["doping_cm3"] == "+1e+20") for m in MATS},
            "hole_m_c_1e20_BoltzTraP2": {r["material"]: [r["m_c_avg_me"], r["m_c_inplane_me"], r["m_c_zz_me"]]
                                         for r in mass_rows if r["target"] == "p_1e20"},
            "A_share_of_cation_s-p_0.5eV_percent": {r["material"]: r["A_share_of_cation_s-p_percent"]
                                                    for r in win_rows if r["window_eV"] == 0.5},
        },
        "materials_order": MATS,
    }
    (OUT / "证据汇总.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")

    print("pairwise per-bond s-p ranking (1 eV):", rank)
    print("cation s-p % (1 eV):", summary["claim1_both_sites_electronically_active"]["window_1eV_cation_s-p_percent"])
    print("cation s-p % (0.5 eV):", summary["claim1_both_sites_electronically_active"]["window_0.5eV_cation_s-p_percent"])
    print("on-site s-p:", summary["claim2_only_B_expressed"]["onsite_s-p_mixing"])
    print("p/n at 1e20:", p_n)
    print("defects:", summary["claim3_defects"])
    print("claim6:", summary["claim6_A_sets_hole_mobility"])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
