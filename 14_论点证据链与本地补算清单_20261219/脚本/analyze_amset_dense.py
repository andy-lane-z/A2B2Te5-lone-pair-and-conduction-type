#!/usr/bin/env python3
"""L4-2 analysis: AMSET on the dense PBE+SOC mesh versus the 12x12x2 result (task sheet section 9).

Reads   13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核/<m>/<run>/transport.json
        run = R0_coarse | conv_if<N> | dense_if<N> | epsinf_half_if<N>
              (+ R0_coarse_plain051: the same R0 with plain AMSET 0.5.1, no AutoZT fixes; reference only)
Compares with
        05_SOC_AMSET补算/<m>/04_AMSET输运/transport.json   (the numbers in the figures now; run with
                                                          the amset_clean env = AMSET 0.4.19, to be
                                                          confirmed from its amset.log banner)
        11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv    (BoltzTraP2, dense mesh, CRTA)
Writes  14_…/结果/12_AMSET致密网格复核_逐个计算.csv, _汇总.csv, _汇总.json

All quantities use the same definitions as 10_脚本/fig_bands_holes.py (pf_split):
diagonal averages; PF = mean_i(sigma_ii * S_ii^2) in mW m^-1 K^-2; 300 K.

Usage:
  python 14_…/脚本/analyze_amset_dense.py .                      # analyse uploaded results
  python 14_…/脚本/analyze_amset_dense.py . --dry-run            # self-test: feeds the current
                                                                   # transport.json in as every run
  python 14_…/脚本/analyze_amset_dense.py . --eigcheck <EIGENVAL> --material Pb2Bi2Te5
        # a regenerated dense VASP run must reproduce the archived dense EIGENVAL
"""
import argparse
import csv
import json
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
SN, PB = MATS[:2], MATS[2:]
T = 300
DOPINGS = (1e20, 1e19)
MAIN = 1e20

# decision thresholds (task sheet section 9, L4-2)
# R0 = the archived 12x12x2 bands rerun with AMSET 0.5.1. AMSET 0.5.0 fixed the wavefunction overlaps
# for transitions across the zone boundary ("can alter transport properties where the band edge is at a
# reciprocal zone-boundary and POP dominates"); Pb2Bi2Te5 has both edges at A = (0, 0, 1/2) on that mesh.
# So R0 vs archived = version effect (+ wavefunction regeneration). S follows the bands and is the
# pipeline check; sigma, mu and PF carry the version effect, which is reported, not a stop.
R0_S_OK, R0_STOP = 0.05, 0.10           # |rel diff| of S at +-1e20: R0 vs archived
VER_BIG = 0.20                          # |rel change| of PF or PF_p/PF_n from the version: report
CONV_S, CONV_MU = 0.05, 0.10            # successive interpolation factors
MESH_S, MESH_PF = 0.10, 0.20            # dense vs baseline
BT2_FRAC = 0.85                         # electron S of Pb compounds reaches BoltzTraP2 level
EIG_TOL = 0.002                         # eV, regenerated vs archived dense EIGENVAL

# From 2026-12-21 every run uses AMSET 0.5.1 + AutoZT's runtime fixes (amset_desym_fix incl. the SOC branch,
# amset_fermi_fix). R0_coarse_plain051 (optional) is the first R0 with plain 0.5.1; with it the R0 change splits
# into version_only_effect (plain 0.5.1 vs archived 0.4.19) and fix_effect (fixed vs plain 0.5.1).
# 2026-12-22: amset_desym_fix never triggers in this project (ISYM = -1 bases, wavefunction.h5 already on the full
# grid, AMSET skips de-symmetrization), so fix_effect measures amset_fermi_fix alone (Fermi-level fallback,
# NaN guard, zero-rate interpolation guard) and is expected to be small.
PLAIN = "R0_coarse_plain051"
RUN_RE = re.compile(r"^(R0_coarse|R0_coarse_plain051|conv_if(\d+)|dense_if(\d+)|epsinf_half_if(\d+))$")


# ---------------------------------------------------------------------------- reading
def metrics(t, doping):
    dop = np.array(t["doping"])
    i = int(np.argmin(abs(dop - doping)))
    if abs(dop[i] / doping - 1) > 1e-3:
        return None
    it = t["temperatures"].index(T)
    S = np.diag(np.array(t["seebeck"])[i, it])
    sg = np.diag(np.array(t["conductivity"])[i, it])
    mob = {k: np.diag(np.array(v)[i, it]) for k, v in t["mobility"].items()}
    pf = float(np.mean(sg * (S * 1e-6) ** 2)) * 1e3
    out = dict(S_xx=float(S[0]), S_zz=float(S[2]), S_avg=float(np.mean(abs(S))),
               sigma=float(sg.mean()), PF=pf,
               S_eff=float(np.sqrt(pf * 1e-3 / sg.mean()) * 1e6),
               mu=float(mob["overall"].mean()), mu_xx=float(mob["overall"][0]),
               mu_zz=float(mob["overall"][2]), E_F=float(np.array(t["fermi_levels"])[i, it]))
    for k in ("ADP", "IMP", "POP"):
        if k in mob:
            out[f"mu_{k}"] = float(mob[k].mean())
    return out


def carriers(path):
    t = json.loads(Path(path).read_text())
    res = {}
    for d in DOPINGS:
        for c, sgn in (("p", 1), ("n", -1)):
            m = metrics(t, sgn * d)
            if m is not None:
                res[(c, d)] = m
    return res


def pf_split(res):
    p, n = res.get(("p", MAIN)), res.get(("n", MAIN))
    if not (p and n):
        return {}
    return dict(pf_ratio=p["PF"] / n["PF"], seebeck_term=(p["S_eff"] / n["S_eff"]) ** 2,
                sigma_term=p["sigma"] / n["sigma"])


def bt2(root):
    out = {}
    with open(root / "11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            lab = r["target_label"]
            mt = re.match(r"([pn])_1e(\d+)$", lab)
            if float(r["temperature_K"]) == T and mt:
                out[(r["material"], mt.group(1), 10.0 ** int(mt.group(2)))] = dict(
                    S=abs(float(r["S_uV_K"])), reliability=r["reliability"])
    return out


def rel(a, b):
    return (a - b) / b if b else float("nan")


def maxrel(new, ref, keys, cases=(("p", MAIN), ("n", MAIN))):
    vals = [abs(rel(new[c][k], ref[c][k])) for c in cases for k in keys if c in new and c in ref]
    return max(vals) if vals else None


# ---------------------------------------------------------------------------- analysis
def analyse(root, results, outdir):
    arch = {m: carriers(root / "05_SOC_AMSET补算" / m / "04_AMSET输运/transport.json") for m in MATS}
    bt = bt2(root)
    runs = {m: {} for m in MATS}
    for m in MATS:
        d = results / m
        if not d.is_dir():
            continue
        for sub in sorted(d.iterdir()):
            if RUN_RE.match(sub.name) and (sub / "transport.json").exists():
                runs[m][sub.name] = carriers(sub / "transport.json")

    rows, summ = [], {}
    for m in MATS:
        s = dict(material=m, runs=sorted(runs[m]))
        # ---- R0: archived 12x12x2 bands, today's AMSET. Pipeline check (S) + version effect (sigma, mu, PF)
        base, base_name = arch[m], "archived_05 (no R0: different AMSET version, comparison mixed)"
        if "R0_coarse" in runs[m]:
            r0 = runs[m]["R0_coarse"]
            dS = maxrel(r0, arch[m], ("S_avg",))
            s["R0_max_rel_dS"] = dS
            s["R0_verdict"] = ("bands reproduced" if dS <= R0_S_OK else
                               "S differs 5-10 %: report, continue" if dS <= R0_STOP else
                               "STOP: S not reproduced, bands or pipeline differ; report")
            a_sp, r_sp = pf_split(arch[m]), pf_split(r0)
            ve = dict(max_rel_dsigma=maxrel(r0, arch[m], ("sigma",)), max_rel_dmu=maxrel(r0, arch[m], ("mu",)),
                      max_rel_dPF=maxrel(r0, arch[m], ("PF",)),
                      pf_ratio_archived=a_sp.get("pf_ratio"), pf_ratio_R0=r_sp.get("pf_ratio"))
            for c in "pn":
                if (c, MAIN) in r0 and (c, MAIN) in arch[m]:
                    ve[f"mu_{c}_archived"], ve[f"mu_{c}_R0"] = arch[m][(c, MAIN)]["mu"], r0[(c, MAIN)]["mu"]
            if ve["pf_ratio_archived"] and ve["pf_ratio_R0"]:
                ve["rel_dpf_ratio"] = rel(ve["pf_ratio_R0"], ve["pf_ratio_archived"])
            s["version_effect"] = ve
            s["version_effect_large"] = bool((ve["max_rel_dPF"] or 0) > VER_BIG
                                             or abs(ve.get("rel_dpf_ratio", 0)) > VER_BIG)
            s["holes_win_R0"] = bool((ve["pf_ratio_R0"] or 0) > 1)
            base, base_name = r0, "R0_coarse"
            if PLAIN in runs[m]:
                pl = runs[m][PLAIN]
                p_sp = pf_split(pl)
                s["version_only_effect"] = dict(
                    max_rel_dS=maxrel(pl, arch[m], ("S_avg",)), max_rel_dmu=maxrel(pl, arch[m], ("mu",)),
                    max_rel_dPF=maxrel(pl, arch[m], ("PF",)), pf_ratio_plain051=p_sp.get("pf_ratio"))
                s["fix_effect"] = dict(
                    max_rel_dS=maxrel(r0, pl, ("S_avg",)), max_rel_dmu=maxrel(r0, pl, ("mu",)),
                    max_rel_dPF=maxrel(r0, pl, ("PF",)), pf_ratio_plain051=p_sp.get("pf_ratio"),
                    pf_ratio_fixed=r_sp.get("pf_ratio"))
        elif PLAIN in runs[m]:
            # Only the plain 0.5.1 R0 is in: preliminary version effect (fermi_fix is the only other change and
            # is expected to be small). Not used as baseline; the formal numbers wait for R0_coarse.
            pl = runs[m][PLAIN]
            a_sp, p_sp = pf_split(arch[m]), pf_split(pl)
            s["version_only_effect"] = dict(
                preliminary=True, max_rel_dS=maxrel(pl, arch[m], ("S_avg",)),
                max_rel_dsigma=maxrel(pl, arch[m], ("sigma",)), max_rel_dmu=maxrel(pl, arch[m], ("mu",)),
                max_rel_dPF=maxrel(pl, arch[m], ("PF",)),
                pf_ratio_archived=a_sp.get("pf_ratio"), pf_ratio_plain051=p_sp.get("pf_ratio"))
        s["baseline"] = base_name
        # ---- convergence in interpolation factor
        # conv_if<f> (300 K, +-1e20) and dense_if<f> (all dopings, 300 K) both hold the +-1e20 cases, so a full
        # dense run also serves as a convergence point (2026-12-24: dense_if1 + conv_if2 on Pb2Bi2Te5).
        conv = {int(RUN_RE.match(k).group(2)): v for k, v in runs[m].items() if k.startswith("conv_")}
        conv.update({int(RUN_RE.match(k).group(3)): v for k, v in runs[m].items() if k.startswith("dense_")})
        conv = sorted(conv.items())
        if len(conv) >= 2:
            steps = []
            for (f1, a), (f2, b) in zip(conv, conv[1:]):
                dS, dmu = maxrel(b, a, ("S_avg",)), maxrel(b, a, ("mu",))
                steps.append(dict(step=f"{f1}->{f2}", max_rel_dS=dS, max_rel_dmu=dmu,
                                  converged=bool(dS <= CONV_S and dmu <= CONV_MU)))
            s["convergence"] = steps
            ok = [st for st in steps if st["converged"]]
            # The lower factor of the first converged step: the 24 h QOS limit allows factor 1 on the dense mesh for
            # all four compounds, factor 2 only for some (2026-12-24).
            s["chosen_factor"] = int(ok[0]["step"].split("->")[0]) if ok else None
        # ---- dense versus baseline
        dense = sorted((int(RUN_RE.match(k).group(3)), k) for k in runs[m] if k.startswith("dense_"))
        if dense:
            f, name = dense[-1]                      # the largest factor uploaded
            new = runs[m][name]
            s["dense_run"] = name
            s["dense_max_rel_dS"] = maxrel(new, base, ("S_avg",))
            s["dense_max_rel_dPF"] = maxrel(new, base, ("PF",))
            s["mesh_ok"] = bool(s["dense_max_rel_dS"] <= MESH_S and s["dense_max_rel_dPF"] <= MESH_PF)
            s["baseline_split"], s["dense_split"] = pf_split(base), pf_split(new)
            s["holes_win_dense"] = bool(s["dense_split"].get("pf_ratio", 0) > 1)
            s["S_n_1e20"] = dict(baseline=base[("n", MAIN)]["S_avg"], dense=new[("n", MAIN)]["S_avg"],
                                 bt2=bt.get((m, "n", MAIN), {}).get("S"))
            s["S_p_1e20"] = dict(baseline=base[("p", MAIN)]["S_avg"], dense=new[("p", MAIN)]["S_avg"],
                                 bt2=bt.get((m, "p", MAIN), {}).get("S"))
            if m in PB and s["S_n_1e20"]["bt2"]:
                s["S_n_dense_over_bt2"] = s["S_n_1e20"]["dense"] / s["S_n_1e20"]["bt2"]
                s["low_electron_S_was_mesh_artefact"] = bool(s["S_n_dense_over_bt2"] >= BT2_FRAC)
            s["mu_p_1e20"] = dict(baseline=base[("p", MAIN)]["mu"], dense=new[("p", MAIN)]["mu"])
            # optional eps_inf x 0.5 at the same factor
            eps = f"epsinf_half_if{f}"
            if eps in runs[m]:
                e = runs[m][eps]
                s["epsinf_half"] = {c: dict(rel_mu_POP=rel(e[(c, MAIN)]["mu_POP"], new[(c, MAIN)]["mu_POP"]),
                                            rel_mu=rel(e[(c, MAIN)]["mu"], new[(c, MAIN)]["mu"]),
                                            rel_PF=rel(e[(c, MAIN)]["PF"], new[(c, MAIN)]["PF"]))
                                    for c in "pn"}
                s["epsinf_half"]["pf_ratio"] = pf_split(e).get("pf_ratio")
        summ[m] = s
        # ---- long table
        for run, res in [("archived_05", arch[m])] + sorted(runs[m].items()):
            for (c, d), v in sorted(res.items()):
                r = dict(material=m, run=run, carrier=c, doping_cm3=d, T_K=T, **v)
                r["rel_S_vs_archived"] = rel(v["S_avg"], arch[m][(c, d)]["S_avg"]) if (c, d) in arch[m] else None
                r["rel_PF_vs_archived"] = rel(v["PF"], arch[m][(c, d)]["PF"]) if (c, d) in arch[m] else None
                r["bt2_S_avg"] = bt.get((m, c, d), {}).get("S")
                rows.append(r)

    # ---- across compounds: hole mobility Sn > Pb (C6)
    glob = {}
    immediate = [m for m in MATS if str(summ[m].get("R0_verdict", "")).startswith("STOP")]
    immediate += [m for m in MATS if summ[m].get("holes_win_R0") is False or summ[m].get("version_effect_large")]
    if all("R0_coarse" in runs[m] for m in MATS):
        mu_r = {m: runs[m]["R0_coarse"][("p", MAIN)]["mu"] for m in MATS}
        glob["hole_mu_Sn_gt_Pb_R0"] = bool(min(mu_r[m] for m in SN) > max(mu_r[m] for m in PB))
    if all("dense_run" in summ[m] for m in MATS):
        mu_b = {m: summ[m]["mu_p_1e20"]["baseline"] for m in MATS}
        mu_d = {m: summ[m]["mu_p_1e20"]["dense"] for m in MATS}
        glob.update(hole_mu_Sn_gt_Pb_baseline=bool(min(mu_b[m] for m in SN) > max(mu_b[m] for m in PB)),
                    hole_mu_Sn_gt_Pb_dense=bool(min(mu_d[m] for m in SN) > max(mu_d[m] for m in PB)),
                    holes_win_all_dense=all(summ[m]["holes_win_dense"] for m in MATS),
                    mesh_ok_all=all(summ[m]["mesh_ok"] for m in MATS))
        immediate += [m for m in MATS if not summ[m]["holes_win_dense"]]
    glob["report_immediately"] = sorted(set(immediate))

    outdir.mkdir(parents=True, exist_ok=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(outdir / "12_AMSET致密网格复核_逐个计算.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    flat = []
    for m, s in summ.items():
        flat.append({k: (json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v)
                     for k, v in s.items()})
    fk = list(dict.fromkeys(k for r in flat for k in r))
    with open(outdir / "12_AMSET致密网格复核_汇总.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fk)
        w.writeheader()
        w.writerows(flat)
    (outdir / "12_AMSET致密网格复核_汇总.json").write_text(
        json.dumps(dict(thresholds=dict(R0_S_OK=R0_S_OK, R0_STOP=R0_STOP, VER_BIG=VER_BIG, CONV_S=CONV_S, CONV_MU=CONV_MU,
                                        MESH_S=MESH_S, MESH_PF=MESH_PF, BT2_FRAC=BT2_FRAC),
                        per_material=summ, across=glob), ensure_ascii=False, indent=1))
    return summ, glob


# ---------------------------------------------------------------------------- EIGENVAL check
def read_eigenval(path):
    lines = Path(path).read_text().splitlines()
    nelect, nk, nb = (int(x) for x in lines[5].split()[:3])
    ks, E, i = [], np.zeros((nk, nb)), 7
    for k in range(nk):
        ks.append([float(x) for x in lines[i].split()[:3]])
        for b in range(nb):
            E[k, b] = float(lines[i + 1 + b].split()[1])
        i += nb + 2
    return nelect, np.array(ks), E


def eigcheck(root, new, m):
    ref = root / "A2B2Te5_SOC_dense/materials" / m / "ke-dft-cpu/result/step3_uniform/EIGENVAL"
    ne1, k1, E1 = read_eigenval(ref)
    ne2, k2, E2 = read_eigenval(new)
    assert (ne1, E1.shape) == (ne2, E2.shape), ((ne1, E1.shape), (ne2, E2.shape))
    assert np.abs(k1 - k2).max() < 1e-6, "k-point lists differ"
    lo, hi = ne1 - 8, ne1 + 8                     # SOC: one electron per band; VB top is band NELECT
    d_raw = np.abs(E1[:, lo:hi] - E2[:, lo:hi]).max()
    vbm1, vbm2 = E1[:, ne1 - 1].max(), E2[:, ne1 - 1].max()
    d_al = np.abs((E1[:, lo:hi] - vbm1) - (E2[:, lo:hi] - vbm2)).max()
    gap1 = E1[:, ne1].min() - vbm1
    gap2 = E2[:, ne1].min() - vbm2
    ok = bool(d_al <= EIG_TOL)
    print(json.dumps(dict(material=m, bands=f"{lo + 1}-{hi}", max_abs_dE_raw_eV=d_raw,
                          max_abs_dE_VBM_aligned_eV=d_al, gap_archived_eV=gap1, gap_new_eV=gap2,
                          reproduces=ok, tolerance_eV=EIG_TOL), indent=1))
    return ok


# ---------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", nargs="?", default=".")
    ap.add_argument("--results")
    ap.add_argument("--out")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--eigcheck")
    ap.add_argument("--material")
    a = ap.parse_args()
    root = Path(a.root).resolve()
    here = root / "14_论点证据链与本地补算清单_20261219"
    if a.eigcheck:
        raise SystemExit(0 if eigcheck(root, a.eigcheck, a.material) else 1)
    results = Path(a.results) if a.results else root / "13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核"
    out = Path(a.out) if a.out else here / "结果"
    tmp = None
    if a.dry_run:
        tmp = Path(tempfile.mkdtemp())
        results, out = tmp / "results", tmp / "out"
        for m in MATS:
            src = root / "05_SOC_AMSET补算" / m / "04_AMSET输运/transport.json"
            names = ["R0_coarse", PLAIN, "dense_if1"] + (["conv_if2"] if m == "Pb2Bi2Te5" else []) \
                + (["epsinf_half_if1"] if m in ("Sn2Sb2Te5", "Pb2Bi2Te5") else [])
            for n in names:
                (results / m / n).mkdir(parents=True)
                shutil.copy2(src, results / m / n / "transport.json")
    summ, glob = analyse(root, results, out)
    for m, s in summ.items():
        line = f"{m}: runs={s['runs']}"
        if "R0_verdict" in s:
            ve = s["version_effect"]
            line += (f" | R0 dS {s['R0_max_rel_dS']:.3f} ({s['R0_verdict']}); version effect: dPF "
                     f"{ve['max_rel_dPF']:.3f}, PFp/PFn {ve['pf_ratio_archived']:.2f}->{ve['pf_ratio_R0']:.2f}"
                     f"{' LARGE' if s['version_effect_large'] else ''}")
        if "fix_effect" in s:
            fe, vo = s["fix_effect"], s["version_only_effect"]
            line += (f" | split: version only dPF {vo['max_rel_dPF']:.3f}, fermi_fix dPF {fe['max_rel_dPF']:.3f}"
                     f" dS {fe['max_rel_dS']:.3f}")
        elif s.get("version_only_effect", {}).get("preliminary"):
            vo = s["version_only_effect"]
            line += (f" | PRELIMINARY (plain 0.5.1 only): dS {vo['max_rel_dS']:.3f}, dPF {vo['max_rel_dPF']:.3f}, "
                     f"PFp/PFn {vo['pf_ratio_archived']:.2f}->{vo['pf_ratio_plain051']:.2f}")
        if "chosen_factor" in s:
            line += f" | conv factor {s['chosen_factor']}"
        if "dense_run" in s:
            line += (f" | {s['dense_run']} vs {s['baseline']}: dS {s['dense_max_rel_dS']:.3f} "
                     f"dPF {s['dense_max_rel_dPF']:.3f} mesh_ok={s['mesh_ok']} "
                     f"PFp/PFn {s['baseline_split']['pf_ratio']:.2f}->{s['dense_split']['pf_ratio']:.2f} "
                     f"S_n {s['S_n_1e20']['baseline']:.0f}->{s['S_n_1e20']['dense']:.0f} (BT2 {s['S_n_1e20']['bt2']:.0f})")
            if "low_electron_S_was_mesh_artefact" in s:
                line += f" artefact={s['low_electron_S_was_mesh_artefact']}"
        print(line)
    print("across:", json.dumps(glob))
    print("wrote", out)
    if tmp:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    main()
