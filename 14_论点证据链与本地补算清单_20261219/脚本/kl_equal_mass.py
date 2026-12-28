#!/usr/bin/env python
"""L5: equal-mass control for the site linewidth ratio of analyze_kl_site.py.

Added 2026-12-28 (user), AFTER a coarse-mesh preview of the two Bi compounds had been seen. It does not
change the verdict rules fixed on 2026-12-21; it is reported next to the verdict.

Why: the rule compares the linewidth on the B site with that on the A site and takes the masses as equal.
That holds for Sn2Sb2Te5 (118.7 / 121.8) and Pb2Bi2Te5 (207.2 / 209.0) but not for Sn2Bi2Te5
(118.7 / 209.0) and Pb2Sb2Te5 (207.2 / 121.8): the lighter cation sits in higher-frequency modes, whose
linewidths are larger for that reason alone.

What: the same fc2, fc3, NAC and q mesh, with the masses of all A and B cations set to one value: M_A, M_B
or their mean. The ratio also depends on that common value (B has the stiff B-Te1 bond, so a light B moves
into high-frequency, short-lived modes), so the control is read as a RANGE: a statement holds only if all
three choices agree on it.
The natural-mass run on the same mesh must reproduce the ratio of analyze_kl_site.py.
Only the mass changes, so the bond constants K2 and K3 (and the bond condition of H1) are the same.

  python kl_equal_mass.py --mat Sn2Bi2Te5 --s5 <step5_fc> --s6 <step6_kappa> --out <dir with *_kl_site.json>

RTA linewidths, three-phonon only (as in analyze_kl_site.py). Run where phono3py is (3.24 or 4.x).
"""
import argparse
import glob
import json
import os
import sys
import tempfile
from datetime import datetime
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_kl_site as kl  # noqa: E402

MATCH = 0.03        # natural-mass ratio here vs analyze_kl_site.py (different mesh, RTA/LBTE file)


def compact(path, key, p2s):
    import h5py
    with h5py.File(path, "r") as f:
        d = f[key] if key in f else f["force_constants"]
        return d[:] if d.shape[0] == len(p2s) else np.stack([d[int(i)] for i in p2s])


def run(a, masses, fcs):
    """linewidths and site weights for one set of masses."""
    import h5py
    import phono3py
    from phonopy import Phonopy
    ph3 = phono3py.load(a.disp_yaml, produce_fc=False, is_nac=bool(a.born), born_filename=a.born, log_level=0)
    prim = ph3.primitive
    labs = kl.site_labels(list(prim.symbols), prim.scaled_positions[:, 2])
    if fcs is None:
        fcs = compact(a.fc2, "fc2", prim.p2s_map), compact(a.fc3, "fc3", prim.p2s_map)
    m = np.array(prim.masses, dtype=float)
    mA, mB = m[labs.index("A")], m[labs.index("B")]
    if masses != "natural":
        m[[i for i, s in enumerate(labs) if s in "AB"]] = dict(mean=(mA + mB) / 2, all_A=mA, all_B=mB)[masses]
        ph3.masses = m
    ph3.fc2, ph3.fc3 = fcs
    ph3.mesh_numbers = a.mesh
    ph3.init_phph_interaction(symmetrize_fc3q=False)
    here = os.getcwd()
    with tempfile.TemporaryDirectory() as t:
        os.chdir(t)
        try:
            ph3.run_thermal_conductivity(temperatures=[a.temperature], is_isotope=False, write_kappa=True)
            with h5py.File(glob.glob("kappa-m*.hdf5")[0], "r") as f:
                q, w, freq = f["qpoint"][:], f["weight"][:].astype(float), f["frequency"][:]
                gam, cv = f["gamma"][0], f["heat_capacity"][0]
                mesh = [int(x) for x in np.array(f["mesh"][:]).ravel()]
        finally:
            os.chdir(here)
    ph = Phonopy(ph3.unitcell, supercell_matrix=ph3.supercell_matrix, primitive_matrix=ph3.primitive_matrix)
    ph.masses = m
    ph.force_constants = fcs[0]
    if a.born:
        ph.nac_params = ph3.nac_params
    ph.run_qpoints(q, with_eigenvectors=True)
    fr, vec = np.array(ph.qpoints.frequencies), np.array(ph.qpoints.eigenvectors)
    far = np.linalg.norm(q, axis=1) > 1e-8
    dmax = float(np.abs(fr - freq)[far].max())
    if dmax > kl.FREQ_TOL:
        sys.exit("[ERROR] %s: frequencies differ by %.3g THz between the two codes" % (masses, dmax))
    W = (w[:, None] * cv) * (freq > kl.FMIN)
    out = {}
    for s in kl.SITES:
        ws = (np.abs(vec) ** 2).reshape(len(q), len(labs), 3, -1).sum(axis=2)[:, [i for i, x in enumerate(labs) if x == s]].sum(axis=1)
        for i in range(len(q)):
            ws[i] = kl.group_mean(ws[i], kl.degenerate_groups(freq[i]))
        x = W * ws
        out[s] = dict(linewidth_mean_Cv_THz=float((x * gam).sum() / x.sum()),
                      freq_centroid_THz=float((w[:, None] * ws * freq).sum() / (w[:, None] * ws).sum()))
    r = out["B"]["linewidth_mean_Cv_THz"] / out["A"]["linewidth_mean_Cv_THz"]
    print("[..] %-8s M_A %.2f M_B %.2f  linewidth A %.4f B %.4f THz  B/A %.3f"
          % (masses, m[labs.index("A")], m[labs.index("B")], out["A"]["linewidth_mean_Cv_THz"],
             out["B"]["linewidth_mean_Cv_THz"], r), flush=True)
    return dict(mass_A=float(m[labs.index("A")]), mass_B=float(m[labs.index("B")]), sites=out,
                linewidth_B_over_A=r, freq_check_max_dev_THz=dmax), mesh, len(q), fcs


def band(lo, hi):
    code = ["B" if r >= kl.SITE_RATIO else "A" if r <= kl.EQUAL_HI else "same" for r in (lo, hi)]
    if code[0] == code[1]:
        return code[0], {"B": "三种取法都 ≥ %.2f：等质量时 B 位散射更强" % kl.SITE_RATIO,
                         "A": "三种取法都 ≤ %.2f：等质量时 A 位不弱于 B 位" % kl.EQUAL_HI,
                         "same": "三种取法都在 %.2f–%.2f：等质量时两个位点相当" % (kl.EQUAL_HI, kl.SITE_RATIO)}[code[0]]
    if lo > kl.EQUAL_HI:
        return "B_not_weaker", "三种取法都 > %.2f，但是否达到 %.2f 取决于质量取法：只能说等质量时 B 位不弱于 A 位" % (kl.EQUAL_HI, kl.SITE_RATIO)
    if hi < kl.SITE_RATIO:
        return "B_not_clearly_stronger", "三种取法都 < %.2f：等质量时 B 位没有明显更强" % kl.SITE_RATIO
    return "undecided", "不同取法结论相反：等质量对照定不下来"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mat", required=True)
    for x in ("s5", "s6", "disp-yaml", "fc2", "fc3", "kappa", "born"):
        ap.add_argument("--" + x)
    ap.add_argument("--no-nac", action="store_true")
    ap.add_argument("--mesh", type=int, nargs=3, default=[10, 10, 2])
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    site = out / ("%s_kl_site.json" % a.mat)
    if not site.is_file():
        sys.exit("[ERROR] run analyze_kl_site.py first: %s not found" % site)
    main_res = json.loads(site.read_text(encoding="utf-8"))
    kl.discover(a)
    if a.no_nac:
        a.born = None
    for k in ("fc2", "fc3"):                # same force constants as the verdict
        if kl.sha16(getattr(a, k)) != main_res["files"][k]["sha256_16"]:
            sys.exit("[ERROR] %s is not the file used in %s" % (k, site.name))
    if bool(a.born) != main_res["nac_used"]:
        sys.exit("[ERROR] NAC setting differs from %s" % site.name)
    for k in ("disp_yaml", "fc2", "fc3", "born"):
        if getattr(a, k):
            setattr(a, k, str(Path(getattr(a, k)).resolve()))
    res, fcs = {}, None
    for v in ("natural", "mean", "all_A", "all_B"):
        res[v], mesh, nq, fcs = run(a, v, fcs)
    ref = main_res["ratios"]["linewidth_B_over_A"]
    nat, eq = res["natural"]["linewidth_B_over_A"], res["mean"]["linewidth_B_over_A"]
    ends = sorted(res[v]["linewidth_B_over_A"] for v in ("mean", "all_A", "all_B"))
    ok = abs(nat - ref) <= MATCH
    d = dict(material=a.mat, temperature_K=a.temperature, mesh=mesh, n_irreducible_q=nq, solver="RTA",
             natural_ratio_here=nat, natural_ratio_analyze_kl_site=ref, natural_ratio_match=ok,
             equal_mass_ratio_mean_mass=eq, equal_mass_ratio_range=[ends[0], ends[-1]], equal_mass_reading=band(ends[0], ends[-1])[0], verdict_code_unchanged=main_res["verdict_code"],
             runs=res, generated=datetime.now().isoformat(timespec="seconds"),
             note="control added 2026-12-28 after a coarse-mesh preview; does not enter the verdict")
    (out / ("%s_kl_equal_mass.json" % a.mat)).write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
    L = ["# %s：等质量对照（L5）\n" % a.mat,
         "由 `kl_equal_mass.py` 生成（%s），数字不要手改。2026-12-28 看到粗网格初步结果后加的对照，**不参与判读**。\n" % d["generated"],
         "同一套 fc2、fc3 和 NAC，只改 A、B 阳离子的质量；%.0f K，q 网格 %s，RTA。\n" % (a.temperature, mesh),
         "| 质量设定 | M_A | M_B | ⟨Γ⟩_A (THz) | ⟨Γ⟩_B (THz) | B/A |", "|---|---|---|---|---|---|"]
    for v, name in (("natural", "真实质量"), ("mean", "都取平均值"), ("all_A", "都取 A 的质量"), ("all_B", "都取 B 的质量")):
        r = res[v]
        L.append("| %s | %.2f | %.2f | %.4f | %.4f | %.3f |" % (name, r["mass_A"], r["mass_B"], r["sites"]["A"]["linewidth_mean_Cv_THz"],
                                                               r["sites"]["B"]["linewidth_mean_Cv_THz"], r["linewidth_B_over_A"]))
    L += ["", "- 自检：真实质量的 B/A 在这里是 %.3f，`analyze_kl_site.py` 是 %.3f，%s。"
          % (nat, ref, "一致（差 ≤ %.2f）" % MATCH if ok else "**相差超过 %.2f，对照不能用，换更密的 --mesh 重跑**" % MATCH),
          "- 等质量 B/A = **%.3f–%.3f**。%s。" % (ends[0], ends[-1], band(ends[0], ends[-1])[1]),
          "- 正式判读仍是 `%s`（事先定的规则，不因本对照改变）。" % main_res["verdict_code"]]
    (out / ("%s_kl_equal_mass.md" % a.mat)).write_text("\n".join(L) + "\n", encoding="utf-8")
    print("%s natural %.3f (analyze_kl_site %.3f), equal mass %.3f [%.3f, %.3f]"
          % ("[OK]" if ok else "[WARN] mesh too coarse:", nat, ref, eq, ends[0], ends[-1]))


if __name__ == "__main__":
    main()
