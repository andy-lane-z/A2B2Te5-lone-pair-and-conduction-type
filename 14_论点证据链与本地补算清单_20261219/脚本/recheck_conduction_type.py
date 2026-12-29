#!/usr/bin/env python3
"""Conduction type at the 18 chemical-potential vertices, solved again with exclusive site occupation, and what the
site preference of the lone-pair cations does to it.  No new DFT: uses the stored formation energies.

1. The superseded result (17 of 18 p-type, now in 归档_勿用/) caps the concentration of every charge state at the site density separately,
   so one site can be counted in two charge states (Bi_Te in Pb2Bi2Te5, vertex 0: "half ionized" although the two
   states differ by 0.46 eV).  Here a site is either empty or in one charge state, as in the current solver of AutoZT
   (skill/defect-dft-cpu/formation_energy.py, solve_ef), which gives the same types and Fermi levels.
2. L4-1: moving the native B cation (Sb, Bi) to the A site costs 0.41 eV (Sn2Sb2Te5, vs In) / 0.22 eV (Pb2Bi2Te5,
   vs La) more than a trivalent cation of similar size without a lone pair.  B on the A site is the donor B_A; the
   cases "B_A -x" take this extra cost away (2026-12-30: 0.41 eV came from the invalid In control; kept as a sensitivity test).  "A_B +0.18": Pb vs Sr in Pb2Bi2Te5 (vs Cd it is ~0).

Limits: neutral-cell energy differences applied to all charge states; In / La differ from Sb / Bi in covalency as
well as in the lone pair; formation energies are negative at most vertices, so the model is only qualitative.
"""
import csv
import json
import zipfile
from pathlib import Path

import numpy as np

# L4-1 / L4-1b / L4-3: extra cost of B on A against a valid trivalent control (Y for Sn2Sb2Te5, La for the Bi compounds), eV.
# In is not valid: on the A site it keeps its s2 pair (check_control_valence.py).  Pb2Sb2Te5 has no valid control: 0.
OWN = {"Sn2Sb2Te5": 0.0219, "Sn2Bi2Te5": 0.1508, "Pb2Sb2Te5": 0.0, "Pb2Bi2Te5": 0.2160}
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/结果"
ARCHIVE = ROOT / "归档_勿用/20261229_缺陷统计重复计数/数据包"      # packages with the superseded statistics
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
KT = 8.617333262e-5 * 300.0
NCV = 2 * (2 * np.pi * 9.1093837015e-31 * 1.380649e-23 * 300 / 6.62607015e-34 ** 2) ** 1.5 * 1e-6   # m* = 1


def fd_half(eta):
    x = np.linspace(0, 50, 2001)
    return 2 / np.sqrt(np.pi) * np.trapezoid(np.sqrt(x) / (1 + np.exp(np.clip(x - eta, -700, 700))), x)


def load(m):
    z = zipfile.ZipFile(ARCHIVE / (m + ".zip"))
    return json.loads(z.read("计算结果/formation_energy_results.json"))


def sites(name, k, te3=9):
    """Sites per 81-atom cell (18 A, 18 B, Te 18/18/9); k = which of the inequivalent Te sites."""
    return te3 if name.endswith("_Te") and k == 2 else 18


def solve(d, mu, shift, exclusive=True, mstar=0.2, te3=9, dgap=0.0):
    A, B = ("Sn" if "Sn" in mu else "Pb"), ("Sb" if "Sb" in mu else "Bi")
    mu0, V, seen, D = d["vertex_summary"][0]["mu"], d["volume_AA3"] * 1e-24, {}, []
    for v in d["defects"].values():
        k = seen.get(v["name"], 0)
        seen[v["name"]] = k + 1
        dE = -sum(n * (mu[e] - mu0[e]) for e, n in v["dn"].items()) + shift.get(
            {f"{B}_{A}": "B_A", f"{A}_{B}": "A_B"}.get(v["name"]), 0.0)
        q = np.array([int(x) for x in v["Ef0"]])
        D.append((v["name"], sites(v["name"], k, te3) / V, q, np.array(list(v["Ef0"].values())) + dE))

    ncv, gap = NCV * mstar ** 1.5, d["E_gap"] + dgap

    def charge(ef, detail=False):
        tot, out = 0.0, []
        for name, dens, q, e in D:
            w = -(e + q * ef) / KT
            if exclusive:
                top = max(w.max(), 0.0)
                p = np.exp(w - top)
                c = dens * p / (np.exp(-top) + p.sum())
            else:
                c = dens * np.exp(np.minimum(w, 0.0))
            tot += (c * q).sum()
            out.append((float((e + q * ef).min()), name))
        n, p = ncv * fd_half((ef - gap) / KT), ncv * fd_half(-ef / KT)
        return (n, p, min(out)) if detail else p - n + tot

    lo, hi = -0.5, gap + 0.5
    if charge(lo) * charge(hi) > 0:
        ef = lo if abs(charge(lo)) < abs(charge(hi)) else hi
    else:
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if charge(mid) > 0 else (lo, mid)
        ef = (lo + hi) / 2
    return (ef,) + charge(ef, True)


def main():
    data, rows = {m: load(m) for m in MATS}, []
    runs = [("stored statistics (each charge state capped)", {}, dict(exclusive=False)), ("exclusive sites", {}, {}),
            ("exclusive, m* 0.1", {}, dict(mstar=0.1)), ("exclusive, m* 0.4", {}, dict(mstar=0.4)),
            ("exclusive, 18 Te3 sites", {}, dict(te3=18)),
            *[("exclusive, gap %+.2f eV" % g, {}, dict(dgap=g)) for g in (-0.05, -0.03, 0.03, 0.05)], ("exclusive, B_A -0.22", {"B_A": -0.22}, {}),
            ("exclusive, B_A -0.41", {"B_A": -0.41}, {}), ("exclusive, A_B +0.18", {"A_B": 0.18}, {}),
            ("exclusive, B_A - own extra cost", None, {})]          # None: each compound with its own value
    for tag, sh, kw in runs:
        n_p, line = 0, []
        for m, d in data.items():
            t = ""
            for v in d["vertex_summary"]:
                ef, n, p, low = solve(d, v["mu"], {"B_A": -OWN[m]} if sh is None else sh, **kw)
                t += "p" if p > n else "n"
                rows.append([tag, m, v["vertex"], round(ef, 3), t[-1], low[1], round(low[0], 3), "%.2e" % n, "%.2e" % p,
                             v["E_F_eq"], v["carrier_type"][0]])
            n_p += t.count("p")
            line.append("%s %s" % (m, t))
        print("%-46s p-type %2d/18 | %s" % (tag, n_p, "  ".join(line)))
    old = [r for r in rows if r[0] == runs[0][0]]
    print("check against the archive: types %d/18, Fermi level within 0.01 eV %d/18"
          % (sum(r[4] == r[10] for r in old), sum(abs(r[3] - r[9]) < 0.01 for r in old)))
    new = [r for r in rows if r[0] == "exclusive sites"]
    cls = {}
    for r in new:
        a, b = r[1][:2], r[1][3:5]
        k = {a + "_" + b: "A_B", b + "_" + a: "B_A", b + "_Te": "B_Te"}.get(r[5], r[5])
        cls[k] = cls.get(k, 0) + 1
    print("lowest defect, exclusive sites:", cls, "| negative formation energy at %d/18" % sum(r[6] < 0 for r in new))
    with open(OUT / "20_导电类型_位点互斥重算.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow("case,material,vertex,E_F_eV,type,lowest_defect,lowest_Ef_eV,n_cm3,p_cm3,stored_E_F_eV,stored_type".split(","))
        w.writerows(rows)


if __name__ == "__main__":
    main()
