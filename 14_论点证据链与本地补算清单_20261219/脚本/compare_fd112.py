#!/usr/bin/env python3
"""Does a 4x4x2 S5 fit reproduce the exact 1x1x2 finite-displacement phonons at Gamma and A? (L5, 2026-12-27)

Gamma (0,0,0) and A (0,0,1/2) are commensurate with both the 1x1x2 and the 4x4x2 supercell, so at these two
q points both give the exact harmonic frequencies; a good 4x4x2 fit must agree with the 1x1x2 numbers.
Both sides are compared WITHOUT NAC (the 1x1x2 qpoints.yaml was made from FORCE_SETS without BORN).

Run where the S5 output is (the 3090, phonopy 2.x + h5py), e.g.

  python compare_fd112.py --poscar <9-atom unit cell used by S4/S5> --dim 4 4 2 \
      --fc2 step5_fc/phono3py/cut3_*/fc2.hdf5 \
      --ref 13_.../Pb2Bi2Te5/S5_虚频诊断/fd_112/qpoints.yaml --out compare_fd112.json

Pass rule (task sheet, 2026-12-24), for each fc2 file:
  - Gamma, 3 acoustic modes: |f| <= 0.05 THz;
  - Gamma, 24 optical modes: |f_fit - f_ref| / f_ref <= 5 %;
  - A, lowest 6 modes:       |f_fit - f_ref| / f_ref <= 10 %.
Modes are compared after sorting by frequency (degenerate pairs need no matching). The fc2 is used as fitted
("raw"); the phonopy-symmetrized variant is printed for information only and does not enter the verdict.
"""
import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import yaml
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp

QPTS = {"G": (0.0, 0.0, 0.0), "A": (0.0, 0.0, 0.5)}
TOL_AC = 0.05       # THz, Gamma acoustic
TOL_G = 0.05        # relative, Gamma optical
TOL_A = 0.10        # relative, lowest 6 at A
N_A = 6


def read_fc2(path):
    """phonopy writes the dataset as force_constants; AutoZT's S5 export calls it fc2."""
    with h5py.File(path, "r") as f:
        for key in ("force_constants", "fc2"):
            if key in f:
                return np.array(f[key])
    sys.exit("[ERROR] %s has neither force_constants nor fc2" % path)


def read_ref(path):
    """phonopy qpoints.yaml -> {"G": sorted freqs, "A": sorted freqs}."""
    d = yaml.safe_load(open(path, encoding="utf-8"))
    out = {}
    for ph in d["phonon"]:
        q = tuple(round(float(x), 6) for x in ph["q-position"])
        for k, qq in QPTS.items():
            if np.allclose(q, qq, atol=1e-6):
                out[k] = np.sort([float(b["frequency"]) for b in ph["band"]])
    missing = [k for k in QPTS if k not in out]
    if missing:
        sys.exit("[ERROR] %s has no q point for %s" % (path, missing))
    return out


def freqs(unitcell, dim, fc, symmetrize):
    ph = Phonopy(unitcell, supercell_matrix=np.diag(dim), primitive_matrix=None)
    ns, nu = len(ph.supercell), len(ph.unitcell)
    if fc.shape[:2] not in ((ns, ns), (nu, ns)):
        sys.exit("[ERROR] fc2 shape %s does not fit dim %s (%d atoms in the supercell, %d in the cell)"
                 % (fc.shape, dim, ns, nu))
    ph.force_constants = fc
    if symmetrize:
        ph.symmetrize_force_constants()
    ph.run_qpoints([QPTS["G"], QPTS["A"]])
    fr = ph.get_qpoints_dict()["frequencies"]
    return {"G": np.sort(fr[0]), "A": np.sort(fr[1])}


def compare(fit, ref):
    g_fit, g_ref, a_fit, a_ref = fit["G"], ref["G"], fit["A"], ref["A"]
    ac = np.abs(g_fit[:3])
    rel_g = np.abs(g_fit[3:] - g_ref[3:]) / np.abs(g_ref[3:])
    rel_a = np.abs(a_fit[:N_A] - a_ref[:N_A]) / np.abs(a_ref[:N_A])
    ok = bool(ac.max() <= TOL_AC and rel_g.max() <= TOL_G and rel_a.max() <= TOL_A)
    return {
        "pass": ok,
        "gamma_acoustic_max_abs_THz": float(ac.max()),
        "gamma_optical_max_rel": float(rel_g.max()),
        "gamma_optical_worst_mode": int(3 + rel_g.argmax() + 1),
        "A_lowest6_max_rel": float(rel_a.max()),
        "A_lowest6_worst_mode": int(rel_a.argmax() + 1),
        "gamma_fit_THz": [round(float(x), 4) for x in g_fit],
        "A_fit_THz": [round(float(x), 4) for x in a_fit],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--poscar", required=True)
    ap.add_argument("--dim", type=int, nargs=3, required=True)
    ap.add_argument("--fc2", nargs="+", required=True)
    ap.add_argument("--ref", required=True, help="1x1x2 qpoints.yaml (Gamma and A, no NAC)")
    ap.add_argument("--out", default="compare_fd112.json")
    a = ap.parse_args()

    cell = read_vasp(a.poscar)
    ref = read_ref(a.ref)
    if len(ref["G"]) != 3 * len(cell.numbers):
        sys.exit("[ERROR] reference has %d modes, POSCAR has %d atoms" % (len(ref["G"]), len(cell.numbers)))
    res = {"ref": a.ref, "dim": a.dim, "nac": False,
           "rule": {"gamma_acoustic_abs_THz": TOL_AC, "gamma_optical_rel": TOL_G, "A_lowest6_rel": TOL_A},
           "ref_gamma_THz": [round(float(x), 4) for x in ref["G"]],
           "ref_A_THz": [round(float(x), 4) for x in ref["A"]],
           "fits": {}}
    print("1x1x2 reference: Gamma optical %.3f..%.3f THz, A lowest %s THz"
          % (ref["G"][3], ref["G"][-1], " ".join("%.3f" % x for x in ref["A"][:N_A])))
    for p in a.fc2:
        fc = read_fc2(p)
        raw = compare(freqs(cell, a.dim, fc, False), ref)
        sym = compare(freqs(cell, a.dim, fc, True), ref)
        res["fits"][p] = {"raw": raw, "symmetrized_info_only": sym}
        print("%-60s %s | G acoustic max %.3f THz | G optical max %.1f %% (mode %d) | A low-6 max %.1f %% (mode %d)"
              "   [symmetrized: %.1f %% / %.1f %%]"
              % (p, "PASS" if raw["pass"] else "FAIL", raw["gamma_acoustic_max_abs_THz"],
                 100 * raw["gamma_optical_max_rel"], raw["gamma_optical_worst_mode"],
                 100 * raw["A_lowest6_max_rel"], raw["A_lowest6_worst_mode"],
                 100 * sym["gamma_optical_max_rel"], 100 * sym["A_lowest6_max_rel"]))
        print("    A fit lowest 6: %s THz" % " ".join("%.3f" % x for x in raw["A_fit_THz"][:N_A]))
    Path(a.out).write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print("written", a.out)


if __name__ == "__main__":
    main()
