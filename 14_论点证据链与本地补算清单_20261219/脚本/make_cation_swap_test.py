#!/usr/bin/env python3
"""
Inputs for task L4-3 part 1 (本地补算任务单): what does it cost to exchange one A and one B cation, and does the
exchange become free when the lone-pair cation on the B site is replaced by one without a lone pair?

3x3x1 supercells (81 atoms) and settings of L4-1 (make_defect_site_test.py).  Two runs per compound, neutral, host start:

  swap_host   the A atom goes to the B site of L4-1 and the B atom to the nearest A site (4.55-4.68 A away; the three
              equivalent ones differ by the 3-fold axis)            S_host = E(swap_host) - E(bulk)
  swap_X      the same exchange with X = In3+ (for Sb) or La3+ (for Bi) in place of that B atom; X_B is the L4-1 run
              with X on the B site                                  S_X    = E(swap_X) - E(X_B)

Both energies compare cells of the same composition, so no chemical potential enters, and the acceptor A_B is
compensated by the donor on the A site, so there are no free carriers either (the single antisites of L4-1 have them).
The new cells have the POSCAR species order, and hence the POTCAR, of bulk and X_B.

    python 14_论点证据链与本地补算清单_20261219/脚本/make_cation_swap_test.py .

Writes 14_…/输入_L4-3阳离子互换/<m>/<run>/{POSCAR, INCAR_relax, INCAR_sp, KPOINTS} and manifest.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_defect_site_test as l41

OUT = l41.ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-3阳离子互换"
CONTROL = {"Sn2Sb2Te5": "In", "Sn2Bi2Te5": "La", "Pb2Sb2Te5": "In", "Pb2Bi2Te5": "La"}


def nearest(S, sp, frac, i, elem):
    d = frac - frac[i]
    d -= np.round(d)
    r = np.linalg.norm(d @ S, axis=1)
    c = sorted((round(float(r[j]), 4), j) for j, e in enumerate(sp) if e == elem)
    assert c[2][0] - c[0][0] < 0.01 and c[3][0] - c[0][0] > 1.0, c[:4]       # three equivalent neighbours
    return c[0][1], c[0][0]


def main():
    manifest = {"supercell": l41.NSUP, "potcar": l41.POTCAR, "compounds": {}}
    for m in l41.MATS:
        A, B = l41.elements(m)
        S, sp0, frac, img = l41.supercell(*l41.read_poscar(l41.SRC / m / "lambda_1.00/POSCAR"))
        iB = l41.site_index(sp0, frac, img, B)
        iA, dist = nearest(S, sp0, frac, iB, A)
        X = CONTROL[m]
        cm = {"A": A, "B": B, "X": X, "pair_distance_A": dist, "runs": {}}
        for name, elem, ref in (("swap_host", B, "bulk"), (f"swap_{X}", X, f"{X}_B")):
            sp = list(sp0)
            sp[iB], sp[iA] = A, elem
            d = OUT / m / name
            d.mkdir(parents=True, exist_ok=True)
            order, idx = l41.write_poscar(d / "POSCAR", f"{m} 3x3x1 L4-3 {name}", S, sp, frac, [B, "Te", A])
            (d / "INCAR_relax").write_text(l41.INCAR_RELAX.format(m=m, run=name).replace("L4-1", "L4-3"))
            (d / "INCAR_sp").write_text(l41.INCAR_SP.format(m=m, run=name).replace("L4-1", "L4-3") + "LSCALAPACK = .FALSE.\n")
            (d / "KPOINTS").write_text(l41.KPOINTS)
            cm["runs"][name] = {"reference": ref, "on_A_site": elem, "A_on_B_index": idx.index(iB), "on_A_index": idx.index(iA),
                                "species_order": order, "potcar": [l41.POTCAR[e] for e in order],
                                "counts": [sp.count(e) for e in order]}
        manifest["compounds"][m] = cm
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=1))
    print(f"wrote {OUT}: {sum(len(c['runs']) for c in manifest['compounds'].values())} runs")


if __name__ == "__main__":
    main()
