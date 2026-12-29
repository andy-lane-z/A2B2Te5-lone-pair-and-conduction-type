#!/usr/bin/env python3
"""
Is the lone-pair-free control on the A site really trivalent?  (L4-1, L4-1b, L4-3; 2026-12-30)

ddE_3plus compares B_A with X_A and assumes that both put one electron into the conduction band.  This reads the
eigenvalues of the single points and reports, for every cell with an odd number of electrons, where the half-filled band
lies relative to the band edges of the bulk supercell:
    in the conduction band   the ion on the A site is a donor (3+), the comparison is valid;
    at / below the VBM       the ion keeps its s2 pair (In 1+): it adds a hole instead of an electron, the carriers do
                             not cancel and the ion is not free of a lone pair, so ddE_3plus is not usable.
Energies are relative to the average potential of each cell; one substituted atom in 81 shifts it by much less than the
0.3-0.6 eV that separate the two cases.  No new DFT.

    python 14_论点证据链与本地补算清单_20261219/脚本/check_control_valence.py .
Writes 14_…/结果/23_对照离子价态.csv.
"""
import csv
import gzip
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
RUNS = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/14_缺陷位点因果检验"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/结果/23_对照离子价态.csv"
BLOCK = re.compile(r"k-point\s+\d+ :[^\n]*\n\s*band No\.[^\n]*\n((?:\s*\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s*\n)+)")


def read(d):
    t = gzip.open(d / "sp/OUTCAR.gz", "rt", errors="replace").read()
    nelect = float(re.search(r"NELECT\s*=\s*(\S+)", t)[1])
    ef = float(re.findall(r"E-fermi :\s*(\S+)", t)[-1])
    bands = [[float(l.split()[1]) for l in b.strip().splitlines()] for b in BLOCK.findall(t[t.rfind("E-fermi :"):])]
    return int(round(nelect)), ef, np.array(bands)


def main():
    rows = []
    for m in ("Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"):
        n, _, e = read(RUNS / m / "bulk")
        vbm, cbm = e[:, n // 2 - 1].max(), e[:, n // 2].min()
        for run in ("B_A", "In_A", "Y_A", "La_A"):
            d = RUNS / m / f"{run}@host"
            if not (d / "sp/OUTCAR.gz").exists():
                continue
            n, ef, e = read(d)
            band = e[:, n // 2]                      # half-filled band of an odd-electron cell
            rows.append({"material": m, "run": run, "NELECT": n, "bulk_gap_PBE_eV": round(cbm - vbm, 3),
                         "E_F_minus_bulk_VBM_eV": round(ef - vbm, 3), "half_filled_band_min_eV": round(band.min() - vbm, 3),
                         "half_filled_band_max_eV": round(band.max() - vbm, 3),
                         "acts_as": "donor (3+)" if ef > (vbm + cbm) / 2 and band.max() > cbm - vbm else "keeps s2 (1+)"})
            print(rows[-1])
    with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
