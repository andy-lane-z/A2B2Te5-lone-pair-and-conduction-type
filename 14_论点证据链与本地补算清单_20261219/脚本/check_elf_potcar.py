#!/usr/bin/env python3
"""
Does the B-site ELF asymmetry depend on the B element, or on the POTCAR?

The 02_能量与ELF runs mix POTCARs: Sb (5s5p, no semicore) but Bi_d / Pb_d / Sn_d (semicore d in the
valence). The A-site scan 07_A位冻结扫描/<m>/dz_p000 is the same lambda = 1 structure (checked here)
computed for all four compounds with one family without semicore d (Sn, Sb, Pb, Bi), and
09_Pb2Bi2Te5_设置统一 repeats Pb2Bi2Te5 at lambda = 0 and 1 with that family.

Also read when present (task sheet L3-1 and L3-2; directories that do not exist yet are skipped):
  08_In替代ELF对照/<m>/lambda_*          B -> In, In_d POTCAR (first round)
  11_ELF统一POTCAR_lambda0/<m>/lambda_0.00   lambda = 0 with the family without semicore d
  12_In替代ELF对照_无半芯d/<m>/lambda_*      B -> In with In (no semicore d)
For the In runs the "B" row is the In atom on the B site (site column "In@B").

For every run this prints the POTCAR titles and NELECT and writes ELF(r0 - t c) - ELF(r0 + t c)
through the B and A atom at z < 0.5 (same atoms and sign as 02_能量与ELF/结果.json; for B, -c is the
long-bond Te2 side) at t = 0.6 / 0.8 / 1.0 / 1.2 / 1.5 A, plus the maximum over t = 0.45-1.70 A.

    python 14_论点证据链与本地补算清单_20261219/脚本/check_elf_potcar.py .

Writes 14_…/结果/10_ELF与POTCAR一致性.csv. Reads repository files only; no DFT.
"""
import csv
import gzip
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/结果/10_ELF与POTCAR一致性.csv"

sys.argv = [sys.argv[0], str(ROOT)]
spec = importlib.util.spec_from_file_location("ael", L13 / "02_能量与ELF/脚本/analyze_energy_elf.py")
ael = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ael)

T = np.round(np.arange(0.45, 1.7001, 0.05), 3)
REPORT_T = (0.6, 0.8, 1.0, 1.2, 1.5)
SITES = {"Sn2Sb2Te5": ("Sb", "Sn"), "Sn2Bi2Te5": ("Bi", "Sn"), "Pb2Sb2Te5": ("Sb", "Pb"), "Pb2Bi2Te5": ("Bi", "Pb")}


def potcar(d):
    titles, nelect = [], None
    with gzip.open(d / "OUTCAR.gz", "rt", errors="replace") as f:
        for line in f:
            if "TITEL" in line:
                titles.append(line.split()[3])
            elif "NELECT" in line:
                nelect = float(line.split()[2])
                break
    return " ".join(sorted(set(titles))), nelect


def asym(d, bsp, asp):
    lat, species, counts, coords = ael.read_poscar(d / "POSCAR")
    elat, _, _, arr = ael.read_elf(d / "ELFCAR.gz")
    elf = ael.ELF(elat, arr)
    sl, i = {}, 0
    for s, c in zip(species, counts):
        sl[s] = list(range(i, i + c))
        i += c
    z = np.array([0.0, 0.0, 1.0])
    out = {}
    for site, sp in (("B", bsp), ("A", asp)):
        k = [j for j in sl[sp] if coords[j, 2] < 0.5][0]
        r0 = coords[k] @ lat
        out[site] = elf(r0[None, :] - T[:, None] * z) - elf(r0[None, :] + T[:, None] * z)
    return out, (lat, coords)


def runs():
    """(material, lambda, source label, directory, species on the B site)"""
    for m in SITES:
        for lam in ("1.00", "0.00"):
            yield m, lam, "02_能量与ELF (mixed POTCAR)", L13 / f"02_能量与ELF/{m}/lambda_{lam}", SITES[m][0]
        yield m, "1.00", "07_A位冻结扫描 dz_p000 (no semicore d)", L13 / f"07_A位冻结扫描/{m}/dz_p000", SITES[m][0]
    for lam in ("1.00", "0.00"):
        yield "Pb2Bi2Te5", lam, "09_Pb2Bi2Te5_设置统一 (no semicore d)", L13 / f"09_Pb2Bi2Te5_设置统一/lambda_{lam}", "Bi"
    for m in SITES:
        yield m, "0.00", "11_ELF统一POTCAR_lambda0 (no semicore d)", L13 / f"11_ELF统一POTCAR_lambda0/{m}/lambda_0.00", SITES[m][0]
        for lam in ("1.00", "0.00"):
            yield m, lam, "08_In替代ELF对照 (In_d)", L13 / f"08_In替代ELF对照/{m}/lambda_{lam}", "In"
            yield m, lam, "12_In替代ELF对照_无半芯d (In)", L13 / f"12_In替代ELF对照_无半芯d/{m}/lambda_{lam}", "In"


def main():
    rows, ref = [], {}
    for m, lam, src, d, b in runs():
        if not (d / "ELFCAR.gz").exists():
            print(f"skip {d.relative_to(ROOT)}: no ELFCAR.gz")
            continue
        a = SITES[m][1]
        o, geom = asym(d, b, a)
        key = (m, lam)
        same = ""
        if src.startswith("02_"):
            ref[key] = geom
        elif key in ref:
            same = bool(np.allclose(geom[0], ref[key][0]) and np.allclose(geom[1], ref[key][1], atol=1e-6))
        titles, nelect = potcar(d)
        for site in ("B", "A"):
            v = o[site]
            label = "In@B" if (site == "B" and b == "In") else site
            row = {"material": m, "lambda": lam, "source": src, "POTCAR": titles, "NELECT": nelect,
                   "same_POSCAR_as_02": same, "site": label}
            for t in REPORT_T:
                row[f"dELF_t{t}"] = round(float(v[int(np.argmin(abs(T - t)))]), 4)
            row["dELF_max"] = round(float(v.max()), 4)
            row["abs_dELF_max"] = round(float(abs(v).max()), 4)
            rows.append(row)
            print(f"{m:10s} λ={lam} {label:4s} {titles:18s} {nelect:5.0f}  t=1.0: {row['dELF_t1.0']:+.4f}"
                  f"  max: {row['dELF_max']:+.4f}  [{src}]")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
