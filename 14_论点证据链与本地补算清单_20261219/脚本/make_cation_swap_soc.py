#!/usr/bin/env python3
"""
Inputs for the SOC check of task L4-3 (本地补算任务单): eight single points with spin-orbit coupling on structures that are
already relaxed (scalar-relativistic PBE-D3), Sn2Bi2Te5 and Pb2Bi2Te5 only:

    bulk, swap_host      S_host = E(swap_host) - E(bulk)
    La_B, swap_La        S_La   = E(swap_La) - E(La_B)

POSCAR is a byte copy of the sp/POSCAR of the scalar-relativistic run (La_B: the lower of its starts).  Same cut-off,
k mesh, smearing, D3 and PAW potentials as there; ELF is dropped (not available with vasp_ncl).  The spins start at zero.

    python 14_论点证据链与本地补算清单_20261219/脚本/make_cation_swap_soc.py .
Writes 14_…/输入_L4-3_SOC单点/<m>/<run>/{POSCAR, INCAR, KPOINTS} and manifest.json.
"""
import gzip
import json
import re
import shutil
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-3_SOC单点"
KPOINTS = "Gamma-centred 4x4x2 for the 3x3x1 supercell (as L4-1 and L4-3)\n0\nGamma\n  4  4  2\n0.0  0.0  0.0\n"
INCAR = """SYSTEM = {m} L4-3 {run} single point with SOC (vasp_ncl)
ISTART   = 0
ICHARG   = 2
PREC     = Accurate
ENCUT    = 370
GGA      = PE
EDIFF    = 1E-6
NELM     = 200
ISMEAR   = 0
SIGMA    = 0.05
LSORBIT  = .TRUE.
SAXIS    = 0 0 1
MAGMOM   = {nmag}*0
NBANDS   = 528
ISYM     = -1
IBRION   = -1
NSW      = 0
IVDW     = 12
LREAL    = .FALSE.
LASPH    = .TRUE.
LWAVE    = .FALSE.
LCHARG   = .FALSE.
KPAR     = 2
NCORE    = 8
LSCALAPACK = .FALSE.
"""


def energy(d):
    t = gzip.open(d / "sp/OUTCAR.gz", "rt", errors="replace").read()
    return (float(re.findall(r"energy\(sigma->0\) =\s+(\S+)", t)[-1]), float(re.search(r"NELECT\s*=\s*(\S+)", t)[1]),
            [x.split()[1] for x in re.findall(r"TITEL\s*=(.*)", t)])


def main():
    man = {"compounds": {}}
    for m in ("Sn2Bi2Te5", "Pb2Bi2Te5"):
        man["compounds"][m] = {}
        site, swap = L13 / "14_缺陷位点因果检验" / m, L13 / "18_阳离子互换" / m
        la = min((d for d in site.glob("La_B@*") if (d / "sp/OUTCAR.gz").exists()), key=lambda d: energy(d)[0])
        for run, src in (("bulk", site / "bulk"), ("swap_host", swap / "swap_host"), ("La_B", la), ("swap_La", swap / "swap_La")):
            e, nelect, pot = energy(src)
            d = OUT / m / run
            d.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src / "sp/POSCAR", d / "POSCAR")
            L = (d / "POSCAR").read_text().splitlines()
            nat = sum(int(x) for x in L[6].split())
            assert nat == 81 and L[5].split() == pot, (m, run, nat, L[5], pot)
            (d / "INCAR").write_text(INCAR.format(m=m, run=run, nmag=3 * nat))
            (d / "KPOINTS").write_text(KPOINTS)
            man["compounds"][m][run] = {"source": str(src.relative_to(ROOT)), "potcar": pot, "NELECT": nelect,
                                        "E_without_SOC_eV": e}
    (OUT / "manifest.json").write_text(json.dumps(man, ensure_ascii=False, indent=1))
    print("wrote", OUT, sum(len(c) for c in man["compounds"].values()), "runs")


if __name__ == "__main__":
    main()
