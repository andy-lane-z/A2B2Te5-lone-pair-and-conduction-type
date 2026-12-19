#!/usr/bin/env python3
"""
Inputs for task L4-0 (本地补算任务单 第九节): recheck the HSE06+SOC gaps.

All four HSE+SOC runs in 12_能带绘图_20261021/源数据/<m>/ set ISYM = 0 but list only the 38 irreducible
points of the 12x12x2 mesh (weights 1-12, sum 288). With symmetry off VASP does not unfold that list, so
the density and the exchange operator would be sums over the irreducible wedge only. In the two Bi
compounds (zero-weight path points, no HFRCUT) the occupied bands jump by 0.1-0.5 eV at path points that
coincide with mesh points of weight 3-6, by 0.02-0.07 eV at K and H (weight 2), and not at all at Γ and A
(weight 1). The Sb compounds (KPOINTS_OPT, HFRCUT = -1) meet the mesh on their path only at Γ.

  L4-0b_Sn2Sb2Te5_ISYM3      SCF only, ISYM = 3 and the automatic Γ 12x12x2 mesh; otherwise the original
                             INCAR_band (HFRCUT = -1 is already there). Gap at Γ vs 0.1352 eV tests ISYM.
  L4-0c_<Bi compound>        SCF with ISYM = 3, automatic mesh, HFRCUT = -1, and the original path as
                             KPOINTS_OPT (as the Sb runs were done)
  L4-0d_<Sb compound>        the same for the two Sb compounds; only if L4-0b changes the gap by > 0.02 eV

Each case has a PBE+SOC pre-step (INCAR_pre, same KPOINTS) that writes the WAVECAR the HSE step starts
from (INCAR_hse, ISTART = 1).

    python 14_论点证据链与本地补算清单_20261219/脚本/make_hse_recheck.py .

Writes 14_…/输入_L4-0_HSE复核/<case>/{INCAR_pre, INCAR_hse, KPOINTS, KPOINTS_OPT (c, d), POSCAR}.
POTCAR: the same files as the original HSE run of that compound (check TITEL in its OUTCAR).
"""
import re
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
SRC = ROOT / "12_能带绘图_20261021/源数据"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-0_HSE复核"

KPOINTS = "Gamma-centred 12x12x2 (same mesh as the original 38 irreducible points)\n0\nGamma\n  12  12   2\n0.0  0.0  0.0\n"
HF_TAGS = ("LHFCALC", "HFSCREEN", "AEXX", "PRECFOCK", "HFRCUT", "TIME", "KPOINTS_OPT_NKBATCH")


def tags(text):
    out = []
    for line in text.splitlines():
        m = re.match(r"\s*([A-Z_]+)\s*=\s*(.*?)\s*$", line)
        out.append((m.group(1), m.group(2)) if m else (None, line))
    return out


def render(items):
    return "\n".join(f"{k:<8} = {v}" if k else v for k, v in items) + "\n"


def setv(items, key, val):
    for i, (k, _) in enumerate(items):
        if k == key:
            items[i] = (key, val)
            return items
    items.append((key, val))
    return items


def drop(items, keys):
    return [(k, v) for k, v in items if k not in keys]


def hse_incar(m, case, path):
    it = tags((SRC / m / "INCAR_band").read_text())
    it = setv(it, "SYSTEM", f"{m} HSE06+SOC {case} (L4-0; ISYM = 3, automatic mesh)")
    it = setv(it, "ISYM", "3")
    it = setv(it, "ISTART", "1")
    it = setv(it, "HFRCUT", "-1")
    it = setv(it, "LWAVE", ".FALSE.")
    if path:
        it = setv(it, "KPOINTS_OPT_NKBATCH", "24")
        it = setv(it, "LSCALAPACK", ".FALSE.")
    else:
        it = drop(it, ("KPOINTS_OPT_NKBATCH",))
    return render(it)


def pre_incar(m, case):
    it = drop(tags((SRC / m / "INCAR_band").read_text()), HF_TAGS + ("LORBIT",))
    it = setv(it, "SYSTEM", f"{m} PBE+SOC pre-step for {case} (writes WAVECAR)")
    it = setv(it, "ISYM", "3")
    it = setv(it, "ISTART", "0")
    it = setv(it, "ALGO", "Normal")
    it = setv(it, "LWAVE", ".TRUE.")
    return render(it)


def path_points(m):
    """The original path: KPOINTS_OPT (Sb) or the zero-weight block of KPOINTS (Bi)."""
    if (SRC / m / "KPOINTS_OPT").exists():
        L = (SRC / m / "KPOINTS_OPT").read_text().splitlines()
        pts = [l for l in L[3:] if len(l.split()) >= 3]
    else:
        L = (SRC / m / "KPOINTS").read_text().splitlines()
        pts = [l for l in L[3:] if len(l.split()) >= 4 and float(l.split()[3]) == 0.0]
    body = ["  ".join(l.split()[:3]) + "  1" for l in pts]
    return f"Original HSE band path of {m} ({len(body)} points)\n{len(body)}\nReciprocal\n" + "\n".join(body) + "\n"


def main():
    cases = [("L4-0b_Sn2Sb2Te5_ISYM3", "Sn2Sb2Te5", False)]
    cases += [(f"L4-0c_{m}", m, True) for m in ("Sn2Bi2Te5", "Pb2Bi2Te5")]
    cases += [(f"L4-0d_{m}", m, True) for m in ("Sn2Sb2Te5", "Pb2Sb2Te5")]
    for case, m, path in cases:
        d = OUT / case
        d.mkdir(parents=True, exist_ok=True)
        (d / "INCAR_pre").write_text(pre_incar(m, case))
        (d / "INCAR_hse").write_text(hse_incar(m, case, path))
        (d / "KPOINTS").write_text(KPOINTS)
        (d / "POSCAR").write_text((SRC / m / "POSCAR").read_text())
        if path:
            (d / "KPOINTS_OPT").write_text(path_points(m))
        print(case, "KPOINTS_OPT points:", path_points(m).splitlines()[1] if path else "-")


if __name__ == "__main__":
    main()
