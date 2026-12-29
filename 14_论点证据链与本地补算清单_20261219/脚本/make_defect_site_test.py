#!/usr/bin/env python3
"""
Inputs for task L4-1 (本地补算任务单 第九节): does the A cation also off-centre on the B site, and is
A on the B site cheaper than an isovalent cation without a lone pair would be?

For each compound this builds a 3x3x1 supercell (81 atoms) of
13_孤对冻结畸变与轨道COHP_20261219/01_冻结畸变结构/<m>/lambda_1.00/POSCAR and the neutral runs below
(fixed cell, PBE-D3, no SOC). The defect site is the B atom, or the A atom, of the lower half (z < 0.5)
of the unit-cell image (0, 0). For both sites +c points outward: on the B site toward the terminal
Te1 (the side the host B is displaced to), on the A site toward Te2.

  bulk                 host supercell
  A_B   host / cen     A on the B site; started at the host B position (0.14-0.16 A off the Te6 centroid
                       toward Te1) / at the Te6 centroid with a 0.05 A in-plane offset
  B_A   host / out / in
                       B on the A site; started at the host A position (nearly centred) / 0.15 A toward
                       Te2 / 0.15 A toward Te3
  Cd_B  host / cen     Cd2+ (closed shell, no lone pair; same charge as A) on the B site, starts as A_B
  Cd_A  host           Cd on the A site
  In_B  host / cen     In3+ (no lone pair; same charge as B) on the B site
  In_A  host           In on the A site
  optional, size-matched controls: Sr2+ (for Pb, r = 1.18 vs 1.19 A) when A = Pb, La3+ (for Bi, r = 1.03 A)
  when B = Bi, with the same starts as Cd / In.
  L4-1b (2026-12-29), size-matched control when A = Sn: Ca2+, not Sr2+.  The rock-salt tellurides give half
  lattice constants of about 3.16 A (SnTe), 3.17 A (CaTe), 3.23 A (PbTe) and 3.33 A (SrTe).  Only the host start: in all
  earlier pairs the two starts agree within 1 meV.  Second batch (L4-1b): bulk, B_A, X_A, X_B (host start; X = La for
  Sn2Bi2Te5, In for Pb2Sb2Te5).  INCAR_sp of all these runs carries LSCALAPACK = .FALSE. (needed on jzzn).
  L4-3 part 2 (2026-12-29): Y3+ (no lone pair, ionic like La, between In and La in size) on both sites of Sn2Sb2Te5
  and Pb2Bi2Te5, host start; a second control for the "extra cost" of Sb / Bi.

Energies combine so that chemical potentials and the carriers cancel (each pair has the same charge
state and the same number of holes or electrons); see analyze_defect_site_test.py.

    python 14_论点证据链与本地补算清单_20261219/脚本/make_defect_site_test.py .

Writes 14_…/输入_L4-1缺陷位点/<m>/<run>/{POSCAR, INCAR_relax, INCAR_sp, KPOINTS} and manifest.json.
POTCAR is not written: concatenate potpaw_PBE_64 files in the order of POSCAR line 6.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
SRC = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/01_冻结畸变结构"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-1缺陷位点"

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
REQUIRED = ["Sn2Sb2Te5", "Pb2Bi2Te5"]
NSUP = (3, 3, 1)
CEN_OFFSET = 0.05        # A, in-plane offset of the "cen" starts (lets the relaxation leave the 3-fold axis)
C_SHIFT = 0.15           # A, along c, for the B_A "out" / "in" starts
POTCAR = {"Sn": "Sn", "Sb": "Sb", "Pb": "Pb", "Bi": "Bi", "Te": "Te", "In": "In", "Cd": "Cd",
          "Sr": "Sr_sv", "La": "La", "Ca": "Ca_sv", "Y": "Y_sv"}

INCAR_RELAX = """SYSTEM = {m} L4-1 {run} relax (PBE-D3, no SOC, 3x3x1)
ISTART   = 0
ICHARG   = 2
PREC     = Accurate
ENCUT    = 370
GGA      = PE
EDIFF    = 1E-6
EDIFFG   = -0.01
NELM     = 200
ISMEAR   = 0
SIGMA    = 0.05
ISPIN    = 1
ISYM     = 0
IBRION   = 2
ISIF     = 2
NSW      = 300
POTIM    = 0.3
IVDW     = 12
LREAL    = Auto
LASPH    = .TRUE.
LWAVE    = .FALSE.
LCHARG   = .FALSE.
"""

INCAR_SP = """SYSTEM = {m} L4-1 {run} single point on the relaxed CONTCAR (PBE-D3, ELF)
ISTART   = 0
ICHARG   = 2
PREC     = Accurate
ENCUT    = 370
GGA      = PE
EDIFF    = 1E-6
NELM     = 200
ISMEAR   = 0
SIGMA    = 0.05
ISPIN    = 1
ISYM     = 0
IBRION   = -1
NSW      = 0
IVDW     = 12
LREAL    = .FALSE.
LASPH    = .TRUE.
LWAVE    = .FALSE.
LCHARG   = .FALSE.
LELF     = .TRUE.
NPAR     = 1
"""

KPOINTS = "Gamma-centred 4x4x2 for the 3x3x1 supercell (= 12x12x2 of the unit cell, as 02_能量与ELF)\n0\nGamma\n  4  4  2\n0.0  0.0  0.0\n"


def read_poscar(p):
    L = p.read_text().splitlines()
    s = float(L[1].split()[0])
    lat = np.array([[float(x) for x in L[2 + i].split()[:3]] for i in range(3)]) * s
    sp, cnt = L[5].split(), [int(x) for x in L[6].split()]
    n = sum(cnt)
    fr = np.array([[float(x) for x in L[8 + i].split()[:3]] for i in range(n)])
    species = [e for e, c in zip(sp, cnt) for _ in range(c)]
    return lat, species, fr


def elements(m):
    return m[:2], m[3:5]          # "Sn2Sb2Te5" -> A = Sn, B = Sb


def supercell(lat, species, fr):
    n1, n2, n3 = NSUP
    S = lat * np.array(NSUP)[:, None]
    sp, frac, img = [], [], []
    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                for e, f in zip(species, fr):
                    sp.append(e)
                    frac.append(((f + [i, j, k]) / NSUP) % 1.0)
                    img.append((i, j, k))
    return S, sp, np.array(frac), img


def te6(S, sp, frac, idx):
    """Cartesian position of atom idx and the six nearest Te (minimum image, unwrapped next to it)."""
    d = frac - frac[idx]
    d -= np.round(d)
    cart = d @ S
    te = [j for j, e in enumerate(sp) if e == "Te"]
    r = np.linalg.norm(cart[te], axis=1)
    near = [te[j] for j in np.argsort(r)[:6]]
    return frac[idx] @ S, cart[near] + frac[idx] @ S, near


def site_index(sp, frac, img, elem):
    """The atom of element elem in image (0, 0, 0) with fractional z < 0.5."""
    c = [i for i, e in enumerate(sp) if e == elem and img[i] == (0, 0, 0) and frac[i, 2] < 0.5]
    assert len(c) == 1, (elem, c)
    return c[0]


def write_poscar(path, title, S, sp, frac, host_order):
    """Species in the host order (B, Te, A), then the foreign element, so POTCARs are built the same way."""
    order = [e for e in host_order if e in sp] + sorted({e for e in sp if e not in host_order})
    idx = [i for e in order for i, x in enumerate(sp) if x == e]
    frac = np.where(frac > 1.0 - 1e-10, 0.0, frac)
    lines = [title, "   1.0"] + ["  " + "  ".join(f"{x:20.14f}" for x in v) for v in S]
    lines += ["  " + "  ".join(order), "  " + "  ".join(str(sp.count(e)) for e in order), "Direct"]
    lines += ["  " + "  ".join(f"{x:18.14f}" for x in frac[i]) for i in idx]
    path.write_text("\n".join(lines) + "\n")
    return order, idx          # idx[k] = old index of the k-th atom written


def runs_for(m):
    A, B = elements(m)
    r = [("bulk", None, None, None, "host", True)]
    r += [(f"A_B@{s}", "A_B", A, "B", s, True) for s in ("host", "cen")]
    r += [(f"B_A@{s}", "B_A", B, "A", s, True) for s in ("host", "out", "in")]
    r += [(f"Cd_B@{s}", "Cd_B", "Cd", "B", s, True) for s in ("host", "cen")]
    r += [("Cd_A@host", "Cd_A", "Cd", "A", "host", True)]
    r += [(f"In_B@{s}", "In_B", "In", "B", s, True) for s in ("host", "cen")]
    r += [("In_A@host", "In_A", "In", "A", "host", True)]
    if A == "Pb":
        r += [(f"Sr_B@{s}", "Sr_B", "Sr", "B", s, False) for s in ("host", "cen")]
        r += [("Sr_A@host", "Sr_A", "Sr", "A", "host", False)]
    if A == "Sn":
        r += [(f"Ca_{s}@host", f"Ca_{s}", "Ca", s, "host", False) for s in "BA"]
    if B == "Bi":
        r += [(f"La_B@{s}", "La_B", "La", "B", s, False) for s in ("host", "cen")]
        r += [("La_A@host", "La_A", "La", "A", "host", False)]
    if m in REQUIRED:
        r += [(f"Y_{s}@host", f"Y_{s}", "Y", s, "host", False) for s in "BA"]
    return r


def main():
    manifest = {"supercell": NSUP, "required_compounds": REQUIRED, "potcar": POTCAR,
                "sign": "delta_c > 0: outward (+c for these lower-half sites); B site: toward Te1, A site: toward Te2",
                "compounds": {}}
    for m in MATS:
        A, B = elements(m)
        lat, species, fr = read_poscar(SRC / m / "lambda_1.00/POSCAR")
        S, sp0, frac0, img = supercell(lat, species, fr)
        iB, iA = site_index(sp0, frac0, img, B), site_index(sp0, frac0, img, A)
        cm = {"A": A, "B": B, "runs": {}}
        for name, label, elem, site, start, required in runs_for(m):
            sp, frac = list(sp0), frac0.copy()
            if label:
                i = iB if site == "B" else iA
                r0, te, _ = te6(S, sp0, frac0, i)
                cen = te.mean(axis=0)
                if start == "host":
                    new = r0
                elif start == "cen":
                    new = cen + CEN_OFFSET * S[0] / np.linalg.norm(S[0])
                else:
                    new = r0 + (C_SHIFT if start == "out" else -C_SHIFT) * np.array([0.0, 0.0, 1.0])
                sp[i] = elem
                frac[i] = (new @ np.linalg.inv(S)) % 1.0
            else:
                i = None
            d = OUT / m / name
            d.mkdir(parents=True, exist_ok=True)
            order, idx = write_poscar(d / "POSCAR", f"{m} 3x3x1 L4-1 {name}", S, sp, frac, [B, "Te", A])
            (d / "INCAR_relax").write_text(INCAR_RELAX.format(m=m, run=name))
            (d / "INCAR_sp").write_text(INCAR_SP.format(m=m, run=name) + ("LSCALAPACK = .FALSE.\n" if elem in ("Ca", "Y") or m not in REQUIRED else ""))
            (d / "KPOINTS").write_text(KPOINTS)
            new_index = idx.index(i) if i is not None else None
            hostB, hostA = idx.index(iB), idx.index(iA)
            cm["runs"][name] = {
                "label": label or "bulk", "element": elem, "site": site, "start": start, "required": required,
                "defect_index": new_index, "host_B_index": hostB, "host_A_index": hostA,
                "species_order": order, "potcar": [POTCAR[e] for e in order],
                "counts": [sp.count(e) for e in order]}
        manifest["compounds"][m] = cm
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=1))
    n_req = sum(1 for m in REQUIRED for r in manifest["compounds"][m]["runs"].values() if r["required"])
    n_all = sum(len(c["runs"]) for c in manifest["compounds"].values())
    print(f"wrote {OUT}: {n_all} runs in total, {n_req} required (Sn2Sb2Te5, Pb2Bi2Te5)")


if __name__ == "__main__":
    main()
