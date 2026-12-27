#!/usr/bin/env python3
"""Archived HSE+SOC bands (ISYM = 0 with a hand-written irreducible k-list) against the corrected SCFs
(ISYM = 2, automatic 12x12x2 mesh: L4-0b Sn2Sb2Te5, L4-0c Sn2Bi2Te5). No DFT is run.

For every irreducible k-point of the 12x12x2 mesh that lies on the band path (symmetry equivalents included):
  corrected     HSE+SOC, ISYM = 2 SCF eigenvalues              13_…/15_HSE带隙复核/L4-0{b,c}_*/OUTCAR.gz
  archived      the path shown in 图_能带与空穴优势 a until 2026-12-27, linear interpolation between path
                points; for Sn2Bi2Te5 the path points on the SCF mesh are skipped, as in that figure
  arch_grid     Sn2Bi2Te5 only: those skipped points themselves
  pbe           PBE+SOC dense mesh, the bands AMSET and BoltzTraP2 use (BoltzTraP2 interpolation)
Energies are relative to the conduction band at Gamma of the same calculation.
Then the constant-tau transport at +-1e20 and +-1e19 cm^-3, 300 K, with the archived and the corrected gap as
scissor: does the gap change matter for the AMSET numbers?

L4-0c stopped in the KPOINTS_OPT step (NCORE = 8), after the SCF had reached EDIFF; its SCF eigenvalues are used.

Usage:  python 14_…/脚本/check_hse_isym.py .          (needs numpy, ase, spglib, BoltzTraP2; about 40 s)
Writes  14_…/结果/16_HSE带形复核.{csv,json}
"""
import csv
import gzip
import itertools
import json
import re
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import spglib
from ase.io import read
from ase.units import Bohr
from BoltzTraP2 import fite, sphere

warnings.filterwarnings("ignore")
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
HSE = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/15_HSE带隙复核"
BANDS = ROOT / "12_能带绘图_20261021/源数据"
OUT = next(ROOT.glob("14_*")) / "结果"
CASES = {"Sn2Sb2Te5": "L4-0b_Sn2Sb2Te5_ISYM2", "Sn2Bi2Te5": "L4-0c_Sn2Bi2Te5"}
HA, KT, NV = 27.211386, 0.025852, 6
DOPINGS = (1e20, -1e20, 1e19, -1e19)


def outcar_bands(path):
    """Last eigenvalue block; also requires that the SCF reached EDIFF."""
    L = gzip.open(path, "rt", errors="replace").read().splitlines()
    assert any("aborting loop because EDIFF is reached" in x for x in L), path
    ne = int(float(next(x for x in L if "NELECT" in x).split("=")[1].split()[0]))
    start = [n for n, x in enumerate(L) if "E-fermi" in x][-1]
    ks, cur = [], None
    for x in L[start:]:
        m = re.match(r"\s*k-point\s+\d+\s*:\s+(\S+)\s+(\S+)\s+(\S+)", x)
        if m:
            cur = ([float(q) for q in m.groups()], [])
            ks.append(cur)
            continue
        f = x.split()
        if cur and len(f) == 3 and f[0].isdigit():
            cur[1].append(float(f[1]))
        elif cur and cur[1] and x.startswith(" ---"):
            break
    k, e = np.array([q[0] for q in ks]), np.array([q[1] for q in ks])
    return k, e, ne


def outcar(path):
    k, e, ne = outcar_bands(path)
    return k, e[:, ne - 1], e[:, ne], ne


def archived_path(m, ne, grid):
    d = BANDS / m
    opt = (d / "KPOINTS_OPT").exists()
    rows = [x.split() for x in (d / ("KPOINTS_OPT" if opt else "KPOINTS")).read_text().splitlines()[3:]]
    q = np.array([[float(y) for y in r[:3]] for r in rows if len(r) >= 4 and (opt or float(r[3]) == 0)])
    e = np.load(d / "投影_解析.npz")["E"]
    assert len(q) == len(e)
    skip = np.zeros(len(q), bool)
    if not opt:                                     # Sn2Bi2Te5: as in the old panel a
        for i, x in enumerate(q):
            skip[i] = (np.any(np.all(np.isclose(grid, x, atol=1e-4), axis=1))
                       and not np.allclose(x, 0) and not np.allclose(x, [0, 0, 0.5]))
    return q, e[:, ne - 1], e[:, ne], skip


def on_path(star, q, use):
    """(j0, j1, t) of the path interval containing one of the equivalent k-points."""
    idx = np.where(use)[0]
    for x in star:
        for a, b in zip(idx[:-1], idx[1:]):
            ab = q[b] - q[a]
            n = ab @ ab
            if n < 1e-12 or n > 0.05:
                continue
            between = q[a:b + 1] - q[a]              # do not bridge a corner of the path
            if np.abs(np.cross(between, ab)).max() > 1e-6:
                continue
            t = (x - q[a]) @ ab / n
            if -1e-6 <= t <= 1 + 1e-6 and np.allclose(q[a] + t * ab, x, atol=2e-4):
                return a, b, t
    return None


def pbe_fit(m, atoms):
    L = (ROOT / "A2B2Te5_SOC_dense/materials" / m / "ke-dft-cpu/result/step3_uniform/EIGENVAL").read_text().splitlines()
    ne, nk, nb = (int(x) for x in L[5].split()[:3])
    k, e, i = np.zeros((nk, 3)), np.zeros((nk, nb)), 7
    for n in range(nk):
        k[n] = [float(x) for x in L[i].split()[:3]]
        e[n] = [float(x.split()[1]) for x in L[i + 1:i + 1 + nb]]
        i += nb + 2
    e = e[:, ne - NV:ne + NV]
    cell = (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers)
    mesh = np.array([round(1 / min(x for x in np.unique(np.abs(k[:, j]).round(6)) if x > 0)) for j in range(3)])
    mp, grid = spglib.get_ir_reciprocal_mesh(mesh, cell, is_shift=[0, 0, 0])
    ki = grid[np.unique(mp)] / mesh
    idx = {tuple(np.round(x * mesh).astype(int) % mesh): n for n, x in enumerate(k)}
    ei = e[[idx[tuple(np.round(x * mesh).astype(int) % mesh)] for x in ki]]
    lat = atoms.cell[:].T / Bohr

    class Data:
        pass
    d = Data()
    d.atoms, d.kpoints, d.ebands, d.mommat, d.get_lattvec = atoms, ki, ei.T / HA, None, lambda: lat
    eq = sphere.get_equivalences(atoms, None, len(k))
    return eq, lat, fite.fitde3D(d, eq)


def transport(eq, lat, c, vol, gap):
    eb, vv, _ = fite.getBTPbands(eq, c, lat, curvature=False, nworkers=1)
    eb = eb * HA
    vbm = eb[:NV].max()
    eb[NV:] += gap - (eb[NV:].min() - vbm)
    out = {}
    for dop in DOPINGS:
        a, b = vbm - 1, vbm + gap + 1
        for _ in range(80):
            mu = (a + b) / 2
            f = 1 / (np.exp(np.clip((eb - mu) / KT, -500, 500)) + 1)
            a, b = (mu, b) if (NV - f.sum() / eb.shape[1]) / vol > dop else (a, mu)
        w = f * (1 - f) / KT / eb.shape[1]
        l0 = np.diag(np.einsum("bijk,bk->ij", vv, w))
        l1 = np.diag(np.einsum("bijk,bk->ij", vv, w * (eb - mu)))
        s = -l1 / l0 / 300 * 1e6
        out[f"{dop:+.0e}"] = dict(sigma=float(l0.mean()), S_eff=float(np.sqrt((l0 * s ** 2).sum() / l0.sum())),
                                  PF=float((l0 * s ** 2).mean()))
    return out


def one(m):
    rows, case = [], CASES[m]
    k, v, c, ne = outcar(HSE / case / "OUTCAR.gz")
    g = int(np.argmin(np.abs(k).sum(1)))
    q, pv, pc, skip = archived_path(m, ne, k)
    pg = int(np.argmin(np.abs(q).sum(1)))
    atoms = read(BANDS / m / "POSCAR", format="vasp")
    eq, lat, co = pbe_fit(m, atoms)
    xb = fite.getBands(k, eq, lat, co)[0] * HA
    rot = spglib.get_symmetry((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), symprec=1e-3)["rotations"]
    ops = [s * np.linalg.inv(r).T for r in rot for s in (1, -1)]
    for i, x in enumerate(k):
        star = np.unique(np.round([o @ x + np.array(G) for o in ops
                                   for G in itertools.product((-1, 0, 1), repeat=3)], 6), axis=0)
        hit = on_path(star, q, ~skip)
        same = [j for j in np.where(skip)[0] if np.any(np.all(np.isclose(star, q[j], atol=1e-4), axis=1))]
        if hit is None and not same:
            continue
        r = {"material": m, "k": " ".join(f"{y:.4f}" for y in x),
             "corrected_VB": v[i] - c[g], "corrected_CB": c[i] - c[g],
             "archived_VB": None, "archived_CB": None, "arch_grid_VB": None, "arch_grid_CB": None,
             "pbe_VB": xb[NV - 1, i] - xb[NV, g], "pbe_CB": xb[NV, i] - xb[NV, g]}
        if hit:
            a, b, t = hit
            r["archived_VB"] = (1 - t) * pv[a] + t * pv[b] - pc[pg]
            r["archived_CB"] = (1 - t) * pc[a] + t * pc[b] - pc[pg]
        if same:
            r["arch_grid_VB"], r["arch_grid_CB"] = pv[same[0]] - pc[pg], pc[same[0]] - pc[pg]
        rows.append({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in r.items()})
    R = rows

    def dev(col, ref="corrected_VB", centre=False):
        d = np.array([r[col] - r[ref] for r in R if r[col] is not None])
        d = d - d.mean() if centre else d
        return dict(n=len(d), rms=round(float(np.sqrt((d ** 2).mean())), 3), min=round(float(d.min()), 3),
                    max=round(float(d.max()), 3))
    old = json.loads((BANDS / m / "band_summary.json").read_text(encoding="utf-8"))["gap_eV"]
    new = float(c.min() - v.max())
    vol = abs(np.linalg.det(atoms.cell[:])) * 1e-24
    A, B = transport(eq, lat, co, vol, old), transport(eq, lat, co, vol, new)
    order = np.argsort(-v)[:4]
    summ = dict(
        case=case, gap_corrected_12x12x2_eV=round(new, 4), gap_archived_eV=old, delta_eV=round(new - old, 4),
        VBM_k=[round(float(y), 4) for y in k[np.argmax(v)]], CBM_k=[round(float(y), 4) for y in k[np.argmin(c)]],
        highest_VB_points=[dict(k=[round(float(y), 4) for y in k[j]], below_VBM_eV=round(float(v.max() - v[j]), 4))
                           for j in order],
        VB_archived_minus_corrected=dev("archived_VB"), VB_arch_grid_minus_corrected=(
            dev("arch_grid_VB") if any(r["arch_grid_VB"] is not None for r in R) else None),
        VB_shape_archived_minus_corrected=dev("archived_VB", centre=True),
        VB_shape_pbe_minus_corrected=dev("pbe_VB", centre=True),
        gap_effect_constant_tau={d: {x: round(B[d][x] / A[d][x] - 1, 4) for x in A[d]} for d in A},
        PFp_over_PFn_1e20={"archived_gap": round(A["+1e+20"]["PF"] / A["-1e+20"]["PF"], 3),
                           "corrected_gap": round(B["+1e+20"]["PF"] / B["-1e+20"]["PF"], 3)})
    return rows, summ


def main():
    with ProcessPoolExecutor(len(CASES)) as ex:
        res = dict(zip(CASES, ex.map(one, CASES)))
    rows, summ = [r for x in res.values() for r in x[0]], {m: x[1] for m, x in res.items()}
    for m, x in summ.items():
        print(m, json.dumps(x, ensure_ascii=False))
    with open(OUT / "16_HSE带形复核.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (OUT / "16_HSE带形复核.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
