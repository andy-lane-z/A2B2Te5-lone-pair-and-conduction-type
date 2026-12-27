#!/usr/bin/env python3
"""PBE+SOC bands along the high-symmetry path, from the dense mesh that AMSET and BoltzTraP2 use. No DFT is run.

Input per compound: A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step3_uniform/{EIGENVAL, POSCAR}
(28x28x7 for Sb, 28x28x6 for Bi). The irreducible points are Fourier-interpolated with BoltzTraP2 (the fit passes
through every mesh point) onto the path of 12_能带绘图_20261021 (same labels, 4 times denser; k-distances recomputed
from the dense-mesh POSCAR, because Pb2Bi2Te5 was run there with a slightly different cell).

Energies are relative to the valence-band maximum of the whole zone, not of the path: the extremum of the dense mesh,
refined on the interpolated bands within one mesh step (AMSET also takes its edges from interpolated bands). No
scissor is applied; the JSON gives the one that brings the gap to AMSET's bandgap setting. Check against amset.log:
the same fit evaluated on AMSET's own interpolation mesh (83x83x19 or 87x87x19, odd, so it misses kz = 1/2) must
give the logged scissor within 1 meV.
Checks written to the JSON: a fit with twice the star functions on the same path; and the fit against DFT at k-points
off the mesh, the 250-point PBE+SOC run around the band edges in step8.2_mass (ICHARG = 11, same charge density).

Usage:  python 14_…/脚本/pbe_soc_path_bands.py .          (needs numpy, ase, spglib, BoltzTraP2; about 20 s)
Writes  14_…/结果/17_PBE_SOC路径能带.{csv,json}            read by 10_脚本/fig_bands_holes.py
"""
import csv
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
DENSE = ROOT / "A2B2Te5_SOC_dense/materials"
BANDS = ROOT / "12_能带绘图_20261021/源数据"
AMSET = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核"
OUT = next(ROOT.glob("14_*")) / "结果"
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
HA, NB = 27.211386, 10                      # bands kept on each side of the gap (5 Kramers pairs)
DENSER = 4


def eigenval(path):
    L = path.read_text().splitlines()
    ne, nk, nb = (int(x) for x in L[5].split()[:3])
    k, e, i = np.zeros((nk, 3)), np.zeros((nk, nb)), 7
    for n in range(nk):
        k[n] = [float(x) for x in L[i].split()[:3]]
        e[n] = [float(x.split()[1]) for x in L[i + 1:i + 1 + nb]]
        i += nb + 2
    return k, e[:, ne - NB:ne + NB]         # SOC: one electron per band


def path_points(m):
    d = BANDS / m
    opt = (d / "KPOINTS_OPT").exists()
    rows = [x.split() for x in (d / ("KPOINTS_OPT" if opt else "KPOINTS")).read_text().splitlines()[3:]]
    q = np.array([[float(y) for y in r[:3]] for r in rows if len(r) >= 4 and (opt or float(r[3]) == 0)])
    old = np.load(d / "投影_解析.npz")["kdist"]
    assert len(q) == len(old)
    labels = [x.split() for x in (d / "band_klabels.txt").read_text(encoding="utf-8").splitlines()
              if x.strip() and not x.startswith("#")]
    return q, old, [(n, float(x)) for n, x in labels]


def one(m):
    d = DENSE / m / "ke-dft-cpu/result/step3_uniform"
    k, e = eigenval(d / "EIGENVAL")
    at = read(d / "POSCAR", format="vasp")
    lat = at.cell[:].T / Bohr
    cell = (at.cell[:], at.get_scaled_positions(), at.numbers)
    mesh = np.array([round(1 / min(x for x in np.unique(np.abs(k[:, j]).round(6)) if x > 0)) for j in range(3)])
    idx = {tuple(np.round(x * mesh).astype(int) % mesh): n for n, x in enumerate(k)}

    def fit(kk, ee, nstar):
        class Data:
            pass
        x = Data()
        x.atoms, x.kpoints, x.ebands, x.mommat, x.get_lattvec = at, kk, ee.T / HA, None, lambda: lat
        eq = sphere.get_equivalences(at, None, nstar)
        return eq, fite.fitde3D(x, eq)

    def at_k(f, q):                         # in chunks: the phase matrix is large
        return np.hstack([fite.getBands(x, f[0], lat, f[1])[0] for x in np.array_split(q, max(1, len(q) // 60))]) * HA

    mp, grid = spglib.get_ir_reciprocal_mesh(mesh, cell, is_shift=[0, 0, 0])
    ki = grid[np.unique(mp)] / mesh
    ei = e[[idx[tuple(np.round(x * mesh).astype(int) % mesh)] for x in ki]]
    f1, f2 = fit(ki, ei, 6 * len(ki)), fit(ki, ei, 12 * len(ki))
    assert np.abs(at_k(f1, ki) - ei.T).max() < 1e-6

    q, old, labels = path_points(m)
    recip = 2 * np.pi * np.linalg.inv(at.cell[:]).T
    jump = np.concatenate([[False], np.diff(old) == 0])
    step = np.where(jump[1:], 0, np.linalg.norm(np.diff(q, axis=0) @ recip, axis=1))
    kd = np.concatenate([[0], np.cumsum(step)])
    lab = [(n, float(kd[np.argmin(np.abs(old - x))])) for n, x in labels]
    qd, kk, sg, s0 = [q[0]], [kd[0]], [0], np.cumsum(jump)
    for i in range(1, len(q)):              # subdivide every step, not the jumps between segments
        for t in ([1.0] if jump[i] else np.arange(1, DENSER + 1) / DENSER):
            qd.append((1 - t) * q[i - 1] + t * q[i])
            kk.append((1 - t) * kd[i - 1] + t * kd[i])
            sg.append(s0[i])
    q, kd, seg = np.array(qd), np.array(kk), np.array(sg)
    P, P2 = at_k(f1, q), at_k(f2, q)

    # band edges in the full zone: the mesh extremum, refined on the fit within one mesh step
    box = np.stack(np.meshgrid(*[np.linspace(-1, 1, n) for n in (13, 13, 9)], indexing="ij"), -1).reshape(-1, 3) / mesh
    kv, kc = ki[ei[:, NB - 1].argmax()], ki[ei[:, NB].argmin()]
    ev, ec = at_k(f1, kv + box)[NB - 1], at_k(f1, kc + box)[NB]
    v0, c0 = float(ev.max()), float(ec.min())
    vm, cm = float(ei[:, NB - 1].max()), float(ei[:, NB].min())

    km, em = eigenval(DENSE / m / "ke-dft-cpu/result/step8.2_mass/EIGENVAL")
    off = np.abs(km * mesh - np.round(km * mesh)).max(axis=1) > 1e-4
    miss = 1e3 * (at_k(f1, km[off]) - em[off].T)[[NB - 1, NB]]

    run = AMSET / m / "dense_if1"
    gap = float(re.search(r"^bandgap:\s*(\S+)", (run / "settings.yaml").read_text(), re.M).group(1))
    txt = (run / "amset.log").read_text(errors="replace")
    log = float(re.search(r"applying scissor of (\S+) eV", txt).group(1))
    sc = gap - (c0 - v0)
    am = np.array([int(x) for x in re.search(r"k-point mesh: (\d+)x(\d+)x(\d+)", txt[txt.index("INTERPOLATION"):]).groups()])

    def near(x):                            # points of AMSET's mesh within one dense-mesh step of x
        lo, hi = np.ceil((x - 1 / mesh) * am).astype(int), np.floor((x + 1 / mesh) * am).astype(int)
        return np.stack(np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij"), -1).reshape(-1, 3) / am
    sc_mesh = gap - float(at_k(f1, near(kc))[NB].min() - at_k(f1, near(kv))[NB - 1].max())
    assert abs(sc_mesh - log) < 1e-3, (m, sc_mesh, log)
    pair = max(np.abs(P[b] - P[b + 1]).max() for b in range(0, 2 * NB, 2))
    assert pair < 1e-3, (m, pair)
    keep = range(0, 2 * NB, 2)
    rows = [[m, int(seg[i]), f"{kd[i]:.6f}"] + [f"{x:.6f}" for x in q[i]] + [f"{P[b, i] - v0:.5f}" for b in keep]
            for i in range(len(q))]
    r3 = lambda x: [round(float(y), 3) for y in x]
    pv, pc = P[NB - 1], P[NB]
    info = dict(
        mesh=mesh.tolist(), n_irreducible=len(ki), a_c_A=[round(float(x), 4) for x in at.cell.lengths()[[0, 2]]],
        gap_PBE_SOC_eV=round(c0 - v0, 4), gap_PBE_SOC_mesh_points_eV=round(cm - vm, 4), gap_set_in_AMSET_eV=gap, scissor_eV=round(sc, 4), AMSET_mesh=am.tolist(), scissor_on_AMSET_mesh_eV=round(sc_mesh, 4), scissor_in_amset_log_eV=log,
        VBM_k=r3((kv + box)[ev.argmax()]), CBM_k=r3((kc + box)[ec.argmin()]),
        best_mesh_point=dict(VB_k=[round(float(x), 4) for x in kv], VB_above_VBM_meV=round(1e3 * (vm - v0), 1),
                             CB_k=[round(float(x), 4) for x in kc], CB_above_CBM_meV=round(1e3 * (cm - c0), 1)),
        path_VB_max=dict(k=r3(q[pv.argmax()]), above_VBM_meV=round(1e3 * (pv.max() - v0), 1)),
        path_CB_min=dict(k=r3(q[pc.argmin()]), above_CBM_meV=round(1e3 * (pc.min() - c0), 1)),
        Gamma=dict(VB_above_VBM_meV=round(1e3 * (pv[0] - v0), 1), CB_above_CBM_meV=round(1e3 * (pc[0] - c0), 1)),
        labels=[[n, round(x, 6)] for n, x in lab],
        check=dict(twice_the_stars_max_diff_on_path_meV=dict(VB=round(1e3 * float(np.abs(pv - P2[NB - 1]).max()), 1),
                                                             CB=round(1e3 * float(np.abs(pc - P2[NB]).max()), 1)),
                   fit_minus_DFT_off_mesh_near_edges_meV=dict(
                       n=int(off.sum()), VB_rms=round(float(np.sqrt((miss[0] ** 2).mean())), 1),
                       VB_max=round(float(np.abs(miss[0]).max()), 1),
                       CB_rms=round(float(np.sqrt((miss[1] ** 2).mean())), 1),
                       CB_max=round(float(np.abs(miss[1]).max()), 1))))
    return rows, info


def main():
    with ProcessPoolExecutor(2) as ex:
        res = dict(zip(MATS, ex.map(one, MATS)))
    names = [f"v{(NB - b) // 2}" for b in range(0, NB, 2)] + [f"c{(b - NB) // 2 + 1}" for b in range(NB, 2 * NB, 2)]
    with open(OUT / "17_PBE_SOC路径能带.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["material", "segment", "k_path_1_per_A", "k1", "k2", "k3"] + names)
        for rows, _ in res.values():
            w.writerows(rows)
    info = {m: x[1] for m, x in res.items()}
    (OUT / "17_PBE_SOC路径能带.json").write_text(json.dumps(info, ensure_ascii=False, indent=1), encoding="utf-8")
    for m, x in info.items():
        print(m, json.dumps({a: b for a, b in x.items() if a != "labels"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
