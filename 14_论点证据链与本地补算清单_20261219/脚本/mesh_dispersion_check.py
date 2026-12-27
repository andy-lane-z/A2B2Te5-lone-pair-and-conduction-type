#!/usr/bin/env python3
"""L4-2 follow-up: how much of the R0 -> dense_if1 change comes from the band interpolation alone.

No AMSET is run here. For each compound the archived dense PBE+SOC EIGENVAL is interpolated with BoltzTraP2 and
sigma/tau (constant relaxation time, so no scattering) and S are taken at 300 K:
  dense_if1   star functions = DFT k points x 1    (what AMSET dense_if1 uses)
  dense_if2   x 2                                  (convergence of the band part)
  emul_12x12x2  the dense interpolation is sampled on Gamma 12x12x2 (288 points) and refitted with 2880 star
              functions, i.e. the band input of R0_coarse
The ratio of sigma/tau (dense_if1 / emul_12x12x2) is then compared with the ratio of the AMSET conductivity
(dense_if1 / R0_coarse); what is left over is the change of the scattering.

Usage:  python 14_…/脚本/mesh_dispersion_check.py . [--mat Pb2Bi2Te5]     (needs numpy, ase, spglib, BoltzTraP2)
Writes  14_…/结果/15_网格对色散的影响.{csv,json}
"""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
DOPINGS = (1e20, -1e20, 1e19, -1e19)
HA, KT = 27.211386, 300 * 8.617333e-5
NV = 6                                          # valence bands kept on each side of the gap


def read_eigenval(path):
    lines = Path(path).read_text().splitlines()
    ne, nk, nb = (int(x) for x in lines[5].split()[:3])
    k, e, i = np.zeros((nk, 3)), np.zeros((nk, nb)), 7
    for n in range(nk):
        k[n] = [float(x) for x in lines[i].split()[:3]]
        e[n] = [float(x.split()[1]) for x in lines[i + 1:i + 1 + nb]]
        i += nb + 2
    return ne, k, e[:, ne - NV:ne + NV]         # SOC: one electron per band


def one(args):
    root, m = Path(args[0]), args[1]
    import spglib
    from ase.io import read
    from ase.units import Bohr
    from BoltzTraP2 import fite, sphere

    snap = root / "05_SOC_AMSET补算" / m / "04_AMSET输运"
    atoms = read(snap / "本次输入快照/POSCAR", format="vasp")
    gap = float(next(x.split(":")[1] for x in (snap / "settings.yaml").read_text().splitlines()
                     if x.startswith("bandgap:")))
    _, k, e = read_eigenval(root / "A2B2Te5_SOC_dense/materials" / m / "ke-dft-cpu/result/step3_uniform/EIGENVAL")
    lat = atoms.cell[:].T / Bohr
    vol = abs(np.linalg.det(atoms.cell[:])) * 1e-24
    cell = (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers)
    mesh = np.array([round(1 / min(x for x in np.unique(np.abs(k[:, j]).round(6)) if x > 0)) for j in range(3)])

    def irreducible(n):
        mp, grid = spglib.get_ir_reciprocal_mesh(n, cell, is_shift=[0, 0, 0])
        return grid[np.unique(mp)] / np.array(n)

    def fit(kp, ev, nstar):
        class Data:
            pass
        d = Data()
        d.atoms, d.kpoints, d.ebands, d.mommat, d.get_lattvec = atoms, kp, ev.T / HA, None, lambda: lat
        eq = sphere.get_equivalences(atoms, None, nstar)
        return eq, fite.fitde3D(d, eq)

    def transport(eq, c):
        eb, vv, _ = fite.getBTPbands(eq, c, lat, curvature=False, nworkers=1)
        eb = eb * HA
        vbm = eb[:NV].max()
        gap0 = eb[NV:].min() - vbm
        eb[NV:] += gap - gap0                   # the same scissor as AMSET's bandgap setting
        out = dict(mesh=(2 * np.max(np.abs(np.vstack(eq)), axis=0) + 1).tolist(), gap_eV=float(gap0))
        for dop in DOPINGS:
            a, b = vbm - 1, vbm + gap + 1
            for _ in range(80):
                mu = (a + b) / 2
                f = 1 / (np.exp(np.clip((eb - mu) / KT, -500, 500)) + 1)
                a, b = (mu, b) if (NV - f.sum() / eb.shape[1]) / vol > dop else (a, mu)
            w = f * (1 - f) / KT / eb.shape[1]
            l0 = np.einsum("bijk,bk->ij", vv, w)
            l1 = np.einsum("bijk,bk->ij", vv, w * (eb - mu))
            s = -np.diag(l1) / np.diag(l0) / 300 * 1e6
            im = np.diag(l0) * HA / (abs(dop) * vol)   # sigma/tau/(n e^2) = <1/m*> in 1/m_e
            out[f"{dop:+.0e}"] = dict(S_xx=float(s[0]), S_zz=float(s[2]), invm_xx=float(im[0]), invm_zz=float(im[2]))
        return out

    idx = {tuple(np.round(q * mesh).astype(int) % mesh): n for n, q in enumerate(k)}
    ki = irreducible(mesh)
    ei = e[[idx[tuple(np.round(q * mesh).astype(int) % mesh)] for q in ki]]
    eq, c = fit(ki, ei, len(k))
    res = dict(dense_if1=transport(eq, c), dense_if2=transport(*fit(ki, ei, 2 * len(k))))
    kc = irreducible([12, 12, 2])
    ec = fite.getBands(kc, eq, lat, c)[0] * HA
    res["emul_12x12x2"] = transport(*fit(kc, ec.T, 2880))
    return m, res


def amset(root, m, run):
    t = json.loads((root / "13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核" / m / run / "transport.json").read_text())
    dop, it, out = np.array(t["doping"]), t["temperatures"].index(300), {}
    for d in DOPINGS:
        i = int(np.argmin(abs(dop - d)))
        s, sg = np.array(t["seebeck"])[i, it], np.array(t["conductivity"])[i, it]
        out[f"{d:+.0e}"] = dict(S_xx=s[0][0], S_zz=s[2][2], sig_xx=sg[0][0], sig_zz=sg[2][2])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", nargs="?", default=".")
    ap.add_argument("--mat", nargs="*", default=MATS)
    a = ap.parse_args()
    root = Path(a.root).resolve()
    with ProcessPoolExecutor(2) as ex:
        res = dict(ex.map(one, [(str(root), m) for m in a.mat]))
    rows = []
    for m, r in res.items():
        r0, d1 = amset(root, m, "R0_coarse"), amset(root, m, "dense_if1")
        for d in r0:
            for ax in ("xx", "zz"):
                e, f1, f2 = (r[x][d] for x in ("emul_12x12x2", "dense_if1", "dense_if2"))
                band = f1[f"invm_{ax}"] / e[f"invm_{ax}"]
                sig = d1[d][f"sig_{ax}"] / r0[d][f"sig_{ax}"]
                rows.append(dict(
                    material=m, doping_cm3=d, axis=ax,
                    invm_emul_12x12x2=e[f"invm_{ax}"], invm_dense_if1=f1[f"invm_{ax}"], invm_dense_if2=f2[f"invm_{ax}"],
                    ratio_band=band, ratio_AMSET_sigma=sig, ratio_scattering=sig / band,
                    if1_to_if2_rel=f2[f"invm_{ax}"] / f1[f"invm_{ax}"] - 1,
                    S_emul_12x12x2=e[f"S_{ax}"], S_AMSET_R0=r0[d][f"S_{ax}"],
                    S_dense_if1=f1[f"S_{ax}"], S_dense_if2=f2[f"S_{ax}"], S_AMSET_dense_if1=d1[d][f"S_{ax}"]))
    out = root / "14_论点证据链与本地补算清单_20261219/结果"
    with open(out / "15_网格对色散的影响.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    (out / "15_网格对色散的影响.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n")
    for r in rows:
        if r["doping_cm3"].endswith("+20"):
            print(f"{r['material']} {r['doping_cm3']} {r['axis']}: band x{r['ratio_band']:.2f}, AMSET sigma x"
                  f"{r['ratio_AMSET_sigma']:.2f}, scattering x{r['ratio_scattering']:.2f}; if1->if2 "
                  f"{100 * r['if1_to_if2_rel']:+.1f} %; S emul/R0 {r['S_emul_12x12x2']:.0f}/{r['S_AMSET_R0']:.0f}, "
                  f"dense/AMSET dense {r['S_dense_if1']:.0f}/{r['S_AMSET_dense_if1']:.0f}")


if __name__ == "__main__":
    main()
