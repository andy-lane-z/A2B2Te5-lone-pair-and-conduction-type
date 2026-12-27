#!/usr/bin/env python3
"""Rough estimate: does the different valley order of the corrected HSE+SOC bands change PF_p / PF_n? No DFT is run.

Transport uses PBE+SOC bands with a scissor. The corrected HSE+SOC SCFs (ISYM = 2; L4-0b Sn2Sb2Te5, L4-0c Sn2Bi2Te5)
differ from them in shape: away from Gamma the valence band sits lower and the conduction band higher, relative to
Gamma, by an almost uniform 0.1-0.2 eV. HSE is known only at the 38 irreducible points of a 12x12x2 mesh, so
D(k) = HSE - PBE (three Kramers pairs on each side of the gap, each relative to Gamma) has to be interpolated, and
the width of the exception at Gamma is not known. It is bracketed:
  star      star-function interpolation through all 38 points (widest)
  linear    trilinear interpolation, symmetrised
  bump_*    star functions through the 37 points without Gamma, plus a Gaussian at Gamma that restores its value;
            half-widths s_par (units of |b1|) and s_z (units of c*): wide 0.05/0.25, medium 0.035/0.15, narrow 0.025/0.08
E = E_PBE + D, group velocities likewise, on a fine mesh; PF = mean_i(sigma_ii S_ii^2), 300 K, +-1e20 cm^-3, the gap
kept at the AMSET value. Two relaxation times: constant, and tau(E) ~ 1/DOS(E) (acoustic-phonon-like, the same
coupling for both carriers; more valleys then also scatter more). With the second the
test below fails by factors of 2-6, so its HSE-corrected values are kept only as a record; do not use them.

Test of the method, where the answer is known: the same procedure turns the PBE bands of compound A into those of B
from the same 38 points, for all 12 ordered pairs, and is compared with the dense-mesh result of B.

Pb2Sb2Te5 and Pb2Bi2Te5 have no corrected HSE. "borrowed" applies D of the Sn compound with the same B cation; it is
an assumption, not a result.

Usage:  python 14_…/脚本/estimate_hse_valley_effect.py .          (needs numpy, ase, spglib, BoltzTraP2; about 2 min on 4 cores)
Writes  14_…/结果/18_谷间高低对PF比的粗估.{csv,json}
Mesh check, run once with FINER = (96, 96, 36), Sn2Sb2Te5, constant tau: PBE 3.98 (3.66 on 72x72x30), star 9.43 (9.17),
bump_medium 7.57 (6.94), bump_narrow 7.02 (6.44).
"""
import csv
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import spglib
from ase.io import read
from ase.units import Bohr
from BoltzTraP2 import fite, sphere

import check_hse_isym as C
import pbe_soc_path_bands as P

HA, KT, NP = 27.211386, 0.025852, 3         # NP Kramers pairs on each side of the gap
MATS, MESH, FINER = P.MATS, (56, 56, 20), (72, 72, 30)
SCHEMES = {"star": None, "linear": None, "bump_wide": (0.05, 0.25), "bump_medium": (0.035, 0.15), "bump_narrow": (0.025, 0.08)}
GAP = {m: json.loads((P.OUT / "17_PBE_SOC路径能带.json").read_text(encoding="utf-8"))[m]["gap_set_in_AMSET_eV"] for m in MATS}
OUT = P.OUT


def evaluate(fit, q, lat):
    """Energies (band, k) in eV and Cartesian gradients (band, xyz, k) in eV Bohr, in chunks."""
    e, v = zip(*[fite.getBands(x, fit[0], lat, fit[1])[:2] for x in np.array_split(q, max(1, len(q) // 80))])
    return np.hstack(e) * HA, np.concatenate(v, axis=-1).transpose(1, 0, 2) * HA


def fit_star(at, lat, k, e, nstar):
    class Data:
        pass
    x = Data()
    x.atoms, x.kpoints, x.ebands, x.mommat, x.get_lattvec = at, k, e / HA, None, lambda: lat
    eq = sphere.get_equivalences(at, None, nstar)
    return eq, fite.fitde3D(x, eq)


def grid(n, cell):
    mp, g = spglib.get_ir_reciprocal_mesh(n, cell, is_shift=[0, 0, 0])
    u, w = np.unique(mp, return_counts=True)
    return g[u] / np.array(n), w / w.sum()


def prepare(job):
    m, mesh = job
    d = P.DENSE / m / "ke-dft-cpu/result/step3_uniform"
    k, e = P.eigenval(d / "EIGENVAL")
    at = read(d / "POSCAR", format="vasp")
    lat = at.cell[:].T / Bohr
    cell = (at.cell[:], at.get_scaled_positions(), at.numbers)
    n = np.array([round(1 / min(x for x in np.unique(np.abs(k[:, j]).round(6)) if x > 0)) for j in range(3)])
    idx = {tuple(np.round(x * n).astype(int) % n): i for i, x in enumerate(k)}
    ki, _ = grid(n, cell)
    sel = [P.NB + 2 * j for j in range(-NP, NP)]                   # one band of each Kramers pair
    ei = e[[idx[tuple(np.round(x * n).astype(int) % n)] for x in ki]][:, sel].T
    f = fit_star(at, lat, ki, ei, 6 * len(ki))
    q, w = grid(mesh, cell)
    E, V = evaluate(f, q, lat)
    kc, _ = grid((12, 12, 2), cell)
    rot = spglib.get_symmetry(cell, symprec=1e-3)["rotations"]
    ops = np.unique(np.array([s * np.round(np.linalg.inv(r).T).astype(int) for r in rot for s in (1, -1)]), axis=0)
    return dict(m=m, at=at, lat=lat, q=q, w=w, E=E, V=V, kc=kc, coarse=evaluate(f, kc, lat)[0], ops=ops,
                vol=abs(np.linalg.det(at.cell[:])) * 1e-24)


def rel(e):
    """Valence bands relative to the VB at Gamma, conduction bands relative to the CB at Gamma."""
    return np.vstack([e[:NP] - e[NP - 1, 0], e[NP:] - e[NP, 0]])


def hse(m):
    k, e, ne = C.outcar_bands(C.HSE / C.CASES[m] / "OUTCAR.gz")
    return k, rel(e[:, [ne + 2 * j for j in range(-NP, NP)]].T)


def correction(base, D, scheme):
    """D on the 38 points -> values and Cartesian gradients on the fine mesh."""
    q, lat, kc = base["q"], base["lat"], base["kc"]
    if scheme == "star":
        return evaluate(fit_star(base["at"], lat, kc, D, 600), q, lat)
    if scheme == "linear":
        n = np.array([12, 12, 2])
        full = np.zeros((2 * NP, *n))
        for x, d in zip(kc, D.T):
            for o in base["ops"]:
                full[(slice(None), *(np.round(o @ x * n).astype(int) % n))] = d

        def f(x):
            out = 0
            for o in base["ops"]:
                y = x @ o.T * n
                i = np.floor(y + 1e-9).astype(int)
                t = y - i
                for c in itertools.product((0, 1), repeat=3):
                    ww = np.prod([np.where(cc, t[:, j], 1 - t[:, j]) for j, cc in enumerate(c)], axis=0)
                    out = out + ww * full[(slice(None), *((i + c) % n).T)]
            return out / len(base["ops"])
        val = f(q)
    else:
        s_par, s_z = SCHEMES[scheme]
        g = int(np.argmin(np.abs(kc).sum(1)))
        keep = np.arange(len(kc)) != g
        smooth = fit_star(base["at"], lat, kc[keep], D[:, keep], 600)
        amp = D[:, g] - evaluate(smooth, kc[[g]], lat)[0][:, 0]
        val, grad = evaluate(smooth, q, lat)

        def f(x):
            b = 0
            for h, k, l in itertools.product((-1, 0, 1), repeat=3):
                y = x - (h, k, l)
                b = b + np.exp(-(y[:, 0] ** 2 + y[:, 1] ** 2 + y[:, 0] * y[:, 1]) / s_par ** 2 - (y[:, 2] / s_z) ** 2)
            return amp[:, None] * b
        val = val + f(q)
    h = 2e-3
    d = np.stack([(f(q + h * u) - f(q - h * u)) / (2 * h) for u in np.eye(3)], axis=1)       # dD/dk_frac
    cart = np.einsum("ji,bik->bjk", lat / (2 * np.pi), d)
    return val, cart if scheme == "linear" else grad + cart


def transport(b, E, V, gap):
    """Constant tau and tau ~ 1/DOS. Kramers pairs: spin factor 2. x and y are averaged (threefold axis)."""
    w, vol = b["w"], b["vol"]
    E = E.copy()
    vbm = E[:NP].max()
    E[NP:] += gap - (E[NP:].min() - vbm)
    E -= vbm
    v2 = np.stack([(V[:, 0] ** 2 + V[:, 1] ** 2) / 2, V[:, 2] ** 2])
    # DOS g(E) and transport distribution X(E) = <v^2 delta(E - E_k)>, both with the same 8 meV Gaussian, so that
    # X/g (tau ~ 1/DOS) is the mean v^2 at that energy and does not blow up where g goes to zero
    de, x0 = 0.002, -1.0
    nx = int((2.0 + gap) / de)
    x = x0 + de * (np.arange(nx) + 0.5)
    ker = np.exp(-0.5 * (np.arange(-20, 21) * de / 0.008) ** 2)
    ker /= ker.sum()

    def spectrum(bands, weight):
        i = np.floor((E[bands] - x0) / de).astype(int).ravel()
        ok = (i >= 0) & (i < nx)
        return np.convolve(np.bincount(i[ok], weights=np.broadcast_to(weight, E[bands].shape).ravel()[ok], minlength=nx), ker, "same")
    side = (slice(0, NP), slice(NP, 2 * NP))
    g = [spectrum(b_, w) for b_ in side]
    X = [[spectrum(b_, v2[a][b_] * w) for b_ in side] for a in (0, 1)]
    mean_v2 = [[np.where(g[c] > 1e-9, X[a][c] / np.maximum(g[c], 1e-9), 0) for c in (0, 1)] for a in (0, 1)]
    out = {}
    for sign in (1, -1):
        lo, hi = -1.0, gap + 1.0
        for _ in range(60):
            mu = (lo + hi) / 2
            f = 1 / (np.exp(np.clip((E - mu) / KT, -500, 500)) + 1)
            lo, hi = (mu, hi) if 2 * (NP - (f @ w).sum()) / vol > sign * 1e20 else (lo, mu)
        fx = 1 / (np.exp(np.clip((x - mu) / KT, -500, 500)) + 1)
        df = fx * (1 - fx) / KT
        for name, tdf in (("const", X), ("1/DOS", mean_v2)):
            l0 = np.array([sum((tdf[a][c] * df).sum() for c in (0, 1)) for a in (0, 1)])
            l1 = np.array([sum((tdf[a][c] * df * (x - mu)).sum() for c in (0, 1)) for a in (0, 1)])
            S = -l1 / l0 / 300 * 1e6
            pf = l0 * S ** 2
            out[name, "p" if sign > 0 else "n"] = dict(
                PF=float(2 * pf[0] + pf[1]) / 3, sigma=float(2 * l0[0] + l0[1]) / 3,
                S_eff=float(np.sqrt((2 * pf[0] + pf[1]) / (2 * l0[0] + l0[1]))), mu=mu)
    r = dict(E_F_below_VBM_meV=round(-1e3 * out["const", "p"]["mu"], 0), E_F_above_CBM_meV=round(1e3 * (out["const", "n"]["mu"] - gap), 0),
             VBM_k=[round(float(y), 3) for y in b["q"][E[:NP].max(axis=0).argmax()]],
             CBM_k=[round(float(y), 3) for y in b["q"][E[NP:].min(axis=0).argmin()]])
    for name in ("const", "1/DOS"):
        p, n = out[name, "p"], out[name, "n"]
        r[name] = dict(PF_ratio=round(p["PF"] / n["PF"], 2), sigma_ratio=round(p["sigma"] / n["sigma"], 2),
                       S_p=round(p["S_eff"], 0), S_n=round(n["S_eff"], 0))
    return r


def corrected(b, D, scheme, gap):
    d, g = correction(b, D, scheme)
    return transport(b, b["E"] + d, b["V"] + g, gap)


def estimate(args):
    """HSE-corrected PF ratio of one compound; D is borrowed from the Sn compound for the Pb ones."""
    b, coarse = args
    m = b["m"]
    src = m if m in C.CASES else m.replace("Pb", "Sn")
    k, H = hse(src)
    assert np.allclose(k, b["kc"], atol=1e-3), "k-point order"
    D = H - coarse[src]
    out = [dict(material=m, D_from=src, scheme="none", **transport(b, b["E"], b["V"], GAP[m]))]
    out += [dict(material=m, D_from=src, scheme=s, **corrected(b, D, s, GAP[m])) for s in SCHEMES]
    return out + [dict(material=m, D_from=src, scheme="bump_medium, half of D", **corrected(b, D / 2, "bump_medium", GAP[m]))]


def test(args):
    """PBE of b -> PBE of every other compound through the 38 points."""
    b, coarse = args
    return [dict(material=b["m"], scheme="none", **transport(b, b["E"], b["V"], GAP[b["m"]]))] + [
        dict(start=b["m"], target=t, scheme=s, **corrected(b, coarse[t] - coarse[b["m"]], s, GAP[t]))
        for t in MATS if t != b["m"] for s in SCHEMES]


def main():
    jobs = [(m, FINER) for m in C.CASES] + [(m, MESH) for m in MATS]
    with ProcessPoolExecutor(4) as ex:
        done = list(ex.map(prepare, jobs))
        fine, b = {x["m"]: x for x in done[:len(C.CASES)]}, done[len(C.CASES):]
        coarse = {x["m"]: rel(x["coarse"]) for x in b}
        est = [ex.submit(estimate, (fine.get(x["m"], x), coarse)) for x in b]
        tst = [ex.submit(test, (x, coarse)) for x in b]
        est, tst = [x.result() for x in est], [x.result() for x in tst]
    rows, taus = [], ("const", "1/DOS")
    base = {x[0]["material"]: x[0] for x in tst}                      # MESH, the reference of the test
    tests = [y for x in tst for y in x[1:]]
    summ = dict(mesh=dict(test_and_Pb=MESH, Sn_estimates=FINER), test={}, estimate={})
    for s in SCHEMES:
        for t in taus:
            sel = [x for x in tests if x["scheme"] == s]
            true = np.log([base[x["target"]][t]["PF_ratio"] for x in sel])
            start = np.log([base[x["start"]][t]["PF_ratio"] for x in sel])
            got = np.log([x[t]["PF_ratio"] for x in sel])
            rms = lambda y: round(float(np.exp(np.sqrt((y ** 2).mean()))), 2)
            summ["test"][f"{s}, {t}"] = dict(
                n=len(sel), typical_factor_error=rms(got - true), without_correction=rms(start - true),
                worst=[round(float(np.exp((got - true).min())), 2), round(float(np.exp((got - true).max())), 2)],
                direction_right=int((np.sign(got - start) == np.sign(true - start)).sum()))
            print("test", s, t, summ["test"][f"{s}, {t}"])
    print("test, star, const:", [(x["start"], x["target"], base[x["start"]]["const"]["PF_ratio"], "->", x["const"]["PF_ratio"], "true",
                                  base[x["target"]]["const"]["PF_ratio"]) for x in tests if x["scheme"] == "star"])
    for rows_ in est:
        m = rows_[0]["material"]
        summ["estimate"][m] = dict(D_from=rows_[0]["D_from"], borrowed=rows_[0]["D_from"] != m)
        for x in rows_:
            print(f"{m} D from {x['D_from']} {x['scheme']:24s}", *(f"{t}: PF {x[t]['PF_ratio']:.2f} sigma {x[t]['sigma_ratio']:.2f} "
                  f"S {x[t]['S_p']:.0f}/{x[t]['S_n']:.0f} |" for t in taus), "EF", x["E_F_below_VBM_meV"], x["E_F_above_CBM_meV"], x["VBM_k"], x["CBM_k"])
        for t in taus:
            v = [x[t]["PF_ratio"] for x in rows_ if x["scheme"] in SCHEMES]
            summ["estimate"][m][t] = dict(PBE_SOC=rows_[0][t]["PF_ratio"], range=[min(v), max(v)],
                                          by_scheme={x["scheme"]: x[t]["PF_ratio"] for x in rows_[1:]})
    flat = lambda kind, a, b_, s, x: [kind, a, b_, s] + [x[t][c] for t in taus for c in ("PF_ratio", "sigma_ratio", "S_p", "S_n")] + [
        x["E_F_below_VBM_meV"], x["E_F_above_CBM_meV"], " ".join(map(str, x["VBM_k"])), " ".join(map(str, x["CBM_k"]))]
    for x in (y for z in est for y in z):
        kind = "PBE+SOC" if x["scheme"] == "none" else "HSE-corrected" if x["D_from"] == x["material"] else "borrowed"
        rows.append(flat(kind, x["material"], "" if x["scheme"] == "none" else x["D_from"], x["scheme"], x))
    rows += [flat("test reference", x["material"], "", "none", x) for x in base.values()]
    rows += [flat("test", x["start"], x["target"], x["scheme"], x) for x in tests]
    with open(OUT / "18_谷间高低对PF比的粗估.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["kind", "material", "D_from_or_target", "scheme"] + [f"{c} ({t})" for t in ("const tau", "tau~1/DOS")
                   for c in ("PF_p/PF_n", "sigma_p/sigma_n", "S_p", "S_n")] + ["E_F_below_VBM_meV", "E_F_above_CBM_meV", "VBM_k", "CBM_k"])
        w.writerows(rows)
    (OUT / "18_谷间高低对PF比的粗估.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
