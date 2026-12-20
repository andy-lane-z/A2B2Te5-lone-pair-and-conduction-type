#!/usr/bin/env python3
"""BT2 x DPT: p- versus n-type power factor of the four A2B2Te5, acoustic-phonon scattering only.

Question: does the hole advantage survive when transport is taken from the dense-mesh
BoltzTraP2 run (S and sigma/tau independent of tau) and the relaxation time from a
deformation-potential (acoustic phonon) model?  Other scattering (POP, IMP) is left out
on purpose, so absolute mobilities and PF are upper bounds; the p/n ratio is the result.

Inputs (all in the repository, nothing new computed by DFT):
  BoltzTraP2 CRTA, dense PBE+SOC mesh (28x28x7 / 28x28x6), scissor to the AMSET gap:
      A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step8.1_boltztrap/boltztrap_crta.json
  Deformation potential tensors D_ij = dE/d(eps_ij) of the band-edge states, PBE+SOC 12x12x2:
      05_SOC_AMSET补算/<m>/03_SOC形变势/{band_edges.json, deformation.h5}
  Elastic tensor (Voigt, GPa):  05_SOC_AMSET补算/<m>/04_AMSET输运/settings.yaml
  AMSET mobility split, for the check:  14_…/结果/07_输运_p与n对比_300K.csv

Method, per compound, carrier and doping (300 K, |n| = 1e19 and 1e20 cm^-3):
  1. BoltzTraP2 at that n: S_ii and (sigma/tau)_ii (zz = 3*trace/3 - xx - yy).
  2. Density-of-states mass m_d from the same S and n, single parabolic band with the
     statistics BoltzTraP2 used (constant tau):  S = (k/e)[5F_3/2 / (3F_1/2) - eta],
     n = (1/2pi^2)(2 m_d kT / hbar^2)^{3/2} F_1/2(eta).  m_d counts every valley, i.e. all
     final states an acoustic phonon can scatter into (this is what AMSET's ADP does).
  3. Acoustic deformation-potential rate  1/tau(E) = (2pi/hbar) kT (Xi^2/C) g_spin(E),
     tau(E) proportional to E^-1/2; the constant tau that gives the same conductivity is
     tau_eff = tau(kT) * 2F_0(eta) / (3F_1/2(eta)).   [non-degenerate limit = Bardeen-Shockley]
     Xi^2/C, two ways:
       "BS"     : classic Bardeen-Shockley, longitudinal mode along x only:
                  Xi^2/C = <D_xx^2>_valley star / C11   (star = the C3v images of the edge valley)
       "tensor" : full tensors, all three acoustic modes, averaged over phonon directions q:
                  Xi^2/C = < sum_modes (q.D.e_mode)^2 / (rho v_mode^2) >_q   (Christoffel, full C_ijkl)
  4. sigma_ii = (sigma/tau)_ii * tau_eff, mu_ii = sigma_ii/(n e), PF = mean_i sigma_ii S_ii^2.
  5. PF_p/PF_n = (S term) * (sigma/tau term) * (tau term), each a p/n ratio.
  Variant: m_d replaced by the conductivity mass (one light valley; upper bound on tau).

Usage:  python 14_论点证据链与本地补算清单_20261219/脚本/bt2_dpt_pn.py [repo_root]
Writes: 14_…/结果/13_BT2xDPT_p与n对比.csv, 13_BT2xDPT_p与n对比.json
"""
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import yaml
from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
HERE = ROOT / "14_论点证据链与本地补算清单_20261219"
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
T = 300.0
DOPINGS = [1e20, 1e19]
HBAR, KB, E, M0 = 1.054571817e-34, 1.380649e-23, 1.602176634e-19, 9.1093837015e-31
KT = KB * T


# ------------------------------------------------------------------ Fermi integrals, SPB
def F(j, eta):
    f = lambda x: x ** j / (1.0 + np.exp(np.clip(x - eta, -700, 700)))
    hi = max(eta, 0) + 60
    return quad(f, 0, hi, limit=200, points=[max(eta, 0)] if eta > 0 else None)[0]


def s_crta(eta):                       # constant tau (lambda = 1/2), in units of k/e
    return 5 * F(1.5, eta) / (3 * F(0.5, eta)) - eta


def eta_from_S(S_abs):
    return brentq(lambda x: s_crta(x) - S_abs / (KB / E), -20, 60)


def md_from(n_m3, eta):                # DOS mass (m0) from n and eta, spin (Kramers) factor 2
    return (2 * np.pi ** 2 * n_m3 / F(0.5, eta)) ** (2 / 3) * HBAR ** 2 / (2 * KT) / M0


def tau_eff(xi2_over_C, md, eta):      # xi2_over_C in eV^2 / Pa
    tau_kT = 2 * np.pi * HBAR ** 4 / (xi2_over_C * E ** 2 * KT * (2 * md * M0) ** 1.5 * np.sqrt(KT))
    return tau_kT * 2 * F(0, eta) / (3 * F(0.5, eta))


# ------------------------------------------------------------------ BoltzTraP2 at a given n
def bt2_at(m, n_target):
    d = json.loads((ROOT / "A2B2Te5_SOC_dense/materials" / m /
                    "ke-dft-cpu/result/step8.1_boltztrap/boltztrap_crta.json").read_text())
    it = d["temperatures_K"].index(T)
    c = np.array(d["carrier_conc_cm-3"][it])
    S = {k: np.array(d[key][it]) for k, key in
         (("avg", "seebeck_V_per_K"), ("xx", "seebeck_xx_V_per_K"), ("yy", "seebeck_yy_V_per_K"))}
    sg = {k: np.array(d[key][it]) for k, key in
          (("avg", "sigma_over_tau_S_per_m_s"), ("xx", "sigma_over_tau_xx"), ("yy", "sigma_over_tau_yy"))}
    S["zz"], sg["zz"] = 3 * S["avg"] - S["xx"] - S["yy"], 3 * sg["avg"] - sg["xx"] - sg["yy"]
    sel = np.where(np.sign(c) == np.sign(n_target))[0]          # one branch, monotonic in mu
    x = np.log10(np.abs(c[sel]))
    o = np.argsort(x)
    xt = np.log10(abs(n_target))
    assert x[o][0] < xt < x[o][-1], (m, n_target)
    g = lambda a: float(np.interp(xt, x[o], a[sel][o]))
    out = {f"S_{k}": g(v) for k, v in S.items()}
    out.update({f"sot_{k}": g(v) for k, v in sg.items()})
    return out


# ------------------------------------------------------------------ deformation potentials, elastic
def voigt_to_full(Cv):
    idx = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (1, 2): 3, (2, 1): 3, (0, 2): 4, (2, 0): 4, (0, 1): 5, (1, 0): 5}
    C = np.zeros((3, 3, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    C[i, j, k, l] = Cv[idx[i, j]][idx[k, l]]
    return C * 1e9                                            # Pa


def edge_tensors(m):
    be = json.loads((ROOT / "05_SOC_AMSET补算" / m / "03_SOC形变势/band_edges.json").read_text())
    with h5py.File(ROOT / "05_SOC_AMSET补算" / m / "03_SOC形变势/deformation.h5", "r") as f:
        D = f["deformation_potentials_up"][()]
        K = f["kpoints"][()]
    out = {}
    for car, key in (("p", "hole"), ("n", "electron")):
        hits = be[key]["hits"]
        Ds = [D[h["band_h5"], h["k_h5"]] for h in hits]
        out[car] = dict(D=np.mean(Ds, axis=0), k=K[hits[0]["k_h5"]].tolist(),
                        E1_xx_json=be[key]["E1_xx_eV"], E1_yy_json=be[key]["E1_yy_eV"], E1_iso_json=be[key]["E1_iso_eV"])
    return out


def c3v_ops():
    ops = []
    for a in (0, 2 * np.pi / 3, 4 * np.pi / 3):
        R = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        ops += [R, R @ np.diag([1, -1, 1])]
    return ops


def xi2C_bs(D, C):
    """Bardeen-Shockley: LA along x; valley star average of D_xx^2 over C3v images; C11."""
    dxx = [(R @ D @ R.T)[0, 0] for R in c3v_ops()]
    return float(np.mean(np.square(dxx))) / C[0, 0, 0, 0], float(np.sqrt(np.mean(np.square(dxx))))


def sphere(n=4000):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)


def xi2C_tensor(D, C):
    """All acoustic modes, full D and C, averaged over phonon directions (Christoffel)."""
    tot = []
    for q in sphere():
        G = np.einsum("ijkl,j,l->ik", C, q, q)
        w, V = np.linalg.eigh(G)
        assert w.min() > 0
        tot.append(sum((q @ D @ V[:, a]) ** 2 / w[a] for a in range(3)))
    return float(np.mean(tot))


# ------------------------------------------------------------------ main
def main():
    amset = {}
    with open(HERE / "结果/07_输运_p与n对比_300K.csv", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            d = float(r["doping_cm3"])
            amset[(r["material"], "p" if d > 0 else "n", abs(d))] = dict(
                mu_ADP_xx=float(r["mu_ADP_xx/zz"].split("/")[0]), mu_ADP_zz=float(r["mu_ADP_xx/zz"].split("/")[1]),
                mu_overall_xx=float(r["mu_overall_xx/zz"].split("/")[0]),
                mu_overall_zz=float(r["mu_overall_xx/zz"].split("/")[1]))
    rows, summary = [], {}
    for m in MATS:
        st = yaml.safe_load((ROOT / "05_SOC_AMSET补算" / m / "04_AMSET输运/settings.yaml").read_text())
        C = voigt_to_full([[float(x) for x in row] for row in st["elastic_constant"]])
        tens = edge_tensors(m)
        coup = {}
        for car in "pn":
            D = tens[car]["D"]
            bs, e1 = xi2C_bs(D, C)
            coup[car] = dict(BS=bs, tensor=xi2C_tensor(D, C), E1_BS_eV=e1,
                             D_diag=np.diag(D).round(3).tolist(), D_xy=round(float(D[0, 1]), 3),
                             k_edge_12x12x2=tens[car]["k"])
        summary[m] = dict(C11_GPa=C[0, 0, 0, 0] / 1e9, C33_GPa=C[2, 2, 2, 2] / 1e9, coupling=coup, doping={})
        for dop in DOPINGS:
            res = {}
            for car, sgn in (("p", 1), ("n", -1)):
                b = bt2_at(m, sgn * dop)
                n_m3 = dop * 1e6
                Sabs = abs(b["S_avg"])
                eta = eta_from_S(Sabs)
                md = md_from(n_m3, eta)
                mc = {k: n_m3 * E ** 2 / b[f"sot_{k}"] / M0 for k in ("xx", "yy", "zz")}
                mc_geo = float(np.prod(list(mc.values())) ** (1 / 3))
                r = dict(material=m, carrier=car, doping_cm3=sgn * dop, T_K=T,
                         S_xx_uV=b["S_xx"] * 1e6, S_zz_uV=b["S_zz"] * 1e6, S_avg_uV=b["S_avg"] * 1e6,
                         sot_xx=b["sot_xx"], sot_zz=b["sot_zz"], sot_avg=b["sot_avg"],
                         eta=eta, m_d_seebeck=md, m_c_xx=mc["xx"], m_c_zz=mc["zz"], m_c_geo=mc_geo,
                         E1_BS_eV=coup[car]["E1_BS_eV"])
                for model in ("BS", "tensor"):
                    for mass_name, mass in (("md", md), ("mc", mc_geo)):
                        tag = f"{model}_{mass_name}"
                        tau = tau_eff(coup[car][model], mass, eta)
                        sg = {k: b[f"sot_{k}"] * tau for k in ("xx", "yy", "zz")}
                        Sd = {k: b[f"S_{k}"] for k in ("xx", "yy", "zz")}
                        r[f"tau_fs_{tag}"] = tau * 1e15
                        r[f"mu_xx_{tag}"] = sg["xx"] / (n_m3 * E) * 1e4
                        r[f"mu_zz_{tag}"] = sg["zz"] / (n_m3 * E) * 1e4
                        r[f"PF_{tag}"] = float(np.mean([sg[k] * Sd[k] ** 2 for k in sg])) * 1e3
                a = amset.get((m, car, dop))
                if a:
                    r.update({f"AMSET_{k}": v for k, v in a.items()})
                rows.append(r)
                res[car] = r
            p, n = res["p"], res["n"]
            # sigma-weighted Seebeck, S_eff^2 = mean_i(sigma_ii S_ii^2) / mean_i(sigma_ii); trigonal: yy = xx
            Seff = lambda r: ((2 * r["sot_xx"] * r["S_xx_uV"] ** 2 + r["sot_zz"] * r["S_zz_uV"] ** 2)
                              / (2 * r["sot_xx"] + r["sot_zz"])) ** 0.5
            split = dict(S_term=(Seff(p) / Seff(n)) ** 2, sot_term=p["sot_avg"] / n["sot_avg"])
            for model in ("BS", "tensor"):
                for mass_name in ("md", "mc"):
                    tag = f"{model}_{mass_name}"
                    split[f"tau_term_{tag}"] = p[f"tau_fs_{tag}"] / n[f"tau_fs_{tag}"]
                    split[f"PF_ratio_{tag}"] = p[f"PF_{tag}"] / n[f"PF_{tag}"]
            split["PF_ratio_equal_tau"] = split["PF_ratio_BS_md"] / split["tau_term_BS_md"]
            summary[m]["doping"][f"{dop:.0e}"] = split
    out = HERE / "结果"
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(out / "13_BT2xDPT_p与n对比.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    (out / "13_BT2xDPT_p与n对比.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1))
    return rows, summary


if __name__ == "__main__":
    rows, summary = main()
    for r in rows:
        if abs(r["doping_cm3"]) != 1e20:
            continue
        print(f"{r['material']} {r['carrier']}: S {r['S_avg_uV']:.0f} m_d {r['m_d_seebeck']:.2f} m_c {r['m_c_geo']:.3f} "
              f"E1_BS {r['E1_BS_eV']:.2f} | mu_xx BS_md {r['mu_xx_BS_md']:.0f} tensor_md {r['mu_xx_tensor_md']:.0f} "
              f"tensor_mc {r['mu_xx_tensor_mc']:.0f} | AMSET ADP {r.get('AMSET_mu_ADP_xx', float('nan')):.0f} "
              f"overall {r.get('AMSET_mu_overall_xx', float('nan')):.0f}")
    for m, s in summary.items():
        d = s["doping"]["1e+20"]
        print(m, {k: round(v, 2) for k, v in d.items()})
