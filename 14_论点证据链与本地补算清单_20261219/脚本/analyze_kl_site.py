#!/usr/bin/env python
"""L5: site- and bond-resolved anharmonicity from the kl-dft-cpu results.

Question (task sheet section 10, L5): in A2B2Te5 the B site (next to the vdW
gap) carries an expressed lone pair, the A site does not.  Is the expressed B
sublattice the stronger phonon scatterer (H1), or is the unexpressed,
resonantly bonded A sublattice at least as anharmonic (H2)?  A and B have
almost the same mass in Sn2Sb2Te5 (118.7 / 121.8) and Pb2Bi2Te5 (207.2 / 209.0),
so there the comparison is a within-crystal control.  It is NOT in Sn2Bi2Te5
(118.7 / 209.0) and Pb2Sb2Te5 (207.2 / 121.8): run kl_equal_mass.py as well
(2026-12-28; reported next to the verdict, the rules below are unchanged).

Inputs (one material per run), all from kl-dft-cpu:
  S5_fc   : phono3py_disp.yaml, fc2.hdf5, fc3.hdf5 (the cutoff chosen in S6),
            BORN (optional)
  S6_kappa: kappa-m*.hdf5 (phono3py, RTA or LBTE), cutoff_selection.json,
            kappa_summary.json
Give --s5 and --s6 and the files are found automatically (printed); any file
can be given explicitly instead.

What it computes at one temperature (default 300 K):
  * per site (A, B, Te1, Te2, Te3): Cv-weighted mean and rms mode Grueneisen
    parameter, Cv-weighted mean anharmonic linewidth Gamma (THz), share of
    kappa_xx and kappa_zz (RTA mode decomposition), per-atom values;
    weights = eigenvector weight of the site, averaged over degenerate modes.
  * per bond class: bond-stretch force constant K2 = -e.Phi2(i,j).e (eV/A^2),
    cubic constant K3 = -sum Phi3(i,j,j) e e e (eV/A^3) and -K3/K2 (1/A).
    For a pair potential V(r): K2 = V'', K3 = V'''.
  * a frequency-resolved table (site DOS, site kappa_xx/zz) for a figure.
  * a verdict with the criteria fixed in advance (see VERDICT RULES below):
    primary = Cv-weighted linewidth B/A plus the bond cubic constants;
    the site-projected Grueneisen parameter is reported only.
    Known-answer tests (pair springs on the Sn2Sb2Te5 cell, 3x3x1, symfc,
    phono3py RTA and LBTE): B-Te2 made 4x more anharmonic -> H1; A-Te bonds
    made more anharmonic -> H2; bond constants recovered to 1e-3.
    Run with phono3py 4.14 and with 3.24.0 / phonopy 2.47.1 (the atomate2_p_a env on
    jzzn): identical verdicts and ratios. phono3py < 4 needs the compact fc2/fc3
    expanded to full format for Gruneisen (full_fc below; 144 atoms -> fc3 ~0.65 GB).

Mode Grueneisen parameters come from fc2 + fc3 (phono3py Gruneisen class) at
the q points of the kappa file; frequencies are cross-checked against the
kappa file (the run stops if they differ by more than 0.01 THz away from Gamma).

Usage
  python analyze_kl_site.py --mat Pb2Bi2Te5 --s5 <step5_fc> --s6 <step6_kappa> \
      --out <dir>
  python analyze_kl_site.py --combine <dir>/*_kl_site.json --out <dir>

Needs phonopy, phono3py, h5py, numpy (the atomate2_p_a env on jzzn has them).
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import math
import os
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

B_ELEMS = {"Sb", "Bi"}
A_ELEMS = {"Sn", "Pb", "Ge"}
SITES = ["A", "B", "Te1", "Te2", "Te3"]
FMIN = 0.1           # THz: modes below this are left out of gamma/Gamma averages
DEGEN_TOL = 1e-4     # THz: degenerate-set tolerance
FREQ_TOL = 0.01      # THz: allowed |f(kappa file) - f(fc2)| away from Gamma
RCUT = 4.0           # A: bond search radius around cations
# VERDICT RULES (fixed before any result; task sheet L5)
SITE_RATIO = 1.10    # linewidth B/A ratio counted as "B scatters clearly more"
EQUAL_HI = 1.00      # linewidth B/A <= this: "A at least as anharmonic" (H2)
BOND_RATIO = 1.10    # |K3/K2| of B-Te2 over B-Te1 and over the A bonds, for H1


# ----------------------------------------------------------------- helpers
def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def _first(paths):
    for p in paths:
        if p and Path(p).is_file():
            return Path(p)
    return None


def discover(args):
    """Fill args.fc2/fc3/disp_yaml/born/kappa from --s5/--s6 when not given."""
    s5 = Path(args.s5) if args.s5 else None
    s6 = Path(args.s6) if args.s6 else None
    found = {}
    chosen = None
    if s6 and (s6 / "cutoff_selection.json").is_file():
        try:
            chosen = json.loads((s6 / "cutoff_selection.json").read_text(
                encoding="utf-8")).get("chosen_cut")
        except Exception as e:  # noqa: BLE001
            print("[WARN] cutoff_selection.json unreadable: %s" % e)
    found["chosen_cut"] = chosen
    if not args.fc3:
        cands = []
        if chosen is not None:
            tag = ("%.2f" % float(chosen)).replace(".", "p")
            for root in (s6, s5):
                if root:
                    cands += sorted(glob.glob(str(root / "**" / ("cut3_%s" % tag)
                                                  / "fc3.hdf5"), recursive=True))
        for root in (s6, s5):
            if root:
                cands += [root / "fc3.hdf5", root / "phono3py" / "fc3.hdf5"]
        f3 = _first(cands)
        if f3 is None:
            sys.exit("[ERROR] fc3.hdf5 not found; give --fc3 (and --fc2)")
        args.fc3 = str(f3)
    if not args.fc2:
        f2 = Path(args.fc3).with_name("fc2.hdf5")
        if not f2.is_file():
            sys.exit("[ERROR] no fc2.hdf5 next to %s; give --fc2" % args.fc3)
        args.fc2 = str(f2)
    if not args.disp_yaml:
        cands = []
        for root in (s5, s6):
            if root:
                cands += [root / "phono3py" / "phono3py_disp.yaml",
                          root / "phono3py_disp.yaml"]
        y = _first(cands)
        if y is None and s5:
            g = sorted(glob.glob(str(s5 / "**" / "phono3py_disp.yaml"),
                                 recursive=True))
            y = Path(g[0]) if g else None
        if y is None:
            sys.exit("[ERROR] phono3py_disp.yaml not found; give --disp-yaml")
        args.disp_yaml = str(y)
    if not args.kappa and s6:
        ks = sorted(glob.glob(str(s6 / "kappa-m*.hdf5")))
        if ks:
            def npts(p):
                try:
                    import h5py
                    with h5py.File(p, "r") as f:
                        return int(np.prod(f["mesh"][:]))
                except Exception:  # noqa: BLE001
                    return 0
            args.kappa = str(max(ks, key=npts))
    if not args.kappa:
        sys.exit("[ERROR] kappa-m*.hdf5 not found; give --kappa")
    nac = None
    if s6 and (s6 / "kappa_summary.json").is_file():
        try:
            nac = json.loads((s6 / "kappa_summary.json").read_text(
                encoding="utf-8")).get("nac")
        except Exception:  # noqa: BLE001
            nac = None
    found["kappa_summary_nac"] = nac
    if args.born is None and not args.no_nac:
        cands = []
        for root in (s6, s5):
            if root:
                cands += [root / "BORN", root / "phono3py" / "BORN"]
        b = _first(cands)
        if b is not None and nac is False:
            print("[..] kappa_summary.json says nac=false: BORN not used")
            b = None
        args.born = str(b) if b else None
    return found


def site_labels(symbols, frac_z):
    """A, B, Te1 (vdW side), Te2 (between A and B), Te3 (layer centre)."""
    te = [i for i, s in enumerate(symbols) if s == "Te"]
    zs = [frac_z[i] % 1.0 for i in te]

    def cdist(a, b):
        return abs(((a - b + 0.5) % 1.0) - 0.5)
    # Te3 sits on the inversion centre of the nonuple layer: the other Te
    # heights are mirrored about it (z -> 2 zc - z).
    centre = [zc for zc in zs
              if all(min(cdist((2 * zc - z) % 1.0, y) for y in zs) < 1e-3
                     for z in zs)]
    if len(centre) != 1:
        sys.exit("[ERROR] cannot identify the centre Te (Te3); Te heights %s"
                 % [round(z, 4) for z in zs])
    zc = centre[0]

    def cyc(z):
        return abs(((z - zc + 0.5) % 1.0) - 0.5)
    dist = sorted({round(cyc(frac_z[i]), 3) for i in te} - {0.0})
    if len(dist) != 2:
        sys.exit("[ERROR] expected two outer Te distances from Te3, got %s" % dist)
    labs = []
    for i, s in enumerate(symbols):
        if s in B_ELEMS:
            labs.append("B")
        elif s in A_ELEMS:
            labs.append("A")
        elif s == "Te":
            d = round(cyc(frac_z[i]), 3)
            labs.append("Te3" if d == 0.0 else ("Te2" if d == dist[0] else "Te1"))
        else:
            sys.exit("[ERROR] unexpected element %s" % s)
    return labs


def thz_factor():
    try:
        from phonopy.physical_units import get_physical_units
        return get_physical_units().DefaultToTHz
    except Exception:  # noqa: BLE001
        from phonopy.units import VaspToTHz
        return VaspToTHz


def full_fc(primitive, fc2, fc3):
    """Expand compact fc2 / fc3 (first index over primitive atoms) to the full supercell
    format by the pure translations of the supercell. phono3py >= 4 does this inside
    Gruneisen; phono3py 3.x (e.g. 3.24 on jzzn) does not and fails with an IndexError.
    Checked against phono3py 4.14 compact_fc3_to_full_fc3 and phonopy
    compact_fc_to_full_fc: max difference 1e-15."""
    p2s, perms = primitive.p2s_map, primitive.atomic_permutations
    if fc2.shape[0] != fc2.shape[1]:
        n = fc2.shape[1]
        f2 = np.zeros((n, n, 3, 3), dtype="double", order="C")
        for perm in perms:
            for ip, s0 in enumerate(p2s):
                f2[perm[s0]][perm] = fc2[ip]
        fc2 = f2
    if fc3.shape[0] != fc3.shape[1]:
        n = fc3.shape[1]
        f3 = np.zeros((n, n, n, 3, 3, 3), dtype="double", order="C")
        for perm in perms:
            ix = np.ix_(perm, perm)
            for ip, s0 in enumerate(p2s):
                f3[perm[s0]][ix] = fc3[ip]
        fc3 = f3
    return fc2, fc3


def make_gruneisen(ph3):
    from phono3py.phonon3.gruneisen import Gruneisen
    kw = dict(nac_params=ph3.nac_params)
    fc2, fc3 = ph3.fc2, ph3.fc3
    try:
        import phono3py
        major = int(str(phono3py.__version__).split(".")[0])
    except Exception:  # noqa: BLE001
        major = 0
    if major < 4 and (fc2.shape[0] != fc2.shape[1] or fc3.shape[0] != fc3.shape[1]):
        print("[..] phono3py %s: expanding compact fc2/fc3 to full format for Gruneisen"
              % phono3py.__version__)
        fc2, fc3 = full_fc(ph3.primitive, fc2, fc3)
    try:
        return Gruneisen(fc2, fc3, ph3.supercell, ph3.primitive, **kw)
    except TypeError:
        return Gruneisen(fc2, fc3, ph3.supercell, ph3.primitive,
                         factor=thz_factor(), **kw)


def degenerate_groups(f):
    groups, cur = [], [0]
    for b in range(1, len(f)):
        if abs(f[b] - f[cur[-1]]) < DEGEN_TOL:
            cur.append(b)
        else:
            groups.append(cur)
            cur = [b]
    groups.append(cur)
    return groups


def group_mean(x, groups):
    y = np.array(x, dtype=float, copy=True)
    for g in groups:
        if len(g) > 1:
            y[g] = x[g].mean(axis=0)
    return y


# ----------------------------------------------------------------- analysis
def analyse(args):
    import h5py
    import phono3py

    found = discover(args)
    files = {"disp_yaml": args.disp_yaml, "fc2": args.fc2, "fc3": args.fc3,
             "kappa": args.kappa, "born": args.born}
    for k, v in files.items():
        print("[..] %-9s %s" % (k, v))
    ph3 = phono3py.load(args.disp_yaml, fc2_filename=args.fc2,
                        fc3_filename=args.fc3, born_filename=args.born,
                        is_nac=bool(args.born), produce_fc=False, log_level=0)
    prim = ph3.primitive
    sc = ph3.supercell
    if ph3.phonon_supercell_matrix is not None and not np.array_equal(
            np.array(ph3.phonon_supercell_matrix), np.array(ph3.supercell_matrix)):
        sys.exit("[ERROR] fc2 and fc3 supercells differ; Grueneisen needs one")
    syms = list(prim.symbols)
    labs = site_labels(syms, prim.scaled_positions[:, 2])
    masses = {lab: float(prim.masses[labs.index(lab)]) for lab in SITES}
    elem = {lab: syms[labs.index(lab)] for lab in SITES}
    nat = {lab: labs.count(lab) for lab in SITES}
    print("[..] sites: " + ", ".join("%s=%s(x%d)" % (s, elem[s], nat[s])
                                     for s in SITES))

    # ---------------- kappa file
    with h5py.File(args.kappa, "r") as f:
        temps = f["temperature"][:]
        it = int(np.argmin(np.abs(temps - args.temperature)))
        T = float(temps[it])
        q = f["qpoint"][:]
        w = f["weight"][:].astype(float)
        freq = f["frequency"][:]
        gam = f["gamma"][it]
        cv = f["heat_capacity"][it]
        kappa = f["kappa"][it]
        lbte = "kappa_RTA" in f
        kappa_rta = f["kappa_RTA"][it] if lbte else kappa
        mk = f["mode_kappa_RTA"][it] if lbte else f["mode_kappa"][it]
        mesh = f["mesh"][:].tolist()
    nq, nb = freq.shape
    # mode_kappa normalisation: kappa = sum(mk)/sum(w) in phono3py >= 2
    chk = mk.sum(axis=(0, 1)) / w.sum()
    if not np.allclose(chk[[0, 2]], kappa_rta[[0, 2]], rtol=1e-3, atol=1e-6):
        sys.exit("[ERROR] mode_kappa does not sum to kappa (%s vs %s); "
                 "check the phono3py version" % (chk[:3], kappa_rta[:3]))
    print("[..] T = %.0f K, mesh %s, %d irreducible q, %s; kappa(xx,zz) = "
          "%.4f, %.4f W/mK (RTA %.4f, %.4f)"
          % (T, mesh, nq, "LBTE" if lbte else "RTA", kappa[0], kappa[2],
             kappa_rta[0], kappa_rta[2]))

    # ---------------- Grueneisen + eigenvectors at the same q points
    gr = make_gruneisen(ph3)
    gr.set_qpoints(np.ascontiguousarray(q, dtype="double"))
    gr.run()
    gp = gr.gruneisen_parameters if hasattr(type(gr), "gruneisen_parameters") \
        else gr.get_gruneisen_parameters()
    gp = np.array(gp, dtype=float)
    if gp.size == nq * nb * 9:          # Grueneisen tensor per mode (phono3py)
        gt = gp.reshape(nq, nb, 3, 3)
    elif gp.size == nq * nb:            # scalar only (older versions)
        gt = np.zeros((nq, nb, 3, 3))
        for a in range(3):
            gt[:, :, a, a] = gp.reshape(nq, nb)
        print("[WARN] only scalar Grueneisen parameters: in-plane/zz split not available")
    else:
        sys.exit("[ERROR] unexpected Grueneisen array size %d" % gp.size)
    dm = gr.dynamical_matrix if hasattr(type(gr), "dynamical_matrix") else gr._dm
    fac = thz_factor()
    wsite = np.zeros((nq, nb, len(SITES)))
    f_dm = np.zeros((nq, nb))
    for iq in range(nq):
        dm.run(q[iq])
        ev, vec = np.linalg.eigh(dm.dynamical_matrix)
        f_dm[iq] = np.sign(ev) * np.sqrt(np.abs(ev)) * fac
        amp = (np.abs(vec) ** 2).reshape(len(syms), 3, nb).sum(axis=1)  # (nat, nb)
        for s_i, s in enumerate(SITES):
            wsite[iq, :, s_i] = amp[[a for a, l in enumerate(labs) if l == s]].sum(axis=0)
        groups = degenerate_groups(freq[iq])
        wsite[iq] = group_mean(wsite[iq], groups)
        gt[iq] = group_mean(gt[iq], groups)
    gp = np.trace(gt, axis1=2, axis2=3) / 3.0          # mode Grueneisen parameter
    g_in = 0.5 * (gt[:, :, 0, 0] + gt[:, :, 1, 1])      # response to in-plane strain
    g_zz = gt[:, :, 2, 2]                               # response to strain along c
    at_gamma = np.linalg.norm(q, axis=1) < 1e-8
    dfreq = np.abs(f_dm - freq)[~at_gamma]
    dmax = float(dfreq.max()) if dfreq.size else 0.0
    print("[..] max |f(fc2) - f(kappa file)| away from Gamma = %.2e THz" % dmax)
    if dmax > FREQ_TOL:
        sys.exit("[ERROR] frequencies differ by %.3g THz: fc2/BORN do not match "
                 "the kappa file (wrong cutoff dir or NAC setting?)" % dmax)
    if not np.allclose(wsite.sum(axis=2), 1.0, atol=1e-6):
        sys.exit("[ERROR] site weights do not sum to 1")

    # ---------------- site averages
    ok = freq > FMIN
    Wc = (w[:, None] * cv) * ok             # Cv weight
    Wn = np.repeat(w[:, None], nb, axis=1)  # mode-count weight
    site = {}
    for s_i, s in enumerate(SITES):
        ws = wsite[:, :, s_i]
        a = Wc * ws
        g_mean = float((a * gp).sum() / a.sum())
        g_rms = float(math.sqrt((a * gp ** 2).sum() / a.sum()))
        gin_rms = float(math.sqrt((a * g_in ** 2).sum() / a.sum()))
        gzz_rms = float(math.sqrt((a * g_zz ** 2).sum() / a.sum()))
        G_mean = float((a * gam).sum() / a.sum())
        share = (mk * ws[:, :, None]).sum(axis=(0, 1)) / mk.sum(axis=(0, 1))
        nmodes = float((Wn * ws).sum() / w.sum())        # = 3 * n_atoms
        fcen = float((Wn * ws * freq).sum() / (Wn * ws).sum())
        site[s] = {
            "element": elem[s], "n_atoms": nat[s], "mass": masses[s],
            "n_modes_check": nmodes, "freq_centroid_THz": fcen,
            "gamma_mean_Cv": g_mean, "gamma_rms_Cv": g_rms,
            "gamma_inplane_rms_Cv": gin_rms, "gamma_zz_rms_Cv": gzz_rms,
            "linewidth_mean_Cv_THz": G_mean,
            "kappa_share_xx": float(share[0]), "kappa_share_zz": float(share[2]),
            "kappa_xx_RTA_W_mK": float(share[0] * kappa_rta[0]),
            "kappa_zz_RTA_W_mK": float(share[2] * kappa_rta[2]),
            "kappa_xx_per_atom": float(share[0] * kappa_rta[0] / nat[s]),
            "kappa_zz_per_atom": float(share[2] * kappa_rta[2] / nat[s]),
        }
        if abs(nmodes - 3 * nat[s]) > 1e-3 * 3 * nat[s]:
            print("[WARN] site %s mode count %.4f != %d" % (s, nmodes, 3 * nat[s]))

    # ---------------- frequency-resolved table
    fmax = float(freq.max())
    edges = np.arange(0.0, fmax + 0.1, 0.1)
    idx = np.clip(np.digitize(freq, edges) - 1, 0, len(edges) - 2)
    spec = []
    for b in range(len(edges) - 1):
        m = idx == b
        row = {"f_lo_THz": round(float(edges[b]), 3),
               "f_hi_THz": round(float(edges[b + 1]), 3)}
        for s_i, s in enumerate(SITES):
            ws = wsite[:, :, s_i]
            row["dos_" + s] = float((Wn * ws * m).sum() / w.sum())
            row["kxx_" + s] = float((mk[:, :, 0] * ws * m).sum() / w.sum())
            row["kzz_" + s] = float((mk[:, :, 2] * ws * m).sum() / w.sum())
        spec.append(row)

    # ---------------- bond-resolved force constants
    fc2 = ph3.fc2
    fc3 = ph3.fc3
    p2s = prim.p2s_map
    s2p = prim.s2p_map
    p2p = prim.p2p_map
    lab_sc = [labs[p2p[s2p[i]]] for i in range(len(sc))]
    fr = sc.scaled_positions
    cell = sc.cell
    compact2 = fc2.shape[0] != fc2.shape[1]
    compact3 = fc3.shape[0] != fc3.shape[1]
    bonds = []
    onsite = {}
    for p, i in enumerate(p2s):
        li = labs[p]
        i2 = p if compact2 else i
        i3 = p if compact3 else i
        if li in ("A", "B"):
            onsite.setdefault(li, []).append({
                "Phi2_zz_eV_A2": float(fc2[i2, i][2, 2]),
                "Phi3_zzz_eV_A3": float(fc3[i3, i, i][2, 2, 2])})
        for j in range(len(sc)):
            if j == i:
                continue
            d = fr[j] - fr[i]
            d -= np.round(d)
            v = d @ cell
            r = float(np.linalg.norm(v))
            lj = lab_sc[j]
            keep = (li in ("A", "B") and lj.startswith("Te") and r < RCUT) or \
                   (li == "Te1" and lj == "Te1" and abs(v[2]) > 1.0 and r < RCUT)
            if not keep:
                continue
            e = v / r
            K2 = -float(e @ fc2[i2, j] @ e)
            K3 = -float(np.einsum("abc,a,b,c->", fc3[i3, j, j], e, e, e))
            bonds.append({"i": li, "j": lj, "r": r, "K2": K2, "K3": K3})
    classes = {}
    for b in bonds:
        key = (b["i"], b["j"], round(b["r"], 2))
        classes.setdefault(key, []).append(b)
    btab = []
    for (li, lj, r), bs in sorted(classes.items(), key=lambda x: (x[0][0], x[0][2])):
        K2 = float(np.mean([b["K2"] for b in bs]))
        K3 = float(np.mean([b["K3"] for b in bs]))
        btab.append({"bond": "%s-%s" % (li, lj), "r_A": float(np.mean([b["r"] for b in bs])),
                     "n": len(bs), "K2_eV_A2": K2, "K3_eV_A3": K3,
                     "minus_K3_over_K2_per_A": (-K3 / K2) if abs(K2) > 1e-8 else None,
                     "K2_spread": float(np.ptp([b["K2"] for b in bs])),
                     "K3_spread": float(np.ptp([b["K3"] for b in bs]))})

    def nn(name):
        """Nearest bond class of a given type (cation-Te nearest neighbours)."""
        rows = [r for r in btab if r["bond"] == name]
        return min(rows, key=lambda r: r["r_A"]) if rows else None
    key_bonds = {k: nn(k) for k in ("B-Te1", "B-Te2", "A-Te2", "A-Te3", "Te1-Te1")}

    # ---------------- verdict
    def ratio(a, b):
        return a / b if b else None
    rg = ratio(site["B"]["gamma_rms_Cv"], site["A"]["gamma_rms_Cv"])
    rG = ratio(site["B"]["linewidth_mean_Cv_THz"], site["A"]["linewidth_mean_Cv_THz"])

    def anh(k):
        r = key_bonds.get(k)
        return abs(r["minus_K3_over_K2_per_A"]) if r and r["minus_K3_over_K2_per_A"] is not None else None
    a_bt1, a_bt2 = anh("B-Te1"), anh("B-Te2")
    a_a = max([x for x in (anh("A-Te2"), anh("A-Te3")) if x is not None], default=None)
    lobe = ratio(a_bt2, a_bt1) if (a_bt2 and a_bt1) else None
    b_over_a_bond = ratio(a_bt2, a_a) if (a_bt2 and a_a) else None
    # Primary site metric = Cv-weighted anharmonic linewidth; the bond cubic
    # constants decide where the anharmonicity sits.  The site-projected
    # Grueneisen parameter is reported but not used: in the known-answer test
    # (one bond class made 4x more anharmonic) it stayed within 2 % between
    # sites, because it is the response of delocalised modes to a uniform strain.
    lobe_ok = (lobe is not None and lobe >= BOND_RATIO
               and b_over_a_bond is not None and b_over_a_bond >= BOND_RATIO)
    if rG is None:
        verdict, code = "无法判读（缺 A 或 B 位）", "na"
    elif rG >= SITE_RATIO:
        if lobe_ok:
            verdict, code = ("H1：B 位（表达）散射更强，且三阶键常数集中在孤对瓣一侧的 B–Te2 长键", "H1")
        else:
            verdict, code = ("B 位散射更强，但三阶键常数不集中在 B–Te2 长键（孤对一侧）：不能归到孤对", "B_not_lobe")
    elif rG <= EQUAL_HI:
        verdict, code = "H2：A 位（不表达）的散射不弱于 B 位", "H2"
    else:
        verdict, code = "相当（⟨Γ⟩ 的 B/A 比在 1.00–1.10 之间）", "mixed"

    out = {
        "material": args.mat, "temperature_K": T, "solver_file": "LBTE" if lbte else "RTA",
        "mesh": mesh, "n_irreducible_q": int(nq),
        "kappa_W_mK": {"xx": float(kappa[0]), "yy": float(kappa[1]), "zz": float(kappa[2])},
        "kappa_RTA_W_mK": {"xx": float(kappa_rta[0]), "zz": float(kappa_rta[2])},
        "chosen_cut3_A": found.get("chosen_cut"),
        "nac_used": bool(args.born),
        "freq_check_max_dev_THz": dmax,
        "sites": site, "bonds": btab, "key_bonds": key_bonds, "onsite": onsite,
        "ratios": {"gamma_rms_B_over_A": rg, "linewidth_B_over_A": rG,
                   "bond_BTe2_over_BTe1": lobe, "bond_BTe2_over_A": b_over_a_bond},
        "verdict": verdict, "verdict_code": code,
        "rules": {"SITE_RATIO": SITE_RATIO, "EQUAL_HI": EQUAL_HI,
                  "BOND_RATIO": BOND_RATIO, "FMIN_THz": FMIN,
                  "weights": "Cv x q-weight x site eigenvector weight"},
        "files": {k: ({"path": v, "sha256_16": sha16(v)} if v else None)
                  for k, v in files.items()},
        "generated": datetime.now().isoformat(timespec="seconds"),
    }
    return out, spec


# ----------------------------------------------------------------- output
def fmt(x, p=3):
    return "—" if x is None else ("%.*f" % (p, x))


def write_outputs(res, spec, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    m = res["material"]
    (outdir / ("%s_kl_site.json" % m)).write_text(
        json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    with open(outdir / ("%s_kl_site_spectrum.csv" % m), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(spec[0].keys()))
        wr.writeheader()
        wr.writerows(spec)
    with open(outdir / ("%s_kl_bonds.csv" % m), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(res["bonds"][0].keys()))
        wr.writeheader()
        wr.writerows(res["bonds"])
    L = []
    L.append("# %s：位点与键分辨的非谐性（L5）\n" % m)
    L.append("由 `analyze_kl_site.py` 生成（%s），数字不要手改。\n" % res["generated"])
    k = res["kappa_W_mK"]
    L.append("- 温度 %.0f K；q 网格 %s（%d 个不可约点）；文件类型 %s；选中三阶截断 %s Å；NAC %s"
             % (res["temperature_K"], res["mesh"], res["n_irreducible_q"],
                res["solver_file"], fmt(res["chosen_cut3_A"], 2),
                "是" if res["nac_used"] else "否"))
    L.append("- κ_L：xx = %.4f，zz = %.4f W/m·K（RTA：%.4f，%.4f）"
             % (k["xx"], k["zz"], res["kappa_RTA_W_mK"]["xx"], res["kappa_RTA_W_mK"]["zz"]))
    L.append("- 频率核对：fc2 与 κ 文件的最大偏差 %.1e THz\n" % res["freq_check_max_dev_THz"])
    L.append("| 位点 | 元素 | 原子数 | 质量 | 频率重心 (THz) | ⟨γ⟩ | γ_rms | γ_rms 面内 | γ_rms zz | ⟨Γ⟩ (THz) | κ_xx 份额 | κ_zz 份额 | κ_xx/原子 | κ_zz/原子 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in SITES:
        d = res["sites"][s]
        L.append("| %s | %s | %d | %.2f | %.3f | %.3f | %.3f | %.3f | %.3f | %.4f | %.3f | %.3f | %.4f | %.4f |"
                 % (s, d["element"], d["n_atoms"], d["mass"], d["freq_centroid_THz"],
                    d["gamma_mean_Cv"], d["gamma_rms_Cv"], d["gamma_inplane_rms_Cv"],
                    d["gamma_zz_rms_Cv"], d["linewidth_mean_Cv_THz"],
                    d["kappa_share_xx"], d["kappa_share_zz"],
                    d["kappa_xx_per_atom"], d["kappa_zz_per_atom"]))
    L.append("\n平均权重 = 热容 × q 点权重 × 该位点的本征矢权重；γ 与 Γ 不计 f < %.1f THz 的模式。\n" % FMIN)
    L.append("| 键 | r (Å) | 个数 | K2 (eV/Å²) | K3 (eV/Å³) | −K3/K2 (1/Å) |")
    L.append("|---|---|---|---|---|---|")
    for name, r in res["key_bonds"].items():
        if r:
            L.append("| %s | %.3f | %d | %.3f | %.3f | %s |"
                     % (name, r["r_A"], r["n"], r["K2_eV_A2"], r["K3_eV_A3"],
                        fmt(r["minus_K3_over_K2_per_A"])))
    L.append("\n全部键类见 `%s_kl_bonds.csv`。\n" % m)
    rt = res["ratios"]
    L.append("- B/A：⟨Γ⟩ 比 %s，γ_rms 比 %s（参考）；−K3/K2 之比：B–Te2 / B–Te1 = %s，B–Te2 / A 位最大 = %s"
             % (fmt(rt["linewidth_B_over_A"]), fmt(rt["gamma_rms_B_over_A"]),
                fmt(rt["bond_BTe2_over_BTe1"]), fmt(rt["bond_BTe2_over_A"])))
    L.append("- **判读：%s**" % res["verdict"])
    L.append("- 判读规则（事先定，见任务单 L5）：⟨Γ⟩ 的 B/A 比 ≥ %.2f 为 B 位散射更强；同时 B–Te2 的 |K3/K2| 是 B–Te1 和 A 位各键的 ≥ %.2f 倍，才算 H1；⟨Γ⟩ 比 ≤ %.2f 为 H2；其余为相当。γ_rms 只作参考，不参与判读（已知答案测试中它对局域非谐不敏感）。"
             % (SITE_RATIO, BOND_RATIO, EQUAL_HI))
    L.append("\n输入文件（sha256 前 16 位）：\n")
    for kk, v in res["files"].items():
        if v:
            L.append("- %s：`%s`（%s）" % (kk, v["path"], v["sha256_16"]))
    (outdir / ("%s_kl_site.md" % m)).write_text("\n".join(L) + "\n", encoding="utf-8")
    print("[OK] %s -> %s" % (m, outdir))


def combine(paths, outdir):
    rows = [json.loads(Path(p).read_text(encoding="utf-8")) for p in paths]
    outdir.mkdir(parents=True, exist_ok=True)
    L = ["# L5 汇总：四个化合物的位点非谐性\n",
         "由 `analyze_kl_site.py --combine` 生成（%s）。\n" % datetime.now().isoformat(timespec="seconds"),
         "| 化合物 | κ_xx | κ_zz | ⟨Γ⟩ B/A | γ_rms B/A（参考） | κ_xx/原子 B/A | K3/K2 比：B–Te2/B–Te1 | K3/K2 比：B–Te2/A 位 | 判读 |",
         "|---|---|---|---|---|---|---|---|---|"]
    codes = []
    flat = []
    eqm = []
    for p, r in zip(paths, rows):
        e = Path(p).with_name("%s_kl_equal_mass.json" % r["material"])
        eqm.append(json.loads(e.read_text(encoding="utf-8")) if e.is_file() else None)
    for r in rows:
        s = r["sites"]
        kpa = (s["B"]["kappa_xx_per_atom"] / s["A"]["kappa_xx_per_atom"]
               if s["A"]["kappa_xx_per_atom"] else None)
        rt = r["ratios"]
        L.append("| %s | %.3f | %.3f | %s | %s | %s | %s | %s | %s |"
                 % (r["material"], r["kappa_W_mK"]["xx"], r["kappa_W_mK"]["zz"],
                    fmt(rt["linewidth_B_over_A"]), fmt(rt["gamma_rms_B_over_A"]),
                    fmt(kpa), fmt(rt["bond_BTe2_over_BTe1"]), fmt(rt["bond_BTe2_over_A"]),
                    r["verdict_code"]))
        codes.append(r["verdict_code"])
        flat.append({"material": r["material"], "kappa_xx": r["kappa_W_mK"]["xx"],
                     "kappa_zz": r["kappa_W_mK"]["zz"],
                     "gamma_rms_B_over_A": rt["gamma_rms_B_over_A"],
                     "linewidth_B_over_A": rt["linewidth_B_over_A"],
                     "kappa_xx_per_atom_B_over_A": kpa,
                     "bond_BTe2_over_BTe1": rt["bond_BTe2_over_BTe1"],
                     "bond_BTe2_over_A": rt["bond_BTe2_over_A"],
                     "verdict_code": r["verdict_code"]})
    n = len(codes)
    top = max(set(codes), key=codes.count) if codes else None
    L.append("")
    if top is not None and codes.count(top) >= max(3, n - 1) and top in ("H1", "H2"):
        L.append("**整体：%d 个化合物中 %d 个为 %s，可以作为全文结论。**" % (n, codes.count(top), top))
    else:
        L.append("**整体：各化合物判读不一致（%s），不能写成统一结论，逐个化合物汇报。**"
                 % ", ".join("%s=%s" % (r["material"], c) for r, c in zip(rows, codes)))
    L += ["", "等质量对照（`kl_equal_mass.py`，2026-12-28 加，不参与判读；同一套力常数，只把 A、B 阳离子的质量改成相同）：", "",
          "| 化合物 | 真实质量 ⟨Γ⟩ B/A | 等质量 ⟨Γ⟩ B/A（三种取法的范围） | 自检 |", "|---|---|---|---|"]
    for r, e in zip(rows, eqm):
        L.append("| %s | %s | %s | %s |" % (
            r["material"], fmt(r["ratios"]["linewidth_B_over_A"]),
            "%.3f–%.3f" % tuple(e["equal_mass_ratio_range"]) if e else "未做",
            "—" if not e else "一致" if e["natural_ratio_match"] else "不一致，不能用"))
    (outdir / "L5_汇总.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    with open(outdir / "L5_汇总.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(flat[0].keys()))
        wr.writeheader()
        wr.writerows(flat)
    print("[OK] combined %d -> %s" % (n, outdir))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mat")
    ap.add_argument("--s5", help="kl-dft-cpu step5_fc directory")
    ap.add_argument("--s6", help="kl-dft-cpu step6_kappa directory")
    ap.add_argument("--disp-yaml")
    ap.add_argument("--fc2")
    ap.add_argument("--fc3")
    ap.add_argument("--kappa")
    ap.add_argument("--born", default=None)
    ap.add_argument("--no-nac", action="store_true")
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--combine", nargs="+")
    args = ap.parse_args()
    out = Path(args.out)
    if args.combine:
        combine(args.combine, out)
        return
    if not args.mat:
        ap.error("--mat is required")
    if args.no_nac:
        args.born = None
    res, spec = analyse(args)
    write_outputs(res, spec, out)


if __name__ == "__main__":
    main()
