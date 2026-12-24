#!/usr/bin/env python3
"""Where is the imaginary phonon of an S5 fit, and is it real? (L5, 2026-12-24)

Run where the S5 output is (the 3090, mace-gpu env, phonopy 2.x), from the material's AutoZT project:

  python diag_imag_mode.py --poscar <9-atom unit cell used by S4/S5> --dim 4 4 1 \
      --fc2 step5_fc/phono3py/cut3_*/fc2.hdf5 \
      --born-vasprun step3_nac/vasprun.xml \
      --out diag_imag.json --write-frozen frozen_check

For every fc2 file and four variants (raw / phonopy ASR symmetrization, each without / with NAC) it reports:
  - the lowest frequency on a Gamma-centred 24x24x6 mesh and along G-M-K-G-A-L-H-A, with its q and branch;
  - how many modes lie below -0.10 THz, and how far from Gamma they reach;
  - the lowest frequency on the q points commensurate with the supercell (there the fc2 is exact; a mode that
    is imaginary only off this set is an interpolation effect);
  - the three lowest frequencies at Gamma (acoustic sum rule check) and the ASR drift of the fc2;
  - for the lowest mode, the eigenvector weight on each atom.
With --write-frozen it also writes supercell POSCARs displaced along the lowest commensurate imaginary mode
(largest atomic displacement 0.02 / 0.04 / 0.06 A) for a direct DFT energy check, with the energy change the
fc2 predicts for each (negative = the fit says the structure lowers its energy). Same INCAR as the S4 frames:
DFT E(u) - E(disp-00000) below zero confirms a real instability; above zero means the fit is wrong.
"""
import argparse
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import h5py
import numpy as np
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp, write_vasp

THR = -0.10                     # THz, the S5 imaginary threshold (IMAG_THR)
NAC_FACTOR = 14.399652          # Hartree * Bohr in eV A: phonopy's NAC unit factor for VASP
PATH = [("G", (0, 0, 0)), ("M", (0.5, 0, 0)), ("K", (1 / 3, 1 / 3, 0)), ("G", (0, 0, 0)),
        ("A", (0, 0, 0.5)), ("L", (0.5, 0, 0.5)), ("H", (1 / 3, 1 / 3, 0.5)), ("A", (0, 0, 0.5))]
MESH = (24, 24, 6)


def read_fc2(path):
    """phonopy writes the dataset as force_constants; AutoZT's S5 export calls it fc2."""
    with h5py.File(path, "r") as f:
        for key in ("force_constants", "fc2"):
            if key in f:
                return np.array(f[key])
        sys.exit("[ERROR] %s has neither force_constants nor fc2 (keys: %s)" % (path, list(f.keys())))


def born_from_vasprun(path, unitcell):
    """epsilon and born_charges from a LEPSILON vasprun.xml; atoms must be in the unit cell's order."""
    root = ET.parse(path).getroot()
    eps = None
    for va in root.iter("varray"):
        if va.get("name") == "epsilon":
            eps = np.array([[float(x) for x in v.text.split()] for v in va.findall("v")])
    born = []
    for arr in root.iter("array"):
        if arr.get("name") == "born_charges":
            for s in arr.findall("set"):
                born.append([[float(x) for x in v.text.split()] for v in s.findall("v")])
    syms = []
    for arr in root.iter("array"):
        if arr.get("name") == "atoms":
            syms = [rc.findall("c")[0].text.strip() for rc in arr.find("set").findall("rc")]
    if eps is None or not born:
        sys.exit("[ERROR] %s has no epsilon / born_charges (not a LEPSILON run?)" % path)
    born = np.array(born)
    if syms and syms != list(unitcell.symbols):
        sys.exit("[ERROR] atom order differs: vasprun %s vs POSCAR %s" % (syms, list(unitcell.symbols)))
    if len(born) != len(unitcell.symbols):
        sys.exit("[ERROR] %d Born tensors for %d atoms" % (len(born), len(unitcell.symbols)))
    drift = born.sum(axis=0) / len(born)
    born = born - drift                                       # enforce the charge-neutrality sum rule
    return dict(born=born, dielectric=eps, factor=NAC_FACTOR), float(np.abs(drift).max())


def path_points(n=60):
    qs, lab = [], []
    for (a, qa), (b, qb) in zip(PATH, PATH[1:]):
        for t in np.linspace(0, 1, n, endpoint=False):
            qs.append(np.array(qa) + t * (np.array(qb) - np.array(qa)))
            lab.append(f"{a}-{b}")
    qs.append(np.array(PATH[-1][1], dtype=float))
    lab.append(PATH[-1][0])
    return np.array(qs), lab


def commensurate(dim):
    return np.array([(i / dim[0], j / dim[1], k / dim[2])
                     for i in range(dim[0]) for j in range(dim[1]) for k in range(dim[2])])


def solve(ph, qs):
    ph.run_qpoints(qs, with_eigenvectors=True)
    return np.array(ph.qpoints.frequencies), np.array(ph.qpoints.eigenvectors)


def q_dist(q, cell):
    """|q| in 1/A (q folded to [-0.5, 0.5))."""
    qf = np.array(q) - np.round(q)
    rec = np.linalg.inv(cell).T
    return float(np.linalg.norm(qf @ rec.T))


def weights(ev, n):
    w = (np.abs(ev.reshape(n, 3)) ** 2).sum(axis=1)
    return w / w.sum()


def analyse(ph, unit, tag):
    n = len(unit.symbols)
    cell = unit.cell
    # mesh
    ph.run_mesh(MESH, is_gamma_center=True, with_eigenvectors=True, is_mesh_symmetry=False)
    mq, mf, me = np.array(ph.mesh.qpoints), np.array(ph.mesh.frequencies), np.array(ph.mesh.eigenvectors)
    iq, ib = np.unravel_index(np.argmin(mf), mf.shape)
    bad = np.argwhere(mf < THR)
    reach = max((q_dist(mq[i], cell) for i, _ in bad), default=0.0)
    gmax = q_dist((0.5, 0, 0), cell)
    # path
    pq, plab = path_points()
    pf, _ = solve(ph, pq)
    jp, jb = np.unravel_index(np.argmin(pf), pf.shape)
    # commensurate
    cq = commensurate(DIM)
    cf, ce = solve(ph, cq)
    kc, kb = np.unravel_index(np.argmin(cf), cf.shape)
    # Gamma
    gf, _ = solve(ph, np.zeros((1, 3)))
    w = weights(me[iq][:, ib], n)
    order = np.argsort(-w)
    res = dict(
        variant=tag,
        mesh_min_THz=float(mf[iq, ib]), mesh_min_q=[round(float(x), 4) for x in mq[iq]], mesh_min_branch=int(ib) + 1,
        n_modes_below_thr=int(len(bad)), frac_modes_below_thr=float(len(bad) / mf.size),
        branches_below_thr=sorted({int(b) + 1 for _, b in bad}),
        reach_of_imag_from_Gamma_over_GM=round(reach / gmax, 3),
        path_min_THz=float(pf[jp, jb]), path_min_segment=plab[jp], path_min_q=[round(float(x), 4) for x in pq[jp]],
        path_min_branch=int(jb) + 1,
        commensurate_min_THz=float(cf[kc, kb]), commensurate_min_q=[round(float(x), 4) for x in cq[kc]],
        commensurate_min_branch=int(kb) + 1,
        gamma_lowest_THz=[round(float(x), 4) for x in np.sort(gf[0])[:4]],
        lowest_mode_atom_weights=[dict(atom=f"{unit.symbols[i]}{i + 1}", z_frac=round(float(unit.scaled_positions[i][2]), 4),
                                       weight=round(float(w[i]), 3)) for i in order],
    )
    return res, (cq[kc], ce[kc][:, kb], cf[kc, kb])


def asr_drift(fc):
    return float(np.abs(fc.sum(axis=1)).max())


def harmonic_energy_meV(ph, disp):
    """E = 1/2 u.Phi.u of the supercell fc2 (no NAC: the supercell fc2 is exact at commensurate q)."""
    fc = np.array(ph.force_constants)
    if fc.shape[0] != fc.shape[1]:
        from phonopy.harmonic.force_constants import compact_fc_to_full_fc
        fc = compact_fc_to_full_fc(ph.primitive, fc)
    return 1000 * 0.5 * float(np.einsum("ia,ijab,jb->", disp, fc, disp))


def write_frozen(ph, unit, q, ev, outdir):
    """Real displacement pattern of mode (q, ev) in the supercell, scaled to max |u| = 0.02/0.04/0.06 A.
    Returns the files and the fc2's harmonic energy for each amplitude (what DFT should give if the fit is right)."""
    sc = ph.supercell
    s2p = ph.primitive.s2p_map
    p2p = ph.primitive.p2p_map
    masses = np.array(sc.masses)
    pos = sc.scaled_positions @ np.diag(DIM)         # supercell fractional -> unit-cell lattice coordinates
    u = []
    for i in range(len(sc.symbols)):
        j = p2p[s2p[i]]
        phase = np.exp(2j * np.pi * np.dot(q, pos[i]))
        u.append(np.real(ev.reshape(-1, 3)[j] * phase) / np.sqrt(masses[i]))
    u = np.array(u)
    if np.abs(u).max() < 1e-12:                       # the pattern is purely imaginary: take Im
        u = np.array([np.imag(ev.reshape(-1, 3)[p2p[s2p[i]]] * np.exp(2j * np.pi * np.dot(q, pos[i])))
                      / np.sqrt(masses[i]) for i in range(len(sc.symbols))])
    u /= np.linalg.norm(u, axis=1).max()
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_vasp(str(out / "POSCAR_000"), sc)
    pred = []
    for amp in (0.02, 0.04, 0.06):
        c = sc.copy()
        c.positions = sc.positions + amp * u
        name = f"POSCAR_{int(round(amp * 1000)):03d}"
        write_vasp(str(out / name), c)
        pred.append(dict(file=str(out / name), max_disp_A=amp, E_harmonic_meV=round(harmonic_energy_meV(ph, amp * u), 3)))
    return dict(reference=str(out / "POSCAR_000"), displaced=pred)


def main():
    global DIM
    ap = argparse.ArgumentParser()
    ap.add_argument("--poscar", required=True)
    ap.add_argument("--dim", type=int, nargs=3, required=True)
    ap.add_argument("--fc2", nargs="+", required=True)
    ap.add_argument("--born-vasprun")
    ap.add_argument("--out", default="diag_imag.json")
    ap.add_argument("--write-frozen")
    a = ap.parse_args()
    DIM = a.dim
    unit = read_vasp(a.poscar)
    nac, born_drift = (born_from_vasprun(a.born_vasprun, unit) if a.born_vasprun else (None, None))
    report = dict(poscar=a.poscar, dim=DIM, mesh=MESH, thr_THz=THR, born_charge_drift_removed=born_drift, fc2={})
    ref = None
    frozen_src = None
    for f in sorted(a.fc2):
        fc = read_fc2(f)
        entry = dict(shape=list(fc.shape), asr_drift_eV_A2=asr_drift(fc))
        if ref is None:
            ref = fc
        elif fc.shape == ref.shape:
            entry["max_abs_diff_vs_first"] = float(np.abs(fc - ref).max())
        variants = []
        for sym in (False, True):
            for use_nac in ((False, True) if nac else (False,)):
                ph = Phonopy(unit, supercell_matrix=np.diag(DIM), primitive_matrix=None)
                ph.force_constants = fc.copy()
                if sym:
                    ph.symmetrize_force_constants()
                if use_nac:
                    ph.nac_params = nac
                tag = ("sym" if sym else "raw") + ("+nac" if use_nac else "")
                res, low = analyse(ph, unit, tag)
                variants.append(res)
                if frozen_src is None and tag == "raw":
                    frozen_src = (ph, low)
                print(f"{Path(f).parent.name:>12} {tag:<8} mesh min {res['mesh_min_THz']:+.3f} THz at q={res['mesh_min_q']}"
                      f" br {res['mesh_min_branch']} | modes<{THR}: {res['n_modes_below_thr']}"
                      f" ({100 * res['frac_modes_below_thr']:.2f} %), reach {res['reach_of_imag_from_Gamma_over_GM']} of G-M"
                      f" | commensurate min {res['commensurate_min_THz']:+.3f} at {res['commensurate_min_q']}"
                      f" | path min {res['path_min_THz']:+.3f} on {res['path_min_segment']}"
                      f" | Gamma {res['gamma_lowest_THz'][:3]}")
                top = ", ".join(f"{d['atom']}(z={d['z_frac']}) {d['weight']}" for d in res["lowest_mode_atom_weights"][:4])
                print(f"{'':>12} {'':<8} lowest mode weights: {top}")
        entry["variants"] = variants
        report["fc2"][f] = entry
        print(f"{Path(f).parent.name:>12} ASR drift {entry['asr_drift_eV_A2']:.2e} eV/A^2"
              + (f", max |fc - first fc| {entry['max_abs_diff_vs_first']:.2e}" if "max_abs_diff_vs_first" in entry else ""))
    if a.write_frozen and frozen_src:
        ph, (q, ev, freq) = frozen_src
        if freq < THR and np.abs(q).max() > 0:
            report["frozen_check"] = dict(q=[float(x) for x in q], freq_THz=float(freq),
                                          **write_frozen(ph, unit, q, ev, a.write_frozen))
            print("frozen-phonon POSCARs and fc2 energies:", report["frozen_check"]["displaced"])
        elif freq < THR:
            report["frozen_check"] = dict(q=[0, 0, 0], freq_THz=float(freq),
                                          **write_frozen(ph, unit, np.zeros(3), ev, a.write_frozen))
            print("frozen-phonon POSCARs (Gamma) and fc2 energies:", report["frozen_check"]["displaced"])
        else:
            mesh_min = min(v["mesh_min_THz"] for v in report["fc2"][sorted(a.fc2)[0]]["variants"])
            report["frozen_check"] = ("no commensurate mode below the threshold: imaginary only between supercell q points"
                                      if mesh_min < THR else "no mode below the threshold")
            print(report["frozen_check"])
    Path(a.out).write_text(json.dumps(report, indent=1, ensure_ascii=False))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
