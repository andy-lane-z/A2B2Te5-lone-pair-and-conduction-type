#!/usr/bin/env python3
"""L4-2 input generator: rerun AMSET on the dense PBE+SOC mesh (task sheet section 9).

Why: the AMSET results in 05_SOC_AMSET补算 were interpolated from a Gamma 12x12x2
PBE+SOC calculation, which samples only the kz = 0 and kz = 1/2 planes.  The dense
28x28x7 (Sb) / 28x28x6 (Bi) PBE+SOC calculation in A2B2Te5_SOC_dense puts the band
edges at kz = 1/7 - 3/7.  The two calculations use the same INCAR (apart from
LCHARG), POTCAR and POSCAR, so the k mesh is the only difference.  This script
checks that, then writes:

  输入_L4-2_AMSET致密网格/
    manifest.json                       hashes, meshes, cluster paths, run list
    submit_vasp.sh / submit_amset_wave.sh / submit_amset_run.sh   (ASCII templates)
    <m>/dft_coarse/{INCAR,KPOINTS,POSCAR}   the original 12x12x2 base (for R0)
    <m>/dft_dense/{INCAR,KPOINTS,POSCAR}    the dense base (only if its WAVECAR is gone)
    <m>/R0_coarse/settings.yaml          original settings.yaml, byte copy
    <m>/dense_if1/settings.yaml          original settings, interpolation_factor 1 (main dense run)
    <m>/dense_if2/settings.yaml          same, interpolation_factor 2 (only if if1 is not converged)
    Pb2Bi2Te5/conv_if2/settings.yaml     convergence partner of dense_if1, +-1e20 cm-3, 300 K
    {Sn2Sb2Te5,Pb2Bi2Te5}/epsinf_half_if1/settings.yaml   optional: eps_inf x 0.5

Every settings.yaml is the original with only the listed keys changed; the script
re-reads each file it writes and asserts that.  POTCAR is not copied: use the one in
the dense run directory (its sha256 equals the one recorded for the 12x12x2 run).

Usage:  python 14_论点证据链与本地补算清单_20261219/脚本/make_amset_dense.py [repo_root]
"""
import hashlib
import json
import shutil
import sys
from pathlib import Path

import yaml

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
HERE = ROOT / "14_论点证据链与本地补算清单_20261219"
OUT = HERE / "输入_L4-2_AMSET致密网格"
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
CLUSTER_DENSE = "/public/home/wangchao/ke_soc_dense_20261008/{m}/ke-dft-cpu/step3_uniform"

CONV_MAT = "Pb2Bi2Te5"                 # largest AMSET / BoltzTraP2 mismatch (electron S 58 vs 101)
EPS_MATS = ["Sn2Sb2Te5", "Pb2Bi2Te5"]  # optional eps_inf sensitivity
SHORT = {"doping": [1.0e20, -1.0e20], "temperatures": [300]}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def incar_dict(p):
    d = {}
    for line in Path(p).read_text().splitlines():
        line = line.split("#")[0].split("!")[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            d[k.strip().upper()] = v.strip()
    return d


def poscar_block(p):
    lines = Path(p).read_text().splitlines()
    n = sum(int(x) for x in lines[6].split())
    return [l.split()[:3] for l in lines[1:5]] + [lines[5].split(), lines[6].split()] + \
           [l.split()[:3] for l in lines[8:8 + n]]


def mesh(p):
    lines = Path(p).read_text().splitlines()
    assert lines[2].strip().lower().startswith("g"), (p, lines[2])
    return [int(x) for x in lines[3].split()[:3]]


def num(x):
    """settings.yaml writes some numbers as e.g. -1e-05; PyYAML (YAML 1.1) reads those as
    strings, AMSET's loader (ruamel, YAML 1.2) as floats.  Compare and scale as floats."""
    return float(x) if isinstance(x, str) else x


def numeric(v):
    return [numeric(x) for x in v] if isinstance(v, list) else num(v)


def replace_block(text, key, value):
    """Replace one top-level key of settings.yaml in place; every other line is kept verbatim."""
    lines = text.splitlines(keepends=True)
    i = [n for n, l in enumerate(lines) if l.startswith(key + ":")]
    assert len(i) == 1, key
    j = i[0] + 1
    while j < len(lines) and (lines[j].startswith((" ", "-")) or not lines[j].strip()):
        j += 1
    snippet = yaml.safe_dump({key: value}, sort_keys=False, default_flow_style=False)
    return "".join(lines[:i[0]]) + snippet + "".join(lines[j:])


def write_settings(path, base_text, changes):
    base = yaml.safe_load(base_text)
    text = base_text
    for k, v in changes.items():
        text = replace_block(text, k, v)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    back = yaml.safe_load(path.read_text())
    assert set(back) == set(base), path
    for k in base:
        if k in changes:
            assert numeric(back[k]) == numeric(changes[k]), (path, k)
        else:
            assert back[k] == base[k], (path, k)
    # unchanged keys must be byte-identical lines
    kept = [l for l in base_text.splitlines() if l.startswith(tuple(f"{k}:" for k in base if k not in changes))]
    assert all(l in text.splitlines() for l in kept), path
    return sorted(changes)


TEMPLATE_HEAD = """#!/bin/bash
#SBATCH --partition=cpu192
#SBATCH --job-name={job}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --output=queue.out
#SBATCH --error=queue.err
#SBATCH --qos=regular
# L4-2 template. Same cluster settings as 05_SOC_AMSET补算/<m>/04_AMSET输运/submit.sh.
# Submit from an ASCII-only path. Replace {job} with e.g. Pb2Bi2Te5-L42-dense_if1.
cd $SLURM_SUBMIT_DIR
"""
# AMSET 0.5.1 only. The env name amset_clean was AMSET 0.4.19 (deleted on jzzn 2026-09-30); 0.4.19 lacks the
# v0.5.0 fix of wavefunction overlaps across the zone boundary. `amset --version` is not a command in 0.5.1,
# so the version is read from the package and the job stops if it is not 0.5.1.
AMSET_ENV = """source /public/home/wangchao/miniconda3/etc/profile.d/conda.sh
conda activate amset051
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
AMSET_V=$(python -c "import amset; print(amset.__version__)")
echo "[amset] env=$CONDA_DEFAULT_ENV which=$(which amset) version=$AMSET_V"
if [ "$AMSET_V" != "0.5.1" ]; then echo "[amset] need AMSET 0.5.1, got '$AMSET_V'; stop"; exit 3; fi
"""
# AutoZT runtime fixes for AMSET (user 2026-12-21: "use the latest fixed code"). Both plugins are taken
# unchanged from AutoZT (andy-lane-z/AutoZT, commit 8a33159, skill/ke-dft-cpu/step8.4_amset2d/) and checked
# by sha256 in the job. They patch AMSET at run time, not its source:
#   amset_desym_fix.py  V115 phase of desymmetrized plane-wave coefficients; V200 SOC branch: quaternion SU(2)
#                       and spinor time reversal (i*sigma_y*K). Plain AMSET 0.4.19 and 0.5.1 rebuild most
#                       SOC wavefunctions wrongly from the irreducible wedge (AutoZT GaAs SOC check: 90-95 %
#                       of k points), which enters every overlap-weighted rate (ADP, IMP, POP).
#                       NOT triggered here (found 2026-12-22 on Pb2Bi2Te5 R0): every DFT base of this project,
#                       the archived 05_ run included, uses ISYM = -1, so wavefunction.h5 already holds the full
#                       Gamma grid (288 = 12x12x2 k points) and WavefunctionOverlapCalculator.from_coefficients
#                       returns before desymmetrize_coefficients (same early return in 0.4.19 and 0.5.1). The
#                       plugin is still loaded; the job records which case it was in desym_check.txt.
#   amset_fermi_fix.py  V132 bisection fallback when AMSET's Fermi-level search fails, no silent 100 % tolerance.
# AZ_IR_FIX stays off, as in AutoZT's factory setting (V130: with tensor deformation potentials the ADP kernel is
# not covariant, so the faster irreducible mesh changes ADP by a few per cent).
AUTOZT_COMMIT = "8a33159"
AUTOZT_PLUGIN_PATH = "skill/ke-dft-cpu/step8.4_amset2d"
PLUGINS = {"amset_fermi_fix.py": "eecc78ee808de5b05ef8febfb1579e918bdacbe828e0a050d8f52933889bb008",
           "amset_desym_fix.py": "5be43ba658d52749253d2dadffc4c179dc9e81d3a2bcedb23186015c54fc9f67"}
PLUGIN_BLOCK = ("# AutoZT AMSET fixes: put the two files from AutoZT %s/%s at %s commit %s in PLUGIN_DIR.\n"
                "PLUGIN_DIR=/public/home/wangchao/amset_plugins_autozt_%s\n"
                % (AUTOZT_PLUGIN_PATH, ", ".join(PLUGINS), "AutoZT", AUTOZT_COMMIT, AUTOZT_COMMIT)
                + "".join('cp -f "$PLUGIN_DIR/%s" . && echo "%s  %s" | sha256sum -c - || '
                          '{ echo "[amset] %s missing or not the %s version; stop" >&2; exit 4; }\n'
                          % (f, h, f, f, AUTOZT_COMMIT) for f, h in PLUGINS.items())
                + "export AZ_DESYM_FIX=1\nexport AZ_FERMI_FIX=1\nexport AZ_IR_FIX=0\n"
                + "sha256sum amset_*_fix.py > plugins_used.txt\n")
# AMSET run speed (2026-12-22): Pb2Bi2Te5 R0 with the archived nworkers = 24 needs ~23 h (the two band-edge
# bands take ~9 h each), and the plain-0.5.1 R0 hit the 24 h limit. The run job therefore asks for 48 cores and
# passes nworkers = 48 through Runner.from_directory(settings_override=...), so settings.yaml stays a byte copy.
# nworkers does not change the numbers: each worker computes whole per-k rates independently, and the only
# accumulation (inelastic, +/- omega) adds two terms, which is exact in either order.
AMSET_NWORKERS = 48
# 300 K only (2026-12-23). The archived settings list 17 temperatures up to 900 K. AMSET computes rates for every
# k point inside the union of the Fermi-Dirac windows of all (doping, T) (AmsetData.calculate_fd_cutoffs), and
# the 900 K window pulls in many more bands and k points: at 24 workers the Pb2Bi2Te5 R0 needed 22 h for bands
# 1-20 and band 21 alone has 74739 k points, so a full-T R0 does not fit the 24 h QOS limit even at 48 cores.
# Every number L4-2 feeds (analyze_amset_dense.py T = 300; V18-V20; panel f) is at 300 K. With temperatures =
# [300] the 300 K conditions keep the window they need; only k points outside it (beyond AMSET's own fd_tol
# truncation at 300 K) lose their explicit rates. Passed by settings_override, settings.yaml stays a byte copy.
AMSET_TEMPERATURES = [300]
RUN_HEAD = TEMPLATE_HEAD.replace("--ntasks-per-node=24", "--ntasks-per-node=%d" % AMSET_NWORKERS)
assert RUN_HEAD != TEMPLATE_HEAD
TEMPLATES = {
    "submit_vasp.sh": TEMPLATE_HEAD + """# VASP: copy the module/mpirun lines from the dense run's own submit.sh
# (A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step3_uniform/submit.sh);
# VASP 6.4.3 vasp_ncl (SOC); from 2026-12-20 on jzzn, not HanHai. No OMPI_MCA_* overrides.
# POTCAR: the dense run's POTCAR (sha256 in manifest.json).
""",
    "submit_amset_wave.sh": TEMPLATE_HEAD + AMSET_ENV + """# Run in a NEW directory that holds WAVECAR, vasprun.xml, POTCAR, POSCAR (symlinks are fine).
amset wave > amset_wave.log 2>&1
ls -l wavefunction.h5 >> amset_wave.log
sha256sum wavefunction.h5 >> amset_wave.log
""",
    "submit_amset_run.sh": RUN_HEAD + AMSET_ENV + PLUGIN_BLOCK + """# Run directory: settings.yaml (from this folder), vasprun.xml of the matching DFT run,
# wavefunction.h5 made from that same run, deformation.h5 (sha256 in manifest.json).
# Launch as AutoZT ke-dft-cpu S8 does (python -c entry, plugins imported before AMSET reads the h5;
# AMSET writes amset.log itself, plugin lines go to amset_stdout.log).
rm -f transport.json
python -c "import amset_fermi_fix; import amset_desym_fix; from amset.log import initialize_amset_logger as L; L(); from amset.core.run import Runner; Runner.from_directory('.', settings_override={'nworkers': {NW}, 'temperatures': {TL}}).run()" > amset_stdout.log 2>&1 || { rc=$?; echo "[amset] exit $rc; last 40 lines of amset_stdout.log:" >&2; tail -n 40 amset_stdout.log >&2; exit $rc; }
grep -q "Forking {NW} processes" amset.log || echo "[amset] warning: nworkers is not {NW} (see amset.log)" >&2
grep -qF "[desym_fix] amset 0.5.1" amset_stdout.log || { echo "[amset] desym_fix was not loaded; result not usable" >&2; exit 5; }
# AMSET de-symmetrizes only when wavefunction.h5 holds an irreducible k set. With ISYM = -1 the h5 is on the
# full grid and AMSET skips it, so desym_fix has nothing to do (no "desym_fix: ops" line): that is fine.
python -c "import h5py; f = h5py.File('wavefunction.h5', 'r'); print('wavefunction.h5 kpoints', f['kpoints'].shape)" > desym_check.txt 2>&1 || true
if grep -q "Desymmetrizing wavefunction coefficients" amset.log; then
  grep -q "desym_fix: SOC/non-collinear" amset.log || { echo "[amset] de-symmetrization ran without the desym_fix SOC branch; result not usable" >&2; exit 5; }
  echo "desym: ran on an irreducible k set, desym_fix SOC branch used" >> desym_check.txt
else
  echo "desym: not called (wavefunction.h5 on the full k grid, ISYM = -1); desym_fix is a no-op" >> desym_check.txt
fi
grep -E "Desymmetrizing|desym_fix|fermi_fix" amset.log amset_stdout.log > fixes_log.txt || true
cp "$(ls -t transport_*.json | head -1)" transport.json
""".replace("{NW}", str(AMSET_NWORKERS)).replace("{TL}", str(AMSET_TEMPERATURES)),
}


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    man = {"purpose": "L4-2: AMSET 0.5.1 (+ AutoZT fixes) on the dense PBE+SOC mesh; R0 reruns the 12x12x2 bands "
                       "the same way for all four compounds (version + fix effect) and is the baseline for the mesh effect",
           "amset": "0.5.1 (env amset051) with the AutoZT runtime fixes amset_desym_fix (V115 phase, V200 SOC "
                    "SU(2) + spinor TR) and amset_fermi_fix (V132); AZ_IR_FIX=0. The archived 05_ runs used plain "
                    "`amset run` in env amset_clean = 0.4.19, without these fixes. desym_fix is loaded but never "
                    "triggered: all DFT bases use ISYM = -1, so wavefunction.h5 is already on the full grid and "
                    "AMSET skips de-symmetrization (the archived runs did too); only amset_fermi_fix can change "
                    "the result",
           "amset_plugins": {f: {"sha256": h, "autozt_commit": AUTOZT_COMMIT,
                                 "autozt_path": AUTOZT_PLUGIN_PATH + "/" + f} for f, h in PLUGINS.items()},
           "amset_run_nworkers": "%d, passed with settings_override in the job; settings.yaml unchanged (the archived "
                                 "runs used 24)" % AMSET_NWORKERS,
           "amset_run_temperatures": "%s, passed with settings_override (2026-12-23); settings.yaml keeps the archived "
                                     "17 temperatures. All L4-2 comparisons are at 300 K; the full list does not fit "
                                     "the 24 h QOS limit" % AMSET_TEMPERATURES,
           "short_conditions": SHORT, "materials": {}}
    for m in MATS:
        amset = ROOT / "05_SOC_AMSET补算" / m / "04_AMSET输运"
        snap = amset / "本次输入快照"
        dense = ROOT / "A2B2Te5_SOC_dense/materials" / m / "ke-dft-cpu/result/step3_uniform"
        deform = ROOT / "05_SOC_AMSET补算" / m / "03_SOC形变势/deformation.h5"
        seed = json.loads((ROOT / "05_SOC_AMSET补算" / m / "01_结构与输入/seed_manifest.json").read_text())

        # ---- the two base calculations differ only in the k mesh (and LCHARG)
        ic, idn = incar_dict(snap / "INCAR"), incar_dict(dense / "INCAR")
        diff = {k for k in set(ic) | set(idn) if ic.get(k) != idn.get(k)} - {"LCHARG", "SYSTEM"}
        assert not diff, (m, diff)
        assert poscar_block(snap / "POSCAR") == poscar_block(dense / "POSCAR"), m
        seed_potcar = [f["sha256"] for f in seed["files"] if f["source"].endswith("POTCAR")][0]
        assert sha(dense / "POTCAR") == seed_potcar, m
        mc, md = mesh(snap / "KPOINTS"), mesh(dense / "KPOINTS")
        assert mc == [12, 12, 2], (m, mc)
        nb = int(idn["NBANDS"])
        assert nb == int(incar_dict(ROOT / "05_SOC_AMSET补算" / m / "03_SOC形变势/INCAR")["NBANDS"]), m

        # ---- DFT inputs
        for name, src in (("dft_coarse", snap), ("dft_dense", dense)):
            d = OUT / m / name
            d.mkdir(parents=True)
            for f in ("INCAR", "KPOINTS", "POSCAR"):
                shutil.copy2(src / f, d / f)

        # ---- AMSET settings
        base_text = (amset / "settings.yaml").read_text()
        base = yaml.safe_load(base_text)
        assert base["interpolation_factor"] == 10 and base["wavefunction_coefficients"] == "wavefunction.h5"
        assert base["deformation_potential"] == "deformation.h5"
        runs = {}
        (OUT / m / "R0_coarse").mkdir(parents=True)
        (OUT / m / "R0_coarse/settings.yaml").write_text(base_text)
        runs["R0_coarse"] = dict(dft="dft_coarse", changed=[], required=True,
                                 note="byte copy of the original settings.yaml; run with AMSET 0.5.1. "
                                      "R0 vs archived = AMSET version effect; dense runs are compared with R0")
        # Interpolation factor on the dense mesh (2026-12-24). AMSET's k mesh comes from BoltzTraP2's star
        # functions, n_star = (DFT k points) x interpolation_factor, and the mesh edge grows as n_star^(1/3).
        # R0: 288 x 10 = 2880 stars -> 71x71x15. Dense: 4704 (Bi) / 5488 (Sb) x 1 -> about 84x84x18 / 88x88x19,
        # close to R0, so dense_if1 - R0 isolates the band input (2 kz layers vs 6-7), which is what L4-2 tests.
        # Factor 10 would give ~180x180x38 and, with rate cost ~ N^(5/3), ~100x the 1.6-3.3 h of R0: far past the
        # 24 h QOS limit. conv_if2 checks the integration mesh at fixed band input. n_star = n_k is ~12-24 x the
        # irreducible k points of the dense grid, within BoltzTraP2's usual range.
        for f in (1, 2):
            ch = write_settings(OUT / m / f"dense_if{f}/settings.yaml", base_text, {"interpolation_factor": f})
            runs[f"dense_if{f}"] = dict(dft="dft_dense", changed=ch, required=(f == 1),
                                        note="main dense run" if f == 1 else
                                        "only if conv_if2 shows if1 is not converged; may not fit 24 h")
        if m == CONV_MAT:
            for f in (2,):
                ch = write_settings(OUT / m / f"conv_if{f}/settings.yaml", base_text,
                                    {"interpolation_factor": f, **SHORT})
                runs[f"conv_if{f}"] = dict(dft="dft_dense", changed=ch, required=True,
                                           note="convergence partner of dense_if1 (compared at +-1e20, 300 K)")
        if m in EPS_MATS:
            eps = [[0.5 * num(x) for x in row] for row in base["high_frequency_dielectric"]]
            for f in (1,):
                ch = write_settings(OUT / m / f"epsinf_half_if{f}/settings.yaml", base_text,
                                    {"interpolation_factor": f, "high_frequency_dielectric": eps, **SHORT})
                runs[f"epsinf_half_if{f}"] = dict(dft="dft_dense", changed=ch, required=False,
                                                  note="optional sensitivity bound; use the chosen factor")

        man["materials"][m] = dict(
            dense_mesh=md, coarse_mesh=mc, nbands=nb,
            kpoints_full_bz=dict(coarse=mc[0] * mc[1] * mc[2], dense=md[0] * md[1] * md[2]),
            cluster_dense_dir=CLUSTER_DENSE.format(m=m),
            potcar_sha256=seed_potcar,
            deformation_h5_sha256=sha(deform),
            original_settings_sha256=sha(amset / "settings.yaml"),
            original_transport_sha256=sha(amset / "transport.json"),
            incar_identical_except=["LCHARG", "SYSTEM", "comments"],
            runs=runs)

    for name, text in TEMPLATES.items():
        (OUT / name).write_text(text)
    (OUT / "manifest.json").write_text(json.dumps(man, ensure_ascii=False, indent=1))
    n = sum(len(v["runs"]) for v in man["materials"].values())
    print(f"wrote {OUT.relative_to(ROOT)}: {n} AMSET settings, {2 * len(MATS)} DFT input sets")
    for m, v in man["materials"].items():
        print(f"  {m}: coarse {v['coarse_mesh']} -> dense {v['dense_mesh']} "
              f"({v['kpoints_full_bz']['coarse']} -> {v['kpoints_full_bz']['dense']} k), NBANDS {v['nbands']}, "
              f"runs {', '.join(v['runs'])}")


if __name__ == "__main__":
    main()
