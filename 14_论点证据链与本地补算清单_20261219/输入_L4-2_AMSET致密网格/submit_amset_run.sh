#!/bin/bash
#SBATCH --partition=cpu192
#SBATCH --job-name={job}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --output=queue.out
#SBATCH --error=queue.err
#SBATCH --qos=regular
# L4-2 template. Same cluster settings as 05_SOC_AMSET补算/<m>/04_AMSET输运/submit.sh.
# Submit from an ASCII-only path. Replace {job} with e.g. Pb2Bi2Te5-L42-dense_if1.
cd $SLURM_SUBMIT_DIR
source /public/home/wangchao/miniconda3/etc/profile.d/conda.sh
conda activate amset051
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
AMSET_V=$(python -c "import amset; print(amset.__version__)")
echo "[amset] env=$CONDA_DEFAULT_ENV which=$(which amset) version=$AMSET_V"
if [ "$AMSET_V" != "0.5.1" ]; then echo "[amset] need AMSET 0.5.1, got '$AMSET_V'; stop"; exit 3; fi
# AutoZT AMSET fixes: put the two files from AutoZT skill/ke-dft-cpu/step8.4_amset2d/amset_fermi_fix.py, amset_desym_fix.py at AutoZT commit 8a33159 in PLUGIN_DIR.
PLUGIN_DIR=/public/home/wangchao/amset_plugins_autozt_8a33159
cp -f "$PLUGIN_DIR/amset_fermi_fix.py" . && echo "eecc78ee808de5b05ef8febfb1579e918bdacbe828e0a050d8f52933889bb008  amset_fermi_fix.py" | sha256sum -c - || { echo "[amset] amset_fermi_fix.py missing or not the 8a33159 version; stop" >&2; exit 4; }
cp -f "$PLUGIN_DIR/amset_desym_fix.py" . && echo "5be43ba658d52749253d2dadffc4c179dc9e81d3a2bcedb23186015c54fc9f67  amset_desym_fix.py" | sha256sum -c - || { echo "[amset] amset_desym_fix.py missing or not the 8a33159 version; stop" >&2; exit 4; }
export AZ_DESYM_FIX=1
export AZ_FERMI_FIX=1
export AZ_IR_FIX=0
sha256sum amset_*_fix.py > plugins_used.txt
# Run directory: settings.yaml (from this folder), vasprun.xml of the matching DFT run,
# wavefunction.h5 made from that same run, deformation.h5 (sha256 in manifest.json).
# Launch as AutoZT ke-dft-cpu S8 does (python -c entry, plugins imported before AMSET reads the h5;
# AMSET writes amset.log itself, plugin lines go to amset_stdout.log).
rm -f transport.json
python -c "import amset_fermi_fix; import amset_desym_fix; from amset.log import initialize_amset_logger as L; L(); from amset.core.run import Runner; Runner.from_directory('.', settings_override={'nworkers': 48, 'temperatures': [300]}).run()" > amset_stdout.log 2>&1 || { rc=$?; echo "[amset] exit $rc; last 40 lines of amset_stdout.log:" >&2; tail -n 40 amset_stdout.log >&2; exit $rc; }
grep -q "Forking 48 processes" amset.log || echo "[amset] warning: nworkers is not 48 (see amset.log)" >&2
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
