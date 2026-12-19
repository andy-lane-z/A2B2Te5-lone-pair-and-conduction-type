#!/bin/bash
#SBATCH --partition=cpu192
#SBATCH --job-name={job}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --output=queue.out
#SBATCH --error=queue.err
#SBATCH --qos=regular
# L4-2 template. Same cluster settings as 05_SOC_AMSET补算/<m>/04_AMSET输运/submit.sh.
# Submit from an ASCII-only path. Replace {job} with e.g. Pb2Bi2Te5-L42-conv_if10.
cd $SLURM_SUBMIT_DIR
source /public/home/wangchao/miniconda3/etc/profile.d/conda.sh
conda activate amset_clean
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
echo "[amset] env=$CONDA_DEFAULT_ENV which=$(which amset)"
amset --version || true
# Run directory: settings.yaml (from this folder), vasprun.xml of the matching DFT run,
# wavefunction.h5 made from that same run, deformation.h5 (sha256 in manifest.json).
amset run > amset.log 2>&1 && cp "$(ls -t transport_*.json | head -1)" transport.json
