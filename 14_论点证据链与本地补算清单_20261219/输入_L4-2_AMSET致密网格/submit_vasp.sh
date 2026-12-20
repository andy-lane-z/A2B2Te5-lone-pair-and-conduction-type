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
# VASP: copy the module/mpirun lines from the dense run's own submit.sh
# (A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step3_uniform/submit.sh);
# VASP 6.4.3 vasp_ncl (SOC); from 2026-12-20 on jzzn, not HanHai. No OMPI_MCA_* overrides.
# POTCAR: the dense run's POTCAR (sha256 in manifest.json).
