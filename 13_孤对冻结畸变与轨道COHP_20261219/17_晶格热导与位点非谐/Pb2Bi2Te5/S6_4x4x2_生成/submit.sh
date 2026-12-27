#!/bin/bash
# fit-fc-thermal S2_kappa job template -- phono3py three-phonon BTE (RTA/LBTE).
# Placeholders: JOBNAME, CONDA_SH, CONDA_ENV, CPUS_PER_TASK, QOS.
# Resource overrides: [submit] in step2_kappa/step.conf, e.g.
#   [submit]
#   cpus_per_task = 96
#   mem           = 128G
#   qos           = premium
#   time          = 48:00:00
#
# phono3py is OpenMP-only (C extension links libgomp, no mpi4py/MPI): the only
# useful single-node parallel is 1 process x N OpenMP threads -> --ntasks=1
# --cpus-per-task=N.  Do NOT use mpirun (it would start N full calculations that
# overwrite each other's output).
#SBATCH --partition=cpu192
#SBATCH --job-name=kl-dft-cpu-fit-fc-thermal-S2kappa
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --output=queue.out
#SBATCH --error=queue.err
#SBATCH --qos=regular
cd $SLURM_SUBMIT_DIR

# 环境：CONDA_ENV 是 venv 目录（有 bin/activate、没有 conda-meta/；[0125]）→ 直接激活；否则 source CONDA_SH 再 conda activate。
# 两者都留空（如 setting/local.yaml）= 用 PATH 里现成的 python，不激活任何环境。
if [ -n "/public/home/wangchao/venvs/mace_cpu" ] && [ -f "/public/home/wangchao/venvs/mace_cpu/bin/activate" ] && [ ! -d "/public/home/wangchao/venvs/mace_cpu/conda-meta" ]; then
    source "/public/home/wangchao/venvs/mace_cpu/bin/activate"
elif [ -n "/public/home/wangchao/miniconda3/etc/profile.d/conda.sh" ]; then
    if [ -f /public/home/wangchao/miniconda3/etc/profile.d/conda.sh ]; then
        source /public/home/wangchao/miniconda3/etc/profile.d/conda.sh
        if [ -n "/public/home/wangchao/venvs/mace_cpu" ]; then
            conda activate /public/home/wangchao/venvs/mace_cpu
        fi
    else
        echo "[WARN] conda.sh not found: /public/home/wangchao/miniconda3/etc/profile.d/conda.sh -- using python from PATH" >&2
    fi
fi

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-48}
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_NESTED=FALSE
export OMP_STACKSIZE=1G GOMP_STACKSIZE=1G
# single process + big OMP: BLAS threads would fight OMP for cores
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_NUM_THREADS=1

echo "[env] host=$(hostname) env=${CONDA_DEFAULT_ENV:-${VIRTUAL_ENV:-}} threads=$OMP_NUM_THREADS"
python -c "import phono3py; print('phono3py', phono3py.__version__)" || exit 1

set -e
python kappa_driver.py kappa_config.json
