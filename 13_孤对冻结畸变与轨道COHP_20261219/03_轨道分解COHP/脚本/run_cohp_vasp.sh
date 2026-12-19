#!/bin/bash
# 03 轨道分解 COHP: VASP 单点 (PBE-D3, ISYM=0, LWAVE=.TRUE., NBANDS=64), 四个化合物 x lambda=1.00, 0.00
# 用法: sbatch run_cohp_vasp.sh <材料> <lambda>   (从 03_轨道分解COHP 目录提交)
#SBATCH -J a2b2-cohp
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --mem=60G
#SBATCH -o /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/cohp_vasp-%x-%j.out
#SBATCH -e /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/cohp_vasp-%x-%j.err

echo "WAKEUP host=$(hostname) user=$USER ntasks=$SLURM_NTASKS $(date)"
BASE=$HOME/work/A2B2Te5_lone_pair
MAT=${1:?material required}
LAM=${2:?lambda required}
VASP=$HOME/software/taskflow/vasp.6.4.3-optcell/bin/vasp_std
source /etc/profile 2>/dev/null || true
module purge
module load AMD/aocc-compiler-5.0.0_module AMD/aocl-linux-aocc-5.0.0_module hpcx-v2.24.1/ompi-aocc
ulimit -s unlimited
export OMP_NUM_THREADS=1
cd "$BASE/13_孤对冻结畸变与轨道COHP_20261219/03_轨道分解COHP/$MAT/lambda_$LAM" || { echo cd-failed; exit 1; }
rm -f OUTCAR OSZICAR vasprun.xml CHGCAR AECCAR0 AECCAR1 AECCAR2 ELFCAR WAVECAR PROCAR vasp.log
echo "[$(date +%F_%T)] START $MAT lambda=$LAM"
mpirun -np $SLURM_NTASKS $VASP > vasp.log 2>&1
echo "[$(date +%F_%T)] DONE $MAT lambda=$LAM rc=$? WAVECAR=$(stat -c%s WAVECAR 2>/dev/null)"
echo ALL_DONE
