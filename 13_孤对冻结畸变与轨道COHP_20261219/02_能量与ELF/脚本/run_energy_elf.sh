#!/bin/bash
# 02 能量与 ELF: PBE-D3 单点, 四个化合物 x 六个 lambda (VASP 6.4.3, HanHai)
# 用法: sbatch run_energy_elf.sh <材料>   (从仓库 13_.../02_能量与ELF 目录提交, 或绝对路径)
# 环境与 HanHai AutoZT submit_std_3d.tpl 一致 (AOCC/AOCL/hpcx, vasp_std 6.4.3-optcell)
#SBATCH -J a2b2-eelf
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --mem=60G
#SBATCH -o /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/energy_elf-%x-%j.out
#SBATCH -e /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/energy_elf-%x-%j.err

echo "WAKEUP host=$(hostname) user=$USER home=$HOME cwd=$(pwd) ntasks=$SLURM_NTASKS"
BASE=$HOME/work/A2B2Te5_lone_pair
MAT="${1:?material required (Sn2Sb2Te5 Sn2Bi2Te5 Pb2Sb2Te5 Pb2Bi2Te5)}"
VASP=$HOME/software/taskflow/vasp.6.4.3-optcell/bin/vasp_std
echo "BASE=$BASE MAT=$MAT VASP=$VASP"
source /etc/profile 2>/dev/null || true
module purge
module load AMD/aocc-compiler-5.0.0_module AMD/aocl-linux-aocc-5.0.0_module hpcx-v2.24.1/ompi-aocc
ulimit -s unlimited
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$BASE/13_孤对冻结畸变与轨道COHP_20261219/02_能量与ELF/$MAT" || { echo "cd failed"; exit 1; }
for lam in 1.00 0.00 0.25 0.50 0.75 1.25; do
  d=lambda_$lam
  echo "[$(date +%F_%T)] START $MAT $d host=$(hostname)"
  ( cd "$d" && rm -f OUTCAR OSZICAR vasprun.xml CHGCAR AECCAR0 AECCAR1 AECCAR2 ELFCAR WAVECAR vasp.log && \
    mpirun -np $SLURM_NTASKS "$VASP" > vasp.log 2>&1 )
  rc=$?
  ec=$(grep "energy  without entropy" "$d/OUTCAR" 2>/dev/null | tail -1 | awk "{print \$4}")
  echo "[$(date +%F_%T)] DONE $MAT $d rc=$rc E0=$ec"
done
echo ALL_DONE
