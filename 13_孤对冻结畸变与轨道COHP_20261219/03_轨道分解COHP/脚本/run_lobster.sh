#!/bin/bash
# LOBSTER 5.1.1 (PBE, no SOC): 轨道分解 COHP; 目录里需有 WAVECAR/vasprun.xml/POSCAR/POTCAR/INCAR/lobsterin
# 用法: sbatch run_lobster.sh <材料> <lambda>   (从 ASCII 路径提交)
#SBATCH -J a2b2-lobster
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=04:00:00
#SBATCH --mem=60G
#SBATCH -o /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/lobster-%x-%j.out
#SBATCH -e /home/zyzhuqgroup/wangchao217/work/A2B2Te5_lone_pair/log/lobster-%x-%j.err

BASE=$HOME/work/A2B2Te5_lone_pair
MAT=${1:?material required}
LAM=${2:?lambda required}
cd "$BASE/13_孤对冻结畸变与轨道COHP_20261219/03_轨道分解COHP/$MAT/lambda_$LAM" || { echo cd-failed; exit 1; }
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_STACKSIZE=1G
ulimit -s unlimited
echo "[$(date +%F_%T)] START LOBSTER $MAT lambda=$LAM host=$(hostname) threads=$OMP_NUM_THREADS"
$HOME/software/lobster-5.1.1/lobster > lobster.out 2>&1
rc=$?
echo "[$(date +%F_%T)] DONE LOBSTER $MAT lambda=$LAM rc=$rc"
ls -la COHPCAR.lobster ICOHPLIST.lobster icohp.* 2>/dev/null | head
echo ALL_DONE
