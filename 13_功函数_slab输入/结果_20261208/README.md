# 功函数 / 电离能 slab 计算结果（2026-12-08）

在 **hf（HFRS，yanggk 账户，QOS user_wangch）** 上完成。输入文件见上级目录，计算脚本与约定未改动。

## 进度

| 计算 | Pb2Sb2Te5 | Pb2Bi2Te5 | Sn2Sb2Te5 | Sn2Bi2Te5 |
|---|---|---|---|---|
| slab_2NL | ✅ | ✅ | ✅ | ✅ |
| slab_3NL | ✅ | ⏳ 排队 | ✅ | ✅ |
| bulk_PBE_SOC | ✅ | ✅ | ✅ | ✅ |
| bulk_HSE_SOC | ✅ | 🔄 重跑中 | ✅ | 🔄 重跑中 |

**12/16 完成。** PBE 必需项 8/8 全部完成；HSE 已完成 Sb 系两个，Bi 系两个正在重跑（见“偏离与事故”）。

## 结果

### IP / EA（eV）

| 材料 | IP (PBE) | EA (PBE) | IP (HSE) | EA (HSE) | E_g PBE | E_g HSE |
|---|---|---|---|---|---|---|
| Sn2Sb2Te5 | 4.5568 | 4.3872 | **4.5962** | 4.4605 | 0.1696 | 0.1357 |
| Sn2Bi2Te5 | 4.7425 | 4.6246 | — | — | 0.1179 | — |
| Pb2Sb2Te5 | 4.7853 | 4.5647 | **4.8103** | 4.7445 | 0.2207 | 0.0658 |
| Pb2Bi2Te5 | 4.9392 | 4.8148 | — | — | 0.1244 | — |

HSE 相对 PBE 的 IP 变化：Pb2Sb2Te5 **+0.025 eV**、Sn2Sb2Te5 **+0.039 eV**。

### 厚度收敛（ΔV，判据 < 0.05 eV）

| 材料 | ΔV (2NL) | ΔV (3NL) | 差 |
|---|---|---|---|
| Pb2Sb2Te5 | 11.0573 | 11.0498 | **0.0075** |
| Sn2Sb2Te5 | 11.3188 | 11.3313 | **0.0125** |
| Sn2Bi2Te5 | 11.1936 | 11.1983 | **0.0047** |

**2NL（18 原子、31.9 Å slab + 20 Å 真空）已收敛。**

### 质控

| 材料 | V_vac_ptp | V_mid_ptp_2A |
|---|---|---|
| Pb2Sb2Te5 | 0.0003 | 0.0078 |
| Sn2Sb2Te5 | 0.0018 | 0.0015 |
| Pb2Bi2Te5 | 0.0007 | 0.0182 |
| Sn2Bi2Te5 | 0.0015 | 0.0195 |

真空平台起伏 ≤ 1.8 meV，远优于 0.01 eV 判据。

## 偏离与事故（需要记录）

### 1. 集群环境（hf）

vasp.6.4.3-optcell 由 gcc-9.3.0 + openmpi 4.1.5 编译，默认环境缺运行库。所有提交脚本固定：

    export LD_LIBRARY_PATH=/public/software/compiler/gcc/gcc-9.3.0/lib64:/public/software/mpi/openmpi/gcc-9.3.0/4.1.5/openmpi/lib:$HOME/software/openblas/lib:$HOME/software/fftw-3.3.11-gcc9-zen2/lib:$LD_LIBRARY_PATH
    MPIRUN=/public/software/mpi/openmpi/gcc-9.3.0/4.1.5/openmpi/bin/mpirun
    VNCL=$HOME/software/vasp.6.4.3-optcell/bin/vasp_ncl

- `mpirun --bind-to none`：hf 的 Slurm cpuset 与 OpenMPI 默认绑核冲突（`#processes 2 / #cpus 1`）
- `#SBATCH --output` 用绝对路径：相对路径按提交目录解析，多作业会互相覆盖
- 脚本内硬编码 `cd`：用 `sbatch <子目录>/submit.sh` 时 `SLURM_SUBMIT_DIR` 是调用目录而非作业目录

### 2. 并行与内存

- `NCORE = 4`、`KPAR = 4`（48 核）。原 INCAR 中 `NCORE/KPAR` 为注释；`bulk_HSE_SOC` 的 Bi 材料原为 `NCORE=8`，与 48 核不整除，已统一
- 内存分档：`slab_2NL`/`bulk_PBE_SOC`/`bulk_HSE_SOC` = 90 G；`slab_3NL`（Sb 系）= 150 G、`slab_3NL`（Bi 系）= 190 G
  - 依据：18 原子 slab 实测峰值 58–61 GB；27 原子 Bi 系在 130 G 时 OOM

### 3. Bi 系 HSE 首次超时

- 首次提交设 `--time=12:00:00`，实际跑 12:00:10 被 **TIMEOUT** 杀掉（第 30、28 步，dE 已到 1.36e-6）
- 因 `LWAVE/LCHARG = .FALSE.` 无 WAVECAR/CHGCAR 可续算，`LOCPOT`/`EIGENVAL` 未写出
- **重投参数**：`--time=24:00:00`、`EDIFF = 1E-4`（原 1E-6；对 IP 对齐足够，能量误差 ~0.1 meV）、`LWAVE = .TRUE.`（便于超时续算）

### 4. HSE 与 PBE 的 k 点不一致（重要）

| 计算 | 节点数 | NBANDS |
|---|---|---|
| bulk_PBE_SOC | 576（12×12×4，ISYM=0） | 81 |
| bulk_HSE_SOC | **38**（原 step4 的加权点） | 96–120 |

`E_VBM` 两者几乎一致（差 0.03–0.04 eV），**IP 可信**；但 HSE 的 CBM 采样点少，`E_g` 偏低（Pb2Sb2Te5：PBE 0.2207 → HSE 0.0658，不符合 HSE 通常开大带隙的规律），**EA 的可靠性弱于 IP**。若 EA 要写入报告，建议用密网格重算 HSE 体相。

## 文件

- `功函数结果.json` / `.csv`：脚本输出，含 IP/EA、ΔV、质控项
- `<材料>/slab_*/planar_average.dat`：z(Å)、平面平均势、宏观平均势
- `<材料>/<材料>_slab_*_potential.png`：势曲线图
- 原始 LOCPOT/OUTCAR/EIGENVAL 在 hf `~/wf13/<材料>/<计算>/`

复算命令（在含上述输出的目录）：

    python3 脚本/analyze_workfunction.py <目录> --repo <仓库根>