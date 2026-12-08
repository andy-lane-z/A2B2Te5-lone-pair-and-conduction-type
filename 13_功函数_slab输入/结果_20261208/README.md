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

### 4. HSE 与 PBE 的 k 点不同：不影响 IP/EA（2026-12-08 复核更正）

| 计算 | k 点数 | NBANDS |
|---|---|---|
| bulk_PBE_SOC | 576（12×12×4，ISYM=0） | 81 |
| bulk_HSE_SOC | 38（原 step4 的加权点，同为 12×12×4 网格的不可约点） | 96–120 |

早先记录“HSE 的 CBM 采样少、E_g 偏低、EA 可靠性弱，建议密网格重算”**不成立**，已撤回，不需要重算：

1. **与独立的路径能带逐 meV 吻合。** step4 HSE+SOC 路径能带（200–204 点，`12_能带绘图_20261021/源数据/<材料>/band_summary.json`）的绝对带边与本次 38 点 SCF：

   | 材料 | VBM 路径 / 本次 | CBM 路径 / 本次 | E_g 路径 / 本次 |
   |---|---|---|---|
   | Sn2Sb2Te5 | 6.7222 / 6.7227 | 6.8574 / 6.8583 | 0.1352 / 0.1357 |
   | Pb2Sb2Te5 | 6.2472 / 6.2470 | 6.3126 / 6.3129 | 0.0654 / 0.0658 |

2. **带边都在网格上。** HSE 的 CBM 四材料都在 Γ；VBM：Sb 系在 Γ，Sn2Bi2Te5 在 (1/3,0,1/2)（= 网格点 4/12、2/4），只有 Pb2Bi2Te5 的 (0,0,0.143) 不在网格上，网格最高点 Γ 比它低 6.6 meV（IP 至多偏大约 7 meV；`valley_alignment.py` 会按路径 VBM 自动修正）。
3. **HSE 带隙小于 PBE 有物理原因。** Γ 处轨道顺序反转（或接近反转），杂化泛函削弱反转后带隙变小，“HSE 一定开大带隙”的经验不适用；Pb2Sb2Te5 最接近反转临界，缩小最明显。

因此 **EA(HSE) 与 IP(HSE) 同等可信**，可直接进报告。

另：PBE 的 12×12×4 网格没有落在 PBE 价带顶上（Sn2Sb2Te5：本次 E_g 0.170，28×28×7 密网格为 0.216 eV），PBE 一列的 EA 有约 0.05 eV 偏差；主结果用 HSE。

### 5. Bi 系 HSE 的 EDIFF = 1E-4

EDIFF 是总能收敛判据，本征值（VBM/CBM）误差通常为几 meV，而不是“~0.1 meV”。对 IP/EA（以及下面百 meV 量级的谷移动）足够，但报告中应注明 Bi 系 HSE 的 EDIFF 与 Sb 系（1E-6）不同。

## 谷的绝对位置（`谷绝对位置.csv/.json`、`替换引起的谷移动.csv`）

由 `脚本/valley_alignment.py` 生成：把 HSE+SOC 路径能带上的价带谷（局部极大）按轨道份额分为 **S 谷**（A-s > A-p+B-p，A 位 ns–Te 5p 反键）和 **P 谷**（阳离子 p ≥ 25%），用 slab_2NL + 体相 IP 换算到真空零点：E_abs = −IP + (E − E_VBM)。

| 材料 | IP 基准 | P 谷 (k, eV) | S 谷 (k, eV, A-s) | ΔE_SP | CBM (Γ) |
|---|---|---|---|---|---|
| Sn2Sb2Te5 | HSE | Γ, −4.597 | A–L 0.12, −4.780, 23% | −183 meV | −4.461 |
| Pb2Sb2Te5 | HSE | Γ, −4.810 | Γ–M 0.30, −5.167, 10% | −357 meV | −4.745 |
| Sn2Bi2Te5 | PBE（临时） | Γ–A 0.14, −4.821 | **A–L 0.67, −4.743**, 25% | **+78 meV** | −4.606 |
| Pb2Bi2Te5 | PBE（临时） | Γ–A 0.29, −4.939 | Γ–M 0.28, −5.160, 12% | −221 meV | −4.825 |

替换效应（同一 IP 基准才可比）：

| 替换 | 基准 | P 谷移动 | S 谷移动 | ΔE_SP 变化 |
|---|---|---|---|---|
| Sn→Pb（Sb 系） | HSE | **−0.214 eV** | **−0.387 eV** | −174 meV |
| Sn→Pb（Bi 系） | PBE IP + HSE 谷偏移（临时） | −0.119 | −0.418 | −299 meV |
| Sb→Bi（Sn 系 / Pb 系） | 待 Bi 系 HSE 体相 | — | — | +261 / +136 meV |

当前可写的结论：**Sn→Pb 使两类价带谷都相对真空下沉，S 谷下沉约为 P 谷的两倍（Sb 系 HSE：0.39 vs 0.21 eV）**，ΔE_SP 的减小主要来自 S 谷下沉。Bi 系 HSE 体相完成后重跑两个脚本即可补齐 Sb→Bi 一行，届时 Bi 系“临时”标注撤销。

边界：
- 真空对齐包含表面偶极。四材料同为 Te 终止 vdW 面，差异应小，但建议用 Te 芯能级（体相 `ICORELEVEL = 1`）独立核对趋势。
- 谷取自高对称路径，非全布里渊区极值；轨道份额是原子球内相对份额，不是孤对电子数。
- Γ 处“反转”依据轨道成分，未算宇称/Z₂。

## 文件

- `功函数结果.json` / `.csv`：脚本输出，含 IP/EA、ΔV、质控项
- `谷绝对位置.json` / `.csv`、`替换引起的谷移动.csv`：`脚本/valley_alignment.py` 输出
- `<材料>/slab_*/planar_average.dat`：z(Å)、平面平均势、宏观平均势
- `<材料>/<材料>_slab_*_potential.png`：势曲线图
- 原始 LOCPOT/OUTCAR/EIGENVAL 在 hf `~/wf13/<材料>/<计算>/`

复算命令（在含上述输出的目录）：

    python3 脚本/analyze_workfunction.py <目录> --repo <仓库根>
谷绝对位置（在仓库根）：

    python3 13_功函数_slab输入/脚本/valley_alignment.py 13_功函数_slab输入/结果_20261208/功函数结果.json --repo .
