# 功函数 / 电离能 slab 计算结果（2026-12-08 起，2026-12-09 完成四材料 HSE）

在 **hf（HFRS，yanggk 账户，QOS user_wangch，分区 hfacexclu08）** 上完成。输入文件见上级目录，计算脚本与约定未改动。

## 进度

| 计算 | Pb2Sb2Te5 | Pb2Bi2Te5 | Sn2Sb2Te5 | Sn2Bi2Te5 |
|---|---|---|---|---|
| slab_2NL | ✅ | ✅ | ✅ | ✅ |
| slab_3NL | ✅ | ✗ 未算 | ✅ | ✅ |
| bulk_PBE_SOC | ✅ | ✅ | ✅ | ✅ |
| bulk_HSE_SOC | ✅ | ✅ | ✅ | ✅ |

**15/16 完成。** 四项必需计算（slab_2NL、bulk_PBE_SOC、bulk_HSE_SOC）四材料全部齐全；只缺 Pb2Bi2Te5 的 slab_3NL（可选的厚度校验，其余三材料已证明 2NL 收敛）。

HSE 完成耗时：Pb2Sb2Te5 8:52、Sn2Sb2Te5 8:17、Sn2Bi2Te5 8:55、Pb2Bi2Te5 13:17（均无 NKRED，全 q 网格）。

## 结果

### IP / EA（eV）

| 材料 | IP (PBE) | EA (PBE) | IP (HSE) | EA (HSE) | E_g PBE | E_g HSE |
|---|---|---|---|---|---|---|
| Sn2Sb2Te5 | 4.5568 | 4.3872 | **4.5962** | **4.4605** | 0.1696 | 0.1357 |
| Sn2Bi2Te5 | 4.7425 | 4.6246 | **4.9072** | **4.7714** | 0.1179 | 0.1358 |
| Pb2Sb2Te5 | 4.7853 | 4.5647 | **4.8103** | **4.7445** | 0.2207 | 0.0658 |
| Pb2Bi2Te5 | 4.9392 | 4.8148 | **5.1697**（路径修正后 **5.163**） | **5.0493** | 0.1244 | 0.1204（路径 **0.1141**） |

Pb2Bi2Te5 的 HSE 价带顶在 (0,0,0.143)，不在 12×12×4 网格上；网格最高点（Γ）比路径 VBM 低 6.5 meV（路径 5.5972 / 网格 5.5907 eV）。因此报告值取 **IP = 5.163 eV、E_g = 0.114 eV**；导带底在 Γ（网格上），EA = 5.049 eV 不变。其余三材料网格与路径 VBM 差 ≤ 0.5 meV。

HSE 相对 PBE 的 IP 变化：

| 材料 | ΔIP = IP(HSE) − IP(PBE) |
|---|---|
| Pb2Sb2Te5 | +0.025 eV |
| Sn2Sb2Te5 | +0.039 eV |
| Sn2Bi2Te5 | **+0.165 eV** |
| Pb2Bi2Te5 | **+0.230 eV** |

**Bi 系的 HSE 修正量是 Sb 系的 4–9 倍**，不能用 Sb 系的修正量外推 Bi 系，必须逐材料实测（这也是 Bi 系 HSE 必须跑完的原因）。

### 厚度收敛（ΔV，判据 < 0.05 eV）

| 材料 | ΔV (2NL) | ΔV (3NL) | 差 |
|---|---|---|---|
| Pb2Sb2Te5 | 11.0573 | 11.0498 | **0.0075** |
| Sn2Sb2Te5 | 11.3188 | 11.3313 | **0.0125** |
| Sn2Bi2Te5 | 11.1936 | 11.1983 | **0.0047** |
| Pb2Bi2Te5 | 10.7604 | 未算 | — |

**2NL（18 原子、31.9 Å slab + 20 Å 真空）已收敛**（三材料验证，差值 5–13 meV，远小于 50 meV 判据）。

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
- 内存分档：`slab_2NL`/`bulk_PBE_SOC`/`bulk_HSE_SOC` = 40–90 G；`slab_3NL`（Sb 系）= 150 G、`slab_3NL`（Bi 系）= 190 G
  - 依据：18 原子 slab 实测峰值 58–61 GB；27 原子 Bi 系在 130 G 时 OOM；HSE 体相实测峰值 19.6 GB

### 3. Bi 系 HSE 首次超时（已解决）

- 第一次提交设 `--time=12:00:00`，实际跑 12:00:10 被 **TIMEOUT** 杀掉（第 30、28 步，dE 已到 1.36e-6）
- 因 `LWAVE/LCHARG = .FALSE.` 无 WAVECAR/CHGCAR 可续算，`LOCPOT`/`EIGENVAL` 未写出
- 最终成功参数：`--time=24:00:00`、`EDIFF = 1E-6`（与 Sb 系统一）、`LWAVE = .TRUE.`。实际耗时 13:17

### 4. NKRED 加速尝试失败（2026-12-09，已回滚）

为缩短 Bi 系 HSE 的 ~10 小时，曾尝试加 `NKREDX/Y/Z = 2 2 1`（Fock q 网格约化，理论上快约 4 倍）。VASP 在第 5 个电子步进入 Fock 计算时报内部错误：

    internal error in: fock_dbl.F  at line: 1442
    internal error in FOCK_FCC: number of k-points incorrect 48 72 2 2 1

原因：本任务的 `KPOINTS` 是**不可约化后的显式 38 点列表**，NKRED 的 Fock 约化需要完整规则网格信息与点数匹配，因此**本设置下 NKRED 技术上不可用**。已回滚（`bulk_HSE_SOC_nonkred_20261208` 归档目录已还原为正式目录），四个材料最终全部无 NKRED、`EDIFF = 1E-6`，参数完全一致。

### 5. HSE 与 PBE 的 k 点不同：不影响 IP/EA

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

2. **带边都在网格上。** HSE 的 CBM 四材料都在 Γ；VBM：Sb 系在 Γ，Sn2Bi2Te5 在 (1/3,0,1/2)（= 网格点 4/12、2/4），只有 Pb2Bi2Te5 的 (0,0,0.143) 不在网格上，网格最高点 Γ 比它低 6.6 meV（IP 至多偏大约 7 meV；`valley_alignment.py` 会按路径 VBM 自动修正，实际修正 +6.5 meV）。
3. **HSE 带隙小于 PBE 有物理原因。** Γ 处轨道顺序反转（或接近反转），杂化泛函削弱反转后带隙变小，“HSE 一定开大带隙”的经验不适用；Pb2Sb2Te5 最接近反转临界，缩小最明显。

因此 **EA(HSE) 与 IP(HSE) 同等可信**，可直接进报告。

另：PBE 的 12×12×4 网格没有落在 PBE 价带顶上（Sn2Sb2Te5：本次 E_g 0.170，28×28×7 密网格为 0.216 eV），PBE 一列的 EA 有约 0.05 eV 偏差；主结果用 HSE。

### 6. 芯能级核对：ICORELEVEL 不可用，改用芯区静电势（已完成）

#### 6.1 ICORELEVEL 方案失败

按计划尝试用 `ICORELEVEL = 1` 输出 Te 4d 芯能级以独立校验谷移动趋势，实测该构建**不输出芯能级本征值**：

| 测试 | VASP | SOC | ICORELEVEL | OUTCAR 里的 core 行 |
|---|---|---|---|---|
| Pb2Sb2Te5 体相 | 6.6.0 | 有 | 1 | 仅“Core level calculations are selected” |
| 同结构粗网格 | 6.6.0 | 无 | 1 | 同上，仍无数值 |

在 SOC 与非 SOC 下均无本征值表，`ICORELEVEL = 2` 的测试未完成（作业排队）。该方案不可行，相关作业已全部取消。

#### 6.2 改用 OUTCAR 的芯区静电势 V_core

每个 VASP OUTCAR 都会打印 `average (electrostatic) potential at core`（各原子芯区静电势，与 ICORELEVEL 无关），可直接用作芯区参考。取四个材料体相中 5 个 Te 位点的 V_core，按到中心平面的距离分成三组：

| 分组 | 原子序号 | 归一化 z | 距中心距离 |
|---|---|---|---|
| **中心 Te** | 7 | 0.000 | 0 Å |
| **内层 Te**（邻 A 位 Pb/Sn） | 5, 6 | 0.217 / 0.783 | 3.74 Å |
| **外层 Te**（邻 B 位 Sb/Bi） | 3, 4 | 0.421 / 0.567 | 7.34 Å |

对应的 E_VBM：Sb 系用体相 OUTCAR 的 `val. band max`（Sn2Sb2Te5 6.7227、Pb2Sb2Te5 6.2470 eV），Sn2Bi2Te5 用 6.2864 eV，**Pb2Bi2Te5 用路径 VBM 5.5972 eV**（其网格 VBM 5.5907，差 6.5 meV）。

**E_VBM − V_core(Te)（eV）**

| 材料 | 计算 | E_VBM | 中心 Te V_core | E_VBM−V_c,中心 | 内层 V_core | E_VBM−V_c,内层 | 外层 V_core | E_VBM−V_c,外层 |
|---|---|---|---|---|---|---|---|---|
| Sn2Sb2Te5 | PBE | 6.7620 | −87.7239 | 94.4859 | −87.7853 | 94.5473 | −87.9858 | 94.7478 |
| Sn2Sb2Te5 | HSE | 6.7227 | −83.8399 | 90.5626 | −83.9130 | 90.6357 | −84.2166 | 90.9393 |
| Sn2Bi2Te5 | PBE | 6.4511 | −87.8989 | 94.3500 | −87.8630 | 94.3141 | −88.0524 | 94.5035 |
| Sn2Bi2Te5 | HSE | — | 缺 | — | 缺 | — | 缺 | — |
| Pb2Sb2Te5 | PBE | 6.2720 | −87.8149 | 94.0869 | −87.9868 | 94.2588 | −88.2673 | 94.5393 |
| Pb2Sb2Te5 | HSE | 6.2470 | −83.9237 | 90.1707 | −84.1085 | 90.3555 | −84.4948 | 90.7418 |
| Pb2Bi2Te5 | PBE | 5.5972 | −88.1405 | 93.7377 | −88.1561 | 93.7533 | −88.4990 | 94.0962 |
| Pb2Bi2Te5 | HSE | — | 缺 | — | 缺 | — | 缺 | — |

注：HSE 的 V_core 绝对值比 PBE 高约 3.7–4.4 eV（泛函相关常数），**只能比较同一泛函下的变化量**。

#### 6.3 与真空对齐 IP 变化的对比

芯区对齐的电离能变化 ΔIP_core = −Δ(E_VBM − V_core)：

| 取代方向 | 基准 | 中心 Te | 内层 Te | 外层 Te | 全 Te 平均 | **真空对齐 ΔIP** |
|---|---|---|---|---|---|---|
| Sn→Pb（Sb 系） | PBE | +0.3990 | +0.2885 | +0.2085 | +0.2787 | **+0.2141** |
| Sn→Pb（Sb 系） | **HSE** | +0.3919 | +0.2802 | **+0.1975** | +0.2694 | **+0.2141** |
| Sn→Pb（Bi 系） | PBE | +0.6123 | +0.5608 | +0.4073 | +0.5097 | **+0.2625** |
| Sb→Bi（Sn 系） | PBE | +0.1359 | +0.2332 | +0.2443 | +0.2183 | **+0.3110** |
| Sb→Bi（Pb 系） | PBE | +0.3492 | +0.5055 | +0.4431 | +0.4493 | **+0.3594** |

**结论：**

1. **四个取代方向的芯区对齐变化与真空对齐变化全部同号**（都为正，即 IP 都增大），芯区核对支持真空对齐的定性趋势。
2. **大小：外层 Te 基准最接近真空对齐。** Sn→Pb（Sb 系）HSE 下外层 Te 给 +0.1975 eV，真空给 +0.2141 eV，**只差 16 meV**（PBE 下 +0.2085，差 6 meV）。中心 Te 基准系统性偏大约 1.8–2 倍，说明用单一位点的芯区势不能代表整个 slab 的宏观静电势。
3. **Sb→Bi 方向的偏差较大**：外层 Te 给 +0.244（Sn 系）/ +0.443（Pb 系），真空给 +0.311 / +0.359，比值 0.79 / 1.23。说明 Bi 取代时表面偶极与位点局部势的贡献比 Sn→Pb 更显著，但不足以改变符号。
4. **PBE 的 V_core 可以作为 HSE 的替代**：Sn→Pb（Sb 系）方向，PBE 与 HSE 的 ΔIP_core 相差仅 **7.1 meV（中心 Te）/ 11.0 meV（外层 Te）/ 9.3 meV（全 Te 平均）**。

#### 6.4 为什么 Bi 系只能用 PBE 的 V_core

两个 Bi 材料的 `bulk_HSE_SOC/OUTCAR` **缺失 `average (electrostatic) potential at core` 段**（同时缺 `val. band max`、`E-fermi` 等 SCF 后段落，但保留了 `General timing`），怀疑与当时 hf `/public` 盘写满（见 7 节）导致 OUTCAR 写入不完整有关；Sb 系两个 HSE 的 OUTCAR 完整。由于 6.3 已证明 PBE 与 HSE 的 ΔIP_core 只差约 10 meV，Bi 系用 `bulk_PBE_SOC` 的 V_core 是可靠的替代，且四材料的 PBE 数据是在同一批、同一参数下算的，横向可比。

#### 6.5 局限

- 芯区静电势对**同一种元素**（Te）才可比；本工作四个材料的 Te 用同一 POTCAR，满足条件。
- 芯区对齐仍受表面偶极影响（芯区势在 slab 内部，而真空在 slab 外），因此它**不是**真空对齐的独立替代，而是一个"内部参考"的交叉校验：两者同号支持结论，偏差量反映表面偶极与位点局部势的大小。
- 单一位点（尤其中心 Te）不能代表宏观平均，报告主结果仍以**真空对齐 + slab_2NL** 为准。

### 7. hf 共享盘写满导致后处理中断（已清理）

执行 `analyze_workfunction.py` 时 hf 的 `/public` 文件系统 100% 满（200 G / 200 G），VASP 与 python 均无法写文件。清理了本项目产生的可再生派生文件：`WAVECAR`（2 个）、`vasprun.xml`（20 个）、`PROCAR`（19 个）、以及已废弃的 `bulk_PBE_SOC_icore` 目录（4 个，芯能级方案无产出）。`~/wf13` 由 7.5 GB 降至 1.8 GB，后处理恢复正常。**LOCPOT / OUTCAR / EIGENVAL 等分析所需文件全部保留。**

## 谷的绝对位置（`谷绝对位置.csv/.json`、`替换引起的谷移动.csv`）

由 `脚本/valley_alignment.py` 生成：把 HSE+SOC 路径能带上的价带谷（局部极大）按轨道份额分为 **S 谷**（A-s > A-p+B-p，A 位 ns–Te 5p 反键）和 **P 谷**（阳离子 p ≥ 25%），用 slab_2NL + 体相 IP 换算到真空零点：E_abs = −IP + (E − E_VBM)。

| 材料 | IP 基准 | P 谷 (k, eV) | S 谷 (k, eV, A-s) | ΔE_SP | CBM (Γ) |
|---|---|---|---|---|---|
| Sn2Sb2Te5 | HSE 4.597 | Γ, −4.597 | A–L 0.12, −4.780, 23% | −183 meV | −4.461 |
| Sn2Bi2Te5 | HSE 4.907 | Γ–A 0.14, −4.986 | **A–L 0.67, −4.907**, 25% | **+78 meV** | −4.771 |
| Pb2Sb2Te5 | HSE 4.810 | Γ, −4.810 | Γ–M 0.30, −5.167, 10% | −357 meV | −4.745 |
| Pb2Bi2Te5 | HSE 5.163（路径修正） | Γ–A 0.29, −5.163 | Γ–M 0.28, −5.384, 12% | −221 meV | −5.049 |

**四材料全部为 HSE 基准，无“临时”标注。**

替换效应（同一 IP 基准才可比）：

| 替换 | 基准 | P 谷移动 | S 谷移动 | ΔE_SP 变化 |
|---|---|---|---|---|
| Sn→Pb（Sb 系） | HSE | **−0.214 eV** | **−0.387 eV** | −174 meV |
| Sn→Pb（Bi 系） | HSE | **−0.178 eV** | **−0.477 eV** | −299 meV |
| Sb→Bi（Sn 系） | HSE | **−0.389 eV** | **−0.128 eV** | +261 meV |
| Sb→Bi（Pb 系） | HSE | **−0.353 eV** | **−0.218 eV** | +136 meV |

可写的观察（供报告取舍）：

1. **Sn→Pb 使两类价带谷都相对真空下沉，且 S 谷下沉约为 P 谷的 1.8–2.7 倍**（Sb 系 0.39 vs 0.21 eV；Bi 系 0.48 vs 0.18 eV）。
2. **Sb→Bi 同样使两类谷都下沉，但以 P 谷为主：P 谷下沉 0.35–0.39 eV，S 谷只下沉 0.13–0.22 eV，因此 ΔE_SP 增大**（+136～+261 meV）。
3. **Sn2Bi2Te5 是唯一 S 谷位于价带顶（ΔE_SP = +78 meV）的材料**，其余三材料价带顶都是 P 谷。
4. 因此两种取代都让两类价带谷相对真空下沉，区别在于**主要作用在哪一类谷**：A 位 Sn→Pb 主要拉低 S 谷，B 位 Sb→Bi 主要拉低 P 谷，所以二者对 ΔE_SP 的效果相反（前者减小、后者增大）。不要写成“对谷的作用方向相反”——两类谷的移动方向始终是下沉。

边界：
- 真空对齐包含表面偶极（见第 6 节，芯能级核对未做成）。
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
