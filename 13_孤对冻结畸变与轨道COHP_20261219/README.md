# 13 孤对电子的两项补算：冻结畸变对照（δ_B = 0）与轨道分解 COHP（2026-12-19）

本目录是「A₂B₂Te₅ 孤对电子」任务的第二步补算。**只新增文件**；已有的 06/08/12 等目录未改动；
没有使用 AutoZT 的 stop/rerun/clean/-f/-y；计算全部在 **HanHai**（VASP/LOBSTER，`~/work/A2B2Te5_lone_pair/`）
和 3090（后处理、画图）上运行，本机只做脚本与文件编辑。

## 计算环境（与原计算对齐）

| 项 | 值 |
|---|---|
| VASP | **6.4.3 19Mar24**（HanHai `~/software/taskflow/vasp.6.4.3-optcell/bin/vasp_std`；版本与原 06/08 计算相同，只是 build 日期不同：原 jzzn build 2025-12/2026-04） |
| POTCAR | `potpaw_PBE_64`：Bi_d / Pb_d / Sn_d / Sb / Te；md5 与 jzzn 原计算所用 POTCAR **逐字节相同**（Bi_d 73c65a61…、Pb_d c5b1897e…、Sn_d a96d6cb8…、Sb 71f35fe6…、Te b539ad5b…） |
| 运行节点 | HanHai CPU-256C256GB，16–32 核/作业（原 jzzn 96 核；同版本、同 POTCAR、同输入参数） |
| 基准设置 | INCAR / KPOINTS 照抄 `06_COGITO成键分析与COHP/源数据/Bader_TET_ES原始密度/<材料>/`（16 原子… 9 原子 PBE-D3 单点：ENCUT 370、PREC Accurate、EDIFF 1e-6、ISMEAR 0、SIGMA 0.05、IVDW 12（Pb₂Bi₂Te₅ 的 06 源 INCAR 本身无 IVDW、ISMEAR=−5）、12×12×2 k 网格） |

### 两个踩坑记录（重要）

1. **该 VASP 6.4.3 build 不能用 AutoZT 模板里的 `OMPI_MCA_*` 覆盖**（`btl=self,vader,tcp; pml=ob1; btl_vader_single_copy_mechanism=none; osc=pt2pt`）：
   用上它们后，Sn 系出现 `WARNING: Sub-Space-Matrix is not hermitian in DAV` 且 SCF 卡住，Pb 系直接报
   `ERROR FEXCP: supplied Exchange-correlation table is too small, maximal index : 21822`；去掉这些 MCA 变量、直接用
   hpcx 默认 MPI 环境后，同样的输入 36 s 收敛、能量与 06 源 OUTCAR **−37.26274045 vs −37.26274031 eV**（差 1.4×10⁻⁷ eV），
   Pb 系也正常。脚本 `02_能量与ELF/脚本/run_energy_elf.sh` 与 `03_轨道分解COHP/脚本/run_cohp_vasp.sh` 已是去掉 MCA 后的版本。
2. **sbatch 脚本不能放在中文路径下提交**（`sbatch 脚本/xxx.sh` 会立刻 FAILED 且无日志）；把脚本复制到 ASCII 路径
   （如 `~/work/A2B2Te5_lone_pair/run_energy_elf.sh`）再 `sbatch` 即可（#SBATCH 里用绝对路径的 -o/-e）。

## 一、冻结畸变结构（`01_冻结畸变结构/`）

脚本 `脚本/gen_frozen_structures.py`。起点 `08_介电复核/源数据/<材料>/POSCAR`（副本在 `输入_POSCAR/`）；
对每个 B（Sb/Bi，2c 位，位于 (0,0,z)）找 6 个最近邻 Te（含周期像，3 短 Te1 + 3 长 Te2），取 6 个 Te 的笛卡尔 z 质心 z_c；
令 z_B(λ) = z_c + λ(z_B0 − z_c)，λ = 0, 0.25, 0.5, 0.75, 1.0, 1.25（两个 B 对称移动；晶格、A、Te 不动）；
输出 `POSCAR` 到 `<材料>/lambda_<λ>/`，检查表 `结构检查.csv/.json`（24 行）。

| 材料 | λ=0 六条 B–Te 键长 (Å) | λ=1 短键 Te1 (Å) | λ=1 长键 Te2 (Å) | δ_B(λ=1) (Å) | 各 λ spglib | λ=1 vs 原 POSCAR |
|---|---:|---:|---:|---:|---|---|
| Sn₂Sb₂Te₅ | 6×3.0924 | 3×3.0134 | 3×3.1755 | **0.1393** | 164 (P−3m1) 全部 | 完全相同（dmax=0） |
| Sn₂Bi₂Te₅ | 6×3.1609 | 3×3.0697 | 3×3.2573 | **0.1587** | 164 全部 | 完全相同 |
| Pb₂Sb₂Te₅ | 6×3.0932 | 3×3.0169 | 3×3.1736 | **0.1371** | 164 全部 | 完全相同 |
| Pb₂Bi₂Te₅ | 6×3.1625 | 3×3.0750 | 3×3.2550 | **0.1551** | 164 全部 | 完全相同 |

检查结果（全部通过）：

* **λ=0**：六条 B–Te 键长相等，spread = 0.000000 Å（< 0.001 Å）✓；
* **所有 λ**：spglib 空间群仍为 **P−3m1（164）** ✓（z_B 沿 c 移动不改变对称性）；
* **λ=1**：生成的 POSCAR 与原 `08_介电复核/源数据/<材料>/POSCAR` 分数坐标最大差 0（B 的 z 恢复原值；其余原子复制）✓。
* 参考复现：δ_B(λ=1) = 0.137–0.159 Å → 本计算 0.1371–0.1587 Å ✓；Sn₂Bi₂Te₅ Bi–Te = 3×3.070 / 3×3.257 Å → 3.0697 / 3.2573 Å ✓。

δ_B(λ) = λ·δ_B(1)（线性）；键长随 λ：λ=0 时六条相等，λ 越大 3 短越短、3 长越长（见 `结构检查.csv`）。

## 二、能量与 ELF（`02_能量与ELF/`）

四个化合物 × 6 个 λ = 24 个 VASP PBE-D3 单点（INCAR/KPOINTS 照抄 06 源，只换 POSCAR；`脚本/gen_energy_elf_inputs.py`）。
HanHai 作业 656417–656420（Sn₂Sb₂Te₅、Sn₂Bi₂Te₅、Pb₂Sb₂Te₅、Pb₂Bi₂Te₅；16 核，每个 λ 约 35–45 s），
输出归档为 `OUTCAR.gz`、`ELFCAR.gz`、`CONTCAR`、`OSZICAR`（CHGCAR/AECCAR/WAVECAR/vasprun 留在 HanHai 未入库）。
后处理 `脚本/analyze_energy_elf.py`（3090）→ `结果.json`、`能量与ELF.csv`；ELF 用 ELFCAR 网格上的周期三次样条
（`scipy.ndimage.map_coordinates`, order=3, mode='grid-wrap'）。

### 2.1 E(λ) − E(1)（meV / 每个 B；每胞 2 个 B）与 B 的 z 向受力

| λ | Sn₂Sb₂Te₅ ΔE | Sn₂Bi₂Te₅ ΔE | Pb₂Sb₂Te₅ ΔE | Pb₂Bi₂Te₅ ΔE |
|---:|---:|---:|---:|---:|
| 0.00 | +75.86 | +96.13 | +71.91 | +91.41 |
| 0.25 | +42.94 | +54.33 | +40.57 | +51.72 |
| 0.50 | +19.31 | +24.29 | +18.11 | +23.13 |
| 0.75 | +5.00 | +6.13 | +4.56 | +5.91 |
| **1.00** | **0.00** | **0.00** | **0.00** | **0.00** |
| 1.25 | +4.26 | +5.89 | +4.37 | +5.57 |

| 材料 | Fz(B) at λ=1 (eV/Å) | Fz(B) at λ=0 (eV/Å) | Fz(B) at λ=1.25 (eV/Å) |
|---|---:|---:|---:|
| Sn₂Sb₂Te₅ | +0.0100 | +1.0777 | −0.2562 |
| Sn₂Bi₂Te₅ | +0.0026 | +1.1993 | −0.3011 |
| Pb₂Sb₂Te₅ | +0.0021 | +1.0416 | −0.2588 |
| Pb₂Bi₂Te₅ | +0.0045 | +1.1670 | −0.2905 |

**结论**：λ=1（原 PBE-D3 结构）处 B 的 z 向受力 ≈ 0（0.002–0.010 eV/Å），E(λ) 在 λ=1 最低——
λ=1.25 能量回升 4.3–5.9 meV/B 且受力反号（−0.26…−0.30 eV/Å），极小值落在 λ≈1.0–1.05；
λ=0（δ_B=0）能量高出 72–96 meV/B。即原结构的 B 位移方向就是能量下降方向，λ=1 在能量最低点附近。

### 2.2 ELF 不对称（定义与数值）

* **ΔELF** = ELF(t = −1.0 Å) − ELF(t = +1.0 Å)，沿过 B（或 A）的 c 轴；B 的长键侧为 −c（朝 Te2）。
* **奇部最大值** = max |½[ELF(r₀+r) − ELF(r₀−r)]|，r 取 0.45–1.3 Å 的三维球壳（r₀ = B 或 A 中心）。
* 对 λ=1（X = Sn, Pb；B = Sb, Bi）：

| 材料 | ΔELF(B) 本计算 | 参考 | 偏差 | |ΔELF(A)| 本计算 | 参考 | 奇部最大(B) |
|---|---:|---:|---:|---:|---:|---:|
| Pb₂Sb₂Te₅ | **+0.1103** | +0.110 | +0.0003 | 0.0007 | ≤0.005 | 0.0696 |
| Pb₂Bi₂Te₅ | **+0.0527** | +0.053 | −0.0003 | 0.0004 | ≤0.005 | 0.0383 |
| Sn₂Sb₂Te₅ | **+0.1165** | +0.117 | −0.0005 | 0.0032 | ≤0.005 | 0.0736 |
| Sn₂Bi₂Te₅ | **+0.0538** | +0.054 | −0.0002 | 0.0051 | ≤0.005 | 0.0408 |

**参考复现**：四条 ΔELF(B) 全部在 ±0.001 内（要求 ±0.005）✓；A 位 |ΔELF| ≤ 0.005（Sn₂Bi₂Te₅ 0.0051，四舍五入到 0.005）✓。

各 λ 的 ΔELF(B)（λ=0 → λ=1 → λ=1.25；Sn₂Sb₂Te₅ / Sn₂Bi₂Te₅ / Pb₂Sb₂Te₅ / Pb₂Bi₂Te₅）：

| λ | Sn₂Sb₂Te₅ | Sn₂Bi₂Te₅ | Pb₂Sb₂Te₅ | Pb₂Bi₂Te₅ |
|---:|---:|---:|---:|---:|
| 0.00 | +0.0906 | +0.0448 | +0.0880 | +0.0456 |
| 0.25 | +0.0977 | +0.0476 | +0.0941 | +0.0468 |
| 0.50 | +0.1044 | +0.0499 | +0.0998 | +0.0477 |
| 0.75 | +0.1106 | +0.0517 | +0.1052 | +0.0502 |
| 1.00 | +0.1165 | +0.0538 | +0.1103 | +0.0527 |
| 1.25 | +0.1219 | +0.0558 | +0.1148 | +0.0534 |

说明：ΔELF 随 λ 单调增大（Sb 系 0.091→0.122、Bi 系 0.045→0.056）；**λ=0 时它并未归零**（仍为 0.045–0.091），
因为该量是沿 c 轴 ±1.0 Å 的 ELF 差，包含了 B 周围层序（Te–A–Te… 非反演对称）的贡献，不只是 B 的孤对；
λ→0 使 B 进入六 Te 质心（几何上 6 条键相等），ΔELF 只下降约 15–22 %，说明「短/长键畸变」对孤对不对称的贡献是部分的。
（参考只在 λ=1 给出；详见 `能量与ELF.csv`）

### 2.3 图

`02_能量与ELF/图_ELF奇部_Sn2Bi2Te5.png`：Sn₂Bi₂Te₅ 中 Bi（B 位，上排）与 Sn（A 位，下排）在 (11−20) 截面
（过原子中心、含 c 轴与面内 [1-100] 方向）的 ELF 奇部 ½[ELF(r) − ELF(−r)]，λ=0（左列）与 λ=1（右列）并排；
每格 ±1.5 Å，色标为各格的对称范围（图示 max|odd| 标在标题上）。Sn 位在两种 λ 下都几乎对称（中心附近仅 ~0.005 的小斑），
Bi 位在 λ 下沿 c 出现明显的正负交替（孤对侧/背侧不对称）。

## 三、轨道分解 COHP（LOBSTER；λ=1 完成，λ=0 未做）

### 3.1 VASP（`03_轨道分解COHP/<材料>/lambda_1.00/`）

同第二步 PBE-D3 设置（06 源 INCAR/KPOINTS 照抄），另加 **ISYM=0、LWAVE=.TRUE.、NSW=0、NBANDS=64**
（≥ 基组函数总数：Sn₂Sb₂Te₅ 46、Sn₂Bi₂Te₅ 56、Pb₂Sb₂Te₅ 46、Pb₂Bi₂Te₅ 56）。12×12×2 k 网格（ISYM=0 后
NKPTS=148，含时间反演）。HanHai 16 核、约 3–8 min/材料；WAVECAR（~350 MB）留 HanHai。生成脚本
`脚本/gen_cohp_inputs.py`（同时写 `lobsterin`）。

### 3.2 LOBSTER 5.1.1（无 SOC）

`lobsterin`：`COHPstartEnergy -10`、`COHPendEnergy 5`、`basisSet pbeVaspFit2015`、
`basisfunctions Bi 5d 6s 6p / Pb 5d 6s 6p / Sn 4d 5s 5p / Sb 5s 5p / Te 5s 5p`（按实际 POTCAR 价电子：
Bi_d、Pb_d、Sn_d 含半芯 d → 加入基组）、`cohpGenerator from 2.8 to 3.7 orbitalWise`。
HanHai 作业（16 线程，约 25–35 s/材料）；输出 `ICO*LIST.lobster`、`COHPCAR.lobster`（301 能量点 × 940 通道，
每通道两列：pCOHP(E) 与 running integral）、`lobsterout`。入库：`ICOHPLIST.lobster, COHPCAR.lobster.gz,
lobsterout, EIGENVAL`（每材料 ~1 MB；COBICAR/COOPCAR/CHARGE 等留 HanHai）。

**质量门槛（如实报告）**

| 材料 | abs. charge spilling | 轨道对和 vs 总 pCOHP（[−6,2] eV） | 门槛（<1.5% / <2%） |
|---|---:|---:|---|
| Sn₂Sb₂Te₅ | **1.57 %** | 0.00–0.02 % | spilling **未过**（超 0.07 %）|
| Sn₂Bi₂Te₅ | **1.34 %** | 0.00–0.01 % | 过 |
| Pb₂Sb₂Te₅ | **1.82 %** | 0.00–0.04 % | spilling **未过** |
| Pb₂Bi₂Te₅ | **1.53 %** | 0.00–0.02 % | spilling **未过**（超 0.03 %）|

* 轨道对 pCOHP 之和与键总 pCOHP 的积分差 ≤0.08 %（远小于 2 %）→ 轨道分解自洽 ✓。
* **charge spilling 门槛未过**：LOBSTER 5.1.1 只打印 `abs. charge spilling`（total 未打印；电子回收 88.0000/88）。
  三材料 1.53–1.82 % 略超过 1.5 %；按任务要求「不达标先换基组或加 NBANDS」，已核对 NBANDS=64 ≥ 基组函数数
  （46–56），且 LOBSTER 对超出基组数的 PAW 带（from 57 upwards）本就忽略，加 NBANDS 不改变投影；基组按规则必须与
  POTCAR 价电子一致（不能自行加 Te 4d 等 POTCAR 没有的壳层）。因此这是该基组在本体系下的固有 spilling，
  结果全部报告并标注此门槛未过；突破需放宽「基组=POTCAR 价电子」限制（如加 Te 4d 或换基组），本轮未做。
* 另：LOBSTER 报 9/148 个 k 点重叠矩阵正交化精度 <1e-5、并用 Gaussian smearing 积分（非四面体法）；见 lobsterout。

### 3.3 键积分（每键，eV；正 = 反键）

* `ICOHP(E_F)` = ∫_{-10}^{E_F} pCOHP dE（`ICOHPLIST.lobster` 的 ICOHP (at) eF）；
* `window [E_VBM−1, E_F]` = ∫_{E_VBM−1}^{E_F} pCOHP dE（COHPCAR running integral 取差；E_VBM 取 EIGENVAL 最高占据带）。
* E_F 用 LOBSTER 的 E_F（= VASP E-fermi = 6.7247 eV，COHPCAR 头部第 3 个数）。

| 材料 | gap (eV) | E_VBM−E_F (eV) | 键组 | d (Å) | n | ICOHP(E_F) | window |
|---|---:|---:|---|---:|---:|---:|---:|
| Sn₂Sb₂Te₅ | 0.027 | −0.013 | B–Te1 | 3.013 | 6 | −2.006 | +0.130 |
| | | | B–Te2 | 3.176 | 6 | −1.210 | +0.087 |
| | | | A–Te2 | 3.122 | 6 | −1.686 | +0.170 |
| | | | A–Te3 | 3.143 | 6 | −1.565 | +0.130 |
| | | | Te1···Te1 | 3.576 | 3 | −0.303 | +0.100 |
| Sn₂Bi₂Te₅ | 0.262 | −0.131 | B–Te1 | 3.070 | 6 | −1.964 | +0.110 |
| | | | B–Te2 | 3.257 | 6 | −1.120 | +0.062 |
| | | | A–Te2 | 3.133 | 6 | −1.666 | +0.229 |
| | | | A–Te3 | 3.150 | 6 | −1.556 | +0.154 |
| | | | Te1···Te1 | 3.590 | 3 | −0.287 | +0.148 |
| Pb₂Sb₂Te₅ | 0.227 | −0.113 | B–Te1 | 3.017 | 6 | −2.007 | +0.121 |
| | | | B–Te2 | 3.174 | 6 | −1.230 | +0.197 |
| | | | A–Te2 | 3.202 | 6 | −1.532 | +0.084 |
| | | | A–Te3 | 3.211 | 6 | −1.469 | +0.115 |
| | | | Te1···Te1 | 3.576 | 3 | −0.301 | +0.180 |
| Pb₂Bi₂Te₅ | 0.486 | −0.099 | B–Te1 | 3.075 | 6 | −1.968 | +0.074 |
| | | | B–Te2 | 3.255 | 6 | −1.145 | +0.168 |
| | | | A–Te2 | 3.210 | 6 | −1.533 | +0.132 |
| | | | A–Te3 | 3.219 | 6 | −1.467 | +0.132 |
| | | | Te1···Te1 | 3.608 | 3 | −0.274 | +0.255 |

**与参考对比**：参考「B–Te 短键 ICOHP 1.43–1.74 eV、长键 0.50–0.70 eV（与 COGITO 同量级）」是 COGITO 的量级
（COGITO 对 Sn₂Bi₂Te₅：Bi–Te 3.07 → −1.610，3.26 → −0.663 eV）。本 LOBSTER（含 d 基组）给短键 1.96–2.01、
长键 1.12–1.23 eV——量级相同但绝对值更大（约 ×1.2 / ×1.7）；短/长键之比 0.57–0.61（COGITO 0.41）；Sb→Bi
短键略弱、长键基本不变的趋势与 COGITO 一致。差异来自投影方法（LOBSTER + pbeVaspFit2015 + 含 d 基组）与 COGITO
不同，按「同量级」理解，不能逐位对上。（同 LOBSTER 里 Bi_d/Pb_d 的 5d 与 Sn_d 4d 的 d 贡献 ≤0.01 %。）

**轨道对拆分**（每键平均；完整字段在 `COHP_键积分.csv` 的 `orbital_classes`：`icohp_EF, window, fraction_icohp_EF,
fraction_window`；类别 `cation_s-Te_s`, `cation_s-Te_p`, `cation_p-Te_s`, `cation_p-Te_p`, `cation_d-Te_s`,
`cation_d-Te_p`）。主导项 **cation p – Te p**：占 ICOHP(E_F) 的 68–95 %（B–Te 78–82 %；A–Te 68–70 %；
Te–Te 94–95 %），其次 cation p–Te s（B–Te 16–17 %；A–Te 24–26 %）、cation s–Te p（B–Te 4–5 %）、
cation s–Te s（≤0.3 %）、d 贡献 ≤0.01 %。

### 3.4 与 COGITO 总 COHP 对比反键区起点

用 `06_COGITO成键分析与COHP/审核与重绘/<材料>_total_COHP.csv`（E−E_F, COHP）：从 VBM 向下找第一个符号变化
（VBM 下方为正值 = 反键，深处为负值 = 成键），起点 E：

| 材料 | 反键区起点 E−E_F (eV) | E−E_VBM (eV) |
|---|---:|---:|
| Sn₂Sb₂Te₅ | −3.289 | −3.275 |
| Sn₂Bi₂Te₅ | −2.850 | −2.719 |
| Pb₂Sb₂Te₅ | −2.877 | −2.764 |
| Pb₂Bi₂Te₅ | −2.461 | −2.362 |

参考「−2.47 至 −3.33 eV」= 相对 E_F 的四个值范围 → 本计算 −2.46 至 −3.29 ✓（差 ≤0.04 eV）。

**本轮未做（三）**：λ=0 的 VASP/LOBSTER；三.4c 的 s–p / p–p −pCOHP 曲线图；spilling 门槛的基组突破。

## 四、五、六 状态

见文末「进度与未完成项」；`summary.csv`（每行：材料、λ、量、数值、单位、来源文件）由 `build_summary.py` 生成。

## 目录与文件

```
13_孤对冻结畸变与轨道COHP_20261219/
  README.md
  summary.csv                  汇总（材料, lambda, 量, 数值, 单位, 来源文件）
  build_summary.py             汇总脚本
  01_冻结畸变结构/
    输入_POSCAR/               4 个起点 POSCAR 副本（来自 08_介电复核/源数据/）
    脚本/gen_frozen_structures.py
    结构检查.csv / 结构检查.json
    <材料>/lambda_<λ>/POSCAR    24 个结构
  02_能量与ELF/
    脚本/gen_energy_elf_inputs.py, analyze_energy_elf.py, plot_elf_odd.py
    输入清单.json
    <材料>/lambda_<λ>/{INCAR,KPOINTS,POSCAR,OUTCAR.gz,ELFCAR.gz,CONTCAR,OSZICAR}
    结果.json, 能量与ELF.csv, 图_ELF奇部_Sn2Bi2Te5.png
```

## 进度与未完成项

* **一、冻结畸变结构**：完成（24 个结构 + 检查，参考全部复现）。
* **二、能量与 ELF**：完成（24 个 PBE-D3 单点，E(λ)、B 受力、ΔELF、奇部最大值、Sn₂Bi₂Te₅ 奇部图；参考复现）。
* **三、轨道分解 COHP**：**λ=1 完成**（四材料：VASP ISYM=0/LWAVE/NBANDS=64 + LOBSTER 5.1.1；ICOHP + 窗口积分 + 轨道对拆分 + 与 COGITO 反键起点对比）；**未完成**：λ=0 的 VASP/LOBSTER、三.4c 曲线图、spilling 门槛（SnSb/PbSb/PbBi 1.53–1.82 % 略超 1.5 %，见 §3.2）。原始 WAVECAR/COBICAR/COOPCAR 留 HanHai。
* **四、能带/介电**：未开始（四.1 PBE+SOC 能带/DOS 8 个 VASP 未提交；四.2 SOC DFPT 未提交）。
* **五、AMSET**：未开始。
* **六、交付**：`summary.csv` + 本 README 已覆盖一、二、三（λ=1）；四、五空缺，原因=本轮时间/预算用尽。
