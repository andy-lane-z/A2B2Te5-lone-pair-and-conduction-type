# 14 论点证据链与本地补算清单（2026-12-19）

本目录只做两件事：
1. 把论文主线逐句拆开，列出**仓库里已有的证据**（数值、文件路径、可复现脚本）；
2. 列出**还需要在本地（HanHai / 原 AMSET 集群）计算的项目**，写清输入在哪、怎么算、输出放哪、怎么判读。见 [本地补算任务单.md](本地补算任务单.md)。

本目录**没有运行任何 DFT**。所有数字由 `脚本/verify_thread_evidence.py` 从仓库已有文件重新算出：

```bash
python 14_论点证据链与本地补算清单_20261219/脚本/verify_thread_evidence.py .
```

（需要 numpy；输出写入 `结果/`，共 9 个 CSV 和 `证据汇总.json`。）

文献核查见 [文献核查.md](文献核查.md)。

---

## 论点（本轮定稿的主线）

> In layered A₂B₂Te₅ both cations carry electronically active s² lone pairs (cation s–Te p states account for ~75–80% of the antibonding interactions near the valence-band top). In the static structure, however, only the cation next to the van der Waals gap expresses its lone pair stereochemically, because its Te environment is asymmetric (terminal Te1 vs bridging Te2). This B site hosts acceptor antisites that make the compounds p-type. Holes are also the more favourable carriers (1.6–3.8× higher power factor than electrons at 10²⁰ cm⁻³), and the strongly polar lattice screens the charged antisites, so this self-doping costs little mobility. The A cation (Sn > Pb) then sets the hole mobility.

按句拆成 C1–C6。材料顺序：Sn₂Sb₂Te₅ / Sn₂Bi₂Te₅ / Pb₂Sb₂Te₅ / Pb₂Bi₂Te₅（另有说明除外）。

## 证据表

| # | 论点 | 已有证据（数值） | 来源文件 → 本目录结果 | 状态 | 还要算什么 |
|---|---|---|---|---|---|
| C1 | 两个阳离子都有电子上活跃的 s² 孤对 | LOBSTER：价带顶以下 1 eV 窗口内反键 COHP 中，阳离子 s–Te p 占 **80.9 / 79.9 / 80.2 / 74.5 %**；0.5 eV 窗口 **70.6 / 78.7 / 74.3 / 66.4 %**。每键 s–p 反键在每个化合物内都给出 **Sn > Sb > Pb > Bi**（Sn>Sb、Sn>Bi、Sb>Pb、Pb>Bi）。COGITO Mulliken s：Sn 1.90–1.91 < Pb 1.96 ≈ Sb 1.96 < Bi 1.98；s 能级 Sn −9.9…−10.0、Pb −11.4…−11.5、Sb −12.3…−12.5、Bi −14.0…−14.2 eV。稳健结论：Sn 最活跃、Bi 最弱，Sb 与 Pb 居中（两者先后随指标而变） | `13_…/03_轨道分解COHP/<m>/lambda_1.00/COHPCAR.lobster.gz`、`06_…/结果/<m>/all_atoms.json` → `结果/01_*.csv`、`03_*.csv` | **支持**。限制：PBE 无 SOC；0.2 eV 窗口只有 5–7 个能量格点，不可用 | L0-1 细能量网格；L0-2 SOC 下 s 占比 |
| C2 | 静态结构中只有靠近范德华间隙的 B 位立体表达孤对，原因是 Te 环境不对称 | 偏心 δ：B 0.137–0.159 Å，A 0.007–0.018 Å。ELF 不对称 ΔELF（±1 Å，同一套不含半芯 d 的 POTCAR）：B 0.089–0.117，A ≤ 0.009；原混用 POTCAR 的 Bi 值 0.053–0.054 偏低，见注意 9。**位上 s–p 混合（修正孤对模型的判据）**：B 0.099–0.120，A 0.001–0.008（同一化合物内差 13–70 倍）。LOBSTER 键强比：B 短/长 1.63–1.75，A Te2/Te3 1.04–1.08。玻恩电荷各向异性 Z*zz/Z*xx：B 0.48–0.56，A 0.88–1.18。冻结畸变：B 居中能量 +72–96 meV/B，单阱谐振（E(0.5)/E(0)=0.252–0.255），k≈7.5–7.8 eV/Å²，300 K 热振幅 0.058 Å；B 居中后 ΔELF 仍保留 78–86 % | `13_…/01`、`13_…/02/结果.json`、`06_…/all_atoms.json`、`08_介电复核/源数据/<m>/OUTCAR.gz` → `结果/02–05_*.csv` | **“只有 B 位表达”强支持**；**“因为环境”部分支持**（见下方注意 2、3） | L1-1 A 位冻结扫描；L1-2 In³⁺ 替代 ELF 对照；L1-3 λ=0 LOBSTER；L0-3 键价和；L1-4 Pb₂Bi₂Te₅ 设置统一 |
| C3 | B 位容纳受主反位缺陷，使化合物呈 p 型 | 18 个化学势顶点：最低缺陷 A_B ×11、B_Te ×6、B_A ×1；17/18 为 p 型。文献：Evang 2022 有序 PbSbTe 中 Pb_Sb 占优、p 型 | `03_缺陷形成能与PN型数据/<m>.zip` → `结果/08_*.csv` | **定性支持，定量不可靠**：15/18 顶点最低形成能为负（稀释极限失效）；带电缺陷未充分弛豫；72/81 原子超胞不一致 | L2-1 带电反位缺陷重算（用户 2026-12-19 决定本轮不做；论文中 C3 写作 “consistent with”） |
| C4 | 空穴是更有利的载流子 | 10²⁰ cm⁻³、300 K：PF_p/PF_n = **3.78 / 2.31 / 1.64 / 2.97**。Pb 系靠 Seebeck（S_p/S_n 1.35、2.19），Sn 系靠电导（σ_p/σ_n 2.46、2.54） | `05_SOC_AMSET补算/<m>/04_AMSET输运/transport.json` → `结果/07_*.csv` | **支持**。只用比值；绝对 PF 是完美有序晶体的上限 | 无 |
| C5 | 强极性晶格屏蔽带电反位缺陷，自掺杂几乎不损失迁移率 | ε₀(xx) **392 / 358 / 298 / 346**；玻恩电荷面内 Z*xx：B 10.1–11.1（名义 +3），A 6.8–7.9（名义 +2），即 3.4–3.9 倍反常。10²⁰ 空穴：μ_IMP/μ_POP(xx) = **14.7 / 11.7 / 15.1 / 12.5**；10¹⁹ 时 38–162 | `08_介电复核/`、`05_…/transport.json` → `结果/05–07_*.csv` | **支持**，前提是 AMSET 默认 IMP 模型（杂质浓度 = 载流子浓度，电荷 1，无补偿） | L1-5 AMSET 补偿稳健性 |
| C6 | A 阳离子（Sn > Pb）决定空穴迁移率 | 10²⁰ 空穴平均迁移率：Sn **455 / 353** vs Pb **239 / 215** cm²/Vs。BoltzTraP2 电导有效质量 m_c*（10²⁰ 空穴）：Sn 0.110 / 0.134（zz 0.152 / 0.184），Pb 0.161 / 0.159（zz 0.350 / 0.352）。价带顶 0.5 eV 内阳离子 s–p 反键中 A 位占比：Sn 系 64 / 83 %，Pb 系 34 / 58 % | `05_…`、`11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv`、COHPCAR → `结果/01、07、09_*.csv` | **支持（相关性，2 对 2）**；机制：Sn 系空穴更轻，尤其沿 c 轴轻约 2 倍 | 无（L0-2 可补 SOC 下的 A-s 占比） |

### 注意事项（写论文时要照此措辞）

1. **“直接证实”改为“定量给出”。** LOBSTER 是 PBE 无 SOC；1 eV 窗口远宽于输运相关的 0.1–0.3 eV；价带顶的阳离子 s–Te p 反键是所有 s² 碲化物（PbTe、SnTe、Bi₂Te₃）的共性。
2. **单阱谐振和“静态偏心”是对称性决定的。** B 位为 C3v，无反演中心，沿 c 位移不破坏任何对称，λ=0 本来就不是驻点（受力 1.04–1.20 eV/Å）。不要写“二阶 Jahn–Teller 失稳”，也不要把热振幅比较当作新发现。审稿人会给出不需要孤对的解释：端位 Te1 只连 3 个阳离子、欠键，把 B 拉过去（键价规则）。Bi（孤对较弱）偏心反而更大，与此一致。推荐表述：“偏心与孤对极化都是对端位/桥位不对称环境的响应”。
3. **“B 居中后保留 78–86 % 的孤对不对称”需要限定。** 奇部最大值在 λ=0 和 λ=1 都位于 r = 1.2–1.3 Å，即 Te1、Te2 三角面中心附近。端位 Te1 与桥位 Te2 自身电子密度就不同，残余不对称可能部分来自阴离子而不是 B 的孤对。A 位对照不能排除这一点（Te2、Te3 都是 6 配位）。在 L1-2 完成前，写作“B 周围的 ELF 不对称（含不等价 Te 面的贡献）”。
4. **位上 s–p 混合是目前最干净的“立体表达”判据。** COGITO 已有的 `orb-orb dict / s-p / bond_occup`：B 0.099–0.120，A ≤ 0.008，与 ELF、键强比、玻恩电荷各向异性同向。建议论文用它与 ELF 并列，替代把 δ 当孤对量度。
5. **元素与位点的分工（论文的核心表述）。** 电子活性跟元素走（Sn 最强、Bi 最弱）；是否立体表达跟位点走（只有 B 位）；表达幅度在 B 位内只随元素略有变化（同一 POTCAR 下 ELF：Sb 比 Bi 高 5–25 %，位点之间约差 10 倍）；偏心量也不跟孤对强弱（Bi > Sb）。**更正（2026-12-19）**：之前写的“Sb ≈ 2×Bi”是 POTCAR 混用造成的，见注意 9。
6. **键强比的方法差异。** B 短/长键 ICOHP 比：LOBSTER 1.63–1.75，COGITO 2.43–2.85。论文建议引用 LOBSTER。`02_图表/图2重绘_*` 的面板 c 目前用的是 COGITO 数值，如改用 LOBSTER 需重画。层间 Te1···Te1：LOBSTER −0.27…−0.30 eV（净弱成键），COGITO +0.36…+0.39 eV，不要写“层间净反键”。
7. **Pb₂Bi₂Te₅ 的设置与其他三个不同。** `13_…` 中该化合物照抄了 06 源 INCAR：无 IVDW、ISMEAR=−5（其他三个为 IVDW=12、ISMEAR=0）。ELF 和 LOBSTER 不受 D3 影响（几何相同），但 E(λ) 不含 D3 项。见 L1-4。
8. **电荷溢出。** 1.34 / 1.57 / 1.82 / 1.53 %。原设门槛 1.5 %，有三个略超；如改用 2 % 门槛，要在文中写明是事后调整，不要把“未过”直接改成“通过”。
9. **ELF 只能在同一套 POTCAR 之间比较。** `13_…/02_能量与ELF` 用的是 Sb（不含半芯 d）加 Bi_d、Sn_d、Pb_d。Bi_d 把 5d 壳层算进价电子密度，Bi 附近的 ELF 被拉平：t = 1 Å 时 Bi 为 0.053–0.054，换成不含半芯 d 的 Bi 后为 0.089–0.094，峰值从 0.077–0.082 变为 0.133–0.140。A 位换 Sn/Sn_d、Pb/Pb_d 对 B 位没有影响（Sb 化合物 ≤ 0.0003）。数据来自 L1-1 扫描的 dz = 0 点（结构与 λ = 1 逐位相同）和 L1-4，两者都用了不含半芯 d 的 POTCAR。这与任务单第 3 条写的 POTCAR 不同，`07_A位冻结扫描/说明.md` 写的“POTCAR 同 03”也不对。同一 POTCAR 内的比值（λ = 0 保留 78–87 %）不受影响。本地 AI 的 In 对照用 In_d，与 B 不一致，只作量级参考。脚本 `脚本/check_elf_potcar.py`，结果 `结果/10_ELF与POTCAR一致性.csv`。

## 本目录文件

| 文件 | 内容 |
|---|---|
| `脚本/verify_thread_evidence.py` | 复现全部数字（只读仓库文件） |
| `结果/01_价带顶反键来源_窗口.csv` | 0.2 / 0.5 / 1.0 eV 窗口的每胞反键、A/B 位 s–Te p、Te1···Te1、每键值；`reliable` 列标出 0.2 eV 不可用 |
| `结果/02_LOBSTER键比与投影质量.csv` | PBE 带隙、E_VBM−E_F、电荷溢出、B 短/长与 A Te2/Te3 的 ICOHP 比、Te1···Te1 ICOHP |
| `结果/03_阳离子位上s布居与s-p混合.csv` | Mulliken s、位上 s 占据、s 能级、位上 s–p 混合 |
| `结果/04_冻结畸变与ELF核查.csv` | 谐振检验、劲度（能量法与受力法）、热振幅、ELF 保留比例与奇部峰位 |
| `结果/05_玻恩有效电荷.csv` | A、B、Te1、Te2、Te3 的 Z*xx、Z*zz（SOC DFPT） |
| `结果/06_介电常数与Frohlich因子.csv` | ε∞、ε_ion、ε₀、1/ε∞−1/ε₀ |
| `结果/07_输运_p与n对比_300K.csv` | ±10¹⁹、±10²⁰ 的 S、σ、PF、各散射机制迁移率、σzz/σxx |
| `结果/08_缺陷顶点汇总.csv` | 18 个顶点的最低缺陷、类别、形成能、型别 |
| `结果/09_电导有效质量_BoltzTraP2.csv` | 由审计标为可靠的 BoltzTraP2 σ/τ 算出的 m_c*（平均、面内、zz） |
| `结果/10_ELF与POTCAR一致性.csv` | 各次计算的 POTCAR、NELECT，以及 B、A 位沿 c 的 ELF 不对称（`脚本/check_elf_potcar.py`） |
| `结果/证据汇总.json` | C1–C6 的汇总数值 |
| `本地补算任务单.md` | 还需本地计算的项目、输入路径、设置、输出、判读 |
| `文献核查.md` | 已发表工作与本论点的关系 |
