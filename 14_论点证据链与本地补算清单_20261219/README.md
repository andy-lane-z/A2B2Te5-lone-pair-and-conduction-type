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

现状、全仓库数据的分类索引和关键数值表见 [`15_论文数据总览_20261221/`](../15_论文数据总览_20261221/README.md)（2026-12-21）。

---

## 论点（本轮定稿的主线）

**2026-12-20 按 L4-1 改写。** 旧版写的是“只有 B 位表达，因为 Te 环境不对称”，并把 C5、C6 放进主线。L4-1 的位点互换说明表达跟位点走、不跟元素走，所以主线改成“活性跟元素、表达跟位点”两条线。旧版全文见本节末尾。

> **更正（2026-12-29，用户已定）：导电类型的统计改为 12/18 为 p 型。** 旧值“17/18、唯一的 n 型顶点在 Pb₂Bi₂Te₅”作废：旧统计把每个电荷态的浓度分别封顶在位点密度，同一个位点会被重复计数。形成能没有改，按位点互斥占据重算后：Sn₂Sb₂Te₅ 5/5、Sn₂Bi₂Te₅ 3/4、Pb₂Sb₂Te₅ 3/5、Pb₂Bi₂Te₅ 1/4 为 p 型。最低缺陷不变（A_B ×11、B_Te ×6、B_A ×1）。结果对有效质量和位点数不敏感；带隙改 ±0.03 eV 得 12–13，±0.05 eV 得 11–13；800 K 冻结缺陷得 11。15/18 个顶点的最低形成能为负，只能定性。数据包、图 e 和下文已全部更新；旧数据包和旧图在 `归档_勿用/20261229_缺陷统计重复计数/`，不要引用。脚本 `脚本/recheck_conduction_type.py`（对照）、`脚本/rebuild_defect_packages.py`（重建数据包），结果 `结果/20_导电类型_位点互斥重算.csv`。

**2026-12-21 补导电类型与实验对照。** 用户的实验样品中只有两个 Bi 化合物是九层相（`实验对照_20261221/README.md`）。计算中 Sn₂Bi₂Te₅ 4 个化学势顶点里 3 个为 p 型，Pb₂Bi₂Te₅ 4 个里 3 个为 n 型；实验中 Sn₂Bi₂Te₅ 为 p 型、Pb₂Bi₂Te₅ 为 n 型，与此一致。所以一句话的后半句从“主导受主带一个表达的孤对”扩成导电类型，并接上实验。热导仍不进主线（等 L5）。

**2026-12-27 补散射（用户定）。** 相同 τ 的 1.9–5 倍后面加了一句：计入散射后空穴优势仍在（AMSET，1.8–3.9 倍），以极性光学声子散射为主。依据：POP 占总散射率（按 1/μ 拆分，三个方向平均）空穴 70 / 68 / 75 / 68 %、电子 80 / 81 / 82 / 81 %（10²⁰ cm⁻³，300 K，`结果/12_AMSET致密网格复核_逐个计算.csv`）。

一句话：

> 短版：活性跟元素走、表达跟位点走：两种阳离子活跃的 s² 孤对让价带成为更好的空穴通道，而表达孤对的 B 位正是决定导电类型的反位缺陷所在之处。
>
> 中文：A₂B₂Te₅ 中两种阳离子的 s² 孤对都是电子上活跃的，它们与 Te p 的反键态构成色散较大的价带顶，所以在相同弛豫时间下空穴的功率因子比电子高 1.9–5 倍，计入声子和电离杂质散射后仍高 1.8–3.9 倍（以极性光学声子散射为主）；孤对是否立体表达则由位点决定：靠近范德华间隙的 B 位让任何 s² 阳离子表达，A 位不让；与此一致，在两个 Bi 化合物中，A、B 互换一对比把 Bi 换成尺寸相近、没有孤对的 La³⁺ 时多花 0.22–0.30 eV。导电类型由反位受主与施主的竞争决定，最常见的最低能缺陷是受主 A_B，它本身带着一个表达的孤对。计算中 18 个化学势顶点有 12 个为 p 型：Sn₂Bi₂Te₅ 以 p 型为主（3/4），Pb₂Bi₂Te₅ 以 n 型为主（3/4）；实验中九层相的两个样品 Sn₂Bi₂Te₅ 为 p 型、Pb₂Bi₂Te₅ 为 n 型，与此一致。
>
> English: In layered A₂B₂Te₅ the s² lone pairs of both cations are electronically active and form a dispersive cation-s–Te-p antibonding valence band, so holes give a 1.9–5× higher power factor than electrons at equal relaxation time, and still 1.8–3.9× higher with phonon and ionized-impurity scattering included, where polar optical phonons dominate. Whether a lone pair is stereochemically expressed is set by the site, not the element: the B site next to the van der Waals gap switches expression on for any s² cation. Consistent with this, in the two Bi compounds exchanging an A–B cation pair costs 0.22–0.30 eV more than when Bi is replaced by La³⁺, a cation of similar size without a lone pair. The conduction type is set by the balance of antisite acceptors and donors, and the most common lowest-energy defect, the acceptor A on the B site, carries an expressed lone pair. The defect model is p-type at 12 of 18 chemical-potential limits: mostly p-type for Sn₂Bi₂Te₅ (3 of 4) and mostly n-type for Pb₂Bi₂Te₅ (3 of 4). Consistently, of the two compounds obtained in the nonuple phase, Sn₂Bi₂Te₅ is p-type and Pb₂Bi₂Te₅ is n-type.

段落版（引言或摘要用）：

> In layered A₂B₂Te₅ both cations carry electronically active s² lone pairs: cation s–Te p states account for 74–81% of the antibonding COHP within 1 eV of the valence-band top. Whether a lone pair is stereochemically expressed is set by the site rather than by the element. The B site next to the van der Waals gap, bonded to terminal Te1 on one side and bridging Te2 on the other, switches expression on for any s² cation: Sn or Pb placed on the B site develop a lone-pair lobe (1.02 and 0.72 times that of the native Sb and Bi in Sn₂Sb₂Te₅ and Pb₂Bi₂Te₅), Sb or Bi placed on the A site lose theirs, and closed-shell Ca²⁺, Cd²⁺, In³⁺, Sr²⁺, Y³⁺ and La³⁺ show none on either site, even where they off-centre. Bi is held on the B site: exchanging neighbouring A and B cations costs 0.15 and 0.19 eV per pair in Sn₂Bi₂Te₅ and Pb₂Bi₂Te₅ (PBE-D3 with SOC), whereas it lowers the energy by 0.08 and 0.11 eV when that Bi is replaced by La³⁺, a closed-shell cation of similar size. No such difference is found for Sb. This preference is consistent with a lone pair that is expressed only on the B site, and it disfavours the donor antisite, Bi on the A site. The most common lowest-energy defect (11 of 18 chemical-potential limits) is the acceptor A on the B site, which carries an expressed lone pair. The balance of antisite acceptors and donors makes the defect model p-type at 12 of the 18 limits: mostly p-type for Sn₂Bi₂Te₅ (3 of 4) and mostly n-type for Pb₂Bi₂Te₅ (3 of 4). Consistently, of the two compounds obtained in the nonuple phase, Sn₂Bi₂Te₅ is p-type (1.0 × 10²¹ cm⁻³) and Pb₂Bi₂Te₅ is n-type (8.1 × 10¹⁹ cm⁻³), and their Seebeck coefficients at the Hall densities lie within 20–30% of the calculated values. Independently of the site, the cation s–Te p antibonding valence band is more dispersive than the conduction band, so at equal relaxation time holes give a 1.9–5× higher power factor than electrons at 10²⁰ cm⁻³. The hole advantage persists when phonon and ionized-impurity scattering are included (direction-averaged power-factor ratio 1.8–3.9), with polar optical phonons as the dominant mechanism.

写法上的界线：

- **可以写**：表达由位点决定；B 位让任何 s² 阳离子表达；主导受主 A_B 带着一个表达的孤对；**只限两个 Bi 化合物**：Bi 使 A、B 互换更难（含 SOC：Sn₂Bi₂Te₅ 0.15、Pb₂Bi₂Te₅ 0.19 eV；Bi 换成 La³⁺ 后 −0.08、−0.11 eV，差 0.22、0.30 eV），与孤对只在 B 位表达一致（L4-3，已定稿）；相同 τ 下空穴 PF 高 1.9–5 倍，来自价带色散；导电类型与计算定性一致（18 个顶点中 12 个 p 型；Sn₂Bi₂Te₅ 3/4 为 p 型，Pb₂Bi₂Te₅ 3/4 为 n 型；九层相的两个实验样品 Sn₂Bi₂Te₅ p、Pb₂Bi₂Te₅ n）。
- **散射这一句的界线（2026-12-27）**：
  - 必须带上“三个方向平均”和“极性光学声子为主”。Pb₂Sb₂Te₅ 沿 c 两种载流子持平（PF 比 0.93）。
  - 不能写“空穴优势与散射机制无关”。单看声学声子，迁移率比只有 1.5 / 1.2 / 0.6 / 0.6；假设 τ ∝ 1/DOS 时，Sn₂Bi₂Te₅ 的 PF 比约 0.8–1.0（注意 13）。
  - 1.9–5 倍（BoltzTraP2）和 1.8–3.9 倍（AMSET）是两种计算，不要合并成一个范围。
- **带隙只写范围（2026-12-27 用户定）**：
  - 正文：“All four compounds are narrow-gap semiconductors, with HSE06+SOC gaps below about 0.2 eV.”
  - 方法：“The transport calculations and the defect model use HSE06+SOC gaps of 0.135, 0.137, 0.065 and 0.114 eV (Sn₂Sb₂Te₅, Sn₂Bi₂Te₅, Pb₂Sb₂Te₅, Pb₂Bi₂Te₅), obtained without symmetry expansion of the irreducible k-points; the Pb₂Bi₂Te₅ value was computed for a cell with a 0.55% larger in-plane lattice constant. With full symmetry on a 12×12×2 mesh the gaps of Sn₂Sb₂Te₅ and Sn₂Bi₂Te₅ are 0.165 and 0.185 eV; using these values changes the power factors at 10²⁰ cm⁻³ and 300 K by at most 0.4% (constant relaxation time).”
  - 不能写四个化合物带隙的大小顺序，也不能把 0.135 等数写成算出来的带隙：两个复核点分别高 0.029、0.049 eV，两个 Pb 化合物没有复核。
  - Pb₂Bi₂Te₅ 的 0.114 eV 是在另一套晶胞上算的（a = 4.484 Å，其他计算用 4.460 Å，大 0.55 %）。PBE+SOC、同一 12×12×4 网格上，两套晶胞的带隙为 0.124 和 0.150 eV，差约 0.03 eV（后者由致密网格能带插值；同法对 Sn₂Sb₂Te₅ 得 0.170 eV，与直接计算的 0.170 eV 一致）。HSE 下的差别没有算。
- **不能写**：Sb 因孤对而更难离开 B 位（对 Y³⁺ 只多 0.02 eV，原来的 0.41 eV 是 In³⁺ 对照失效造成的，已作废）；没有孤对 A/B 有序就难以维持（只有 2 个化合物达到标准）；孤对造成 B 位偏心（Cd²⁺、In³⁺ 偏心更大却没有孤对瓣）；孤对让 A_B 更容易形成（三个对照不一致：与 Cd²⁺ 相同，比 Sr²⁺ 低 0.18 eV，比 Ca²⁺ 低 0.087 eV，未到事先写定的 0.10 eV；到此为止，不再补算）；表达决定导电类型（按各自的有效数值去掉 B 位偏好重算，18 个顶点的类型都不变）；孤对造成 p 型（缺陷模型只是 “consistent with”，见 C3）；表达的孤对让输运更好（输运优势来自活性和色散，A、B 位的贡献没有分开）。
- **与文献的关系（2026-12-21）：不是与文献相反。**
  - 文献中表达的主要作用在热输运：非谐增强，κ_L 降低。电输运上的孤对效应分两种：
    - 活性：s–p 反键抬高价带顶、色散变大。按修正孤对模型（Walsh 2011），它不需要表达。
    - 静态表达降低对称性：例如 GeTe 的菱方畸变劈裂能谷，对 PF 通常不利。
  - 我们的空穴优势属于第一种，可以写“空穴优势来自活性”。两种位点都贡献；0.5 eV 窗口的价带顶 s–Te p 反键中，不表达的 A 位依次占 64 %、83 %、34 %、58 %（Sn₂Sb₂Te₅、Sn₂Bi₂Te₅、Pb₂Sb₂Te₅、Pb₂Bi₂Te₅）。Pb₂Sb₂Te₅ 以表达的 B 位为主，所以不要写成“与表达无关”。
  - 不能写“表达对电输运没有影响”：B 位的偏心是结构本身就有的，没有同一位点表达与不表达的对照，第二种效应没有分开检验。
  - “表达降低 κ_L”等 L5（任务单第十节）：按位点和键分解非谐性，判读规则已事先写定。**2026-12-28：两个 Sb 取消，L5 只算两个 Bi，达不到规则要求的“至少 3 个化合物一致”，所以热输运不进主线。** 正文只报两个 Bi 的 κ_L 和位点、键的数值；“表达降低 κ_L”和“低 κ_L 不需要表达”都不写。
  - **S6 结果（2026-12-29，两个都已取回）。** 位点判读：Pb₂Bi₂Te₅ 相当（⟨Γ⟩ 的 B/A = 1.07），Sn₂Bi₂Te₅ 为 H2（0.81）；没有一个支持 H1。等质量对照 1.07–1.08 / 1.03–1.44。这两个比值已随 q 网格收敛（五档网格之间变化 ≤ 0.005），不需要再加密。κ_L 本身没有完全收敛（98 Å 一档，末步 +4.4 / +6.6 % 和 +4.6 / +7.1 %）：300 K 面内/面外 Pb₂Bi₂Te₅ 2.00/1.29，Sn₂Bi₂Te₅ 2.10/1.30，取向平均都约 1.8 W/m·K，比实验（0.42–0.57）高 3–4 倍。三阶截断再取大一档，粗网格 κ_L 会低约 26–28 %（长程三阶项数据定不住，没有采用），仍明显高于实验。表见 `结果/21_*`。
- **实验对照（2026-12-21，`实验对照_20261221/README.md`）：只有两个 Bi 样品是九层相。**
  - XRD：Pb₂Bi₂Te₅、Sn₂Bi₂Te₅ 与本文九层结构一致；Pb₂Sb₂Te₅ 是岩盐 + Sb₂Te₃ 型两相（与 Adv. Mater. 2022 的分相一致）；Sn₂Sb₂Te₅ 更接近七层 SnSb₂Te₄（待精修）。
  - 两个 Bi 样品与计算一致：Pb₂Bi₂Te₅ n 型、Sn₂Bi₂Te₅ p 型，与缺陷计算中多数顶点的类型相同（Pb₂Bi₂Te₅ 3/4 为 n 型，Sn₂Bi₂Te₅ 3/4 为 p 型，C3）；Hall 浓度下的 Seebeck 与 BoltzTraP2 相差 20–30 %；300 K 的 κ_L 都约 0.5 W/m·K（总热导减去 Wiedemann–Franz 电子热导）。
  - **可以写**：两个 Bi 化合物的导电类型、Seebeck 与计算一致（κ_L 不能这样写：计算约 1.8，实验 0.42–0.57 W/m·K；可以写“理想晶体的计算值高于实验，样品中另有散射来源”，不点名是哪种散射）；两个 Sb 化合物的九层相在块体中没有得到，本文结果是对该结构的预测。
  - **不能写**：实验证实孤对降低 κ_L；用四个样品的热导差别讨论 B 位孤对（B 位换元素的对比只能靠计算）。
  - 四联图中 Pb₂Sb₂Te₅ 的热导与表格不符，以表格为准（用户确认），该图的 ZT 也要改。
- **“因为 Te 环境不对称”降为描述。** L4-1 证明的是“跟位点走”。B 位与 A 位的结构差别就是端位 Te1 与桥位 Te2，可以这样描述这个位点，但没有单独改变 Te 环境的计算，不要写成已证实的机理。
- **暂不进主线，等用户定**：C5（极性晶格屏蔽带电反位）和 C6（A 阳离子决定空穴迁移率）。L4-2 已出（2026-12-27），原结论维持：μ_IMP/μ_POP(xx) 为 8.1–11.0，空穴迁移率仍 Sn > Pb。要写的话，可在段落末尾接一句：“The strongly polar lattice screens the charged antisites, and the A cation (Sn > Pb) sets the hole mobility.” 含散射的 PF_p/PF_n 见 C4。
- **图要跟上的地方**：主图 f 左画的是 AMSET 的 PF（原 1.6–3.8 倍），与上面的 1.9–5 倍（BoltzTraP2，相同 τ）不是同一个量。正文引 1.9–5 倍时要写明 “at equal relaxation time”。**2026-12-27：f 已按 L4-2 用 dense_if1 重画，仍画 AMSET（含散射），PF_p/PF_n 为 3.9 / 3.1 / 1.8 / 2.4；能带图 b 同时重画。** 两个量结论相同，图注写明了区别。

旧版（2026-12-20，已停用）：

> 中文：A₂B₂Te₅ 中两种阳离子的 s² 孤对都是电子上活跃的，它们与 Te p 的反键态构成色散较大的价带顶，所以在相同弛豫时间下空穴的功率因子比电子高 1.9–5 倍；孤对是否立体表达则由位点决定：靠近范德华间隙的 B 位让任何 s² 阳离子表达孤对，A 位不让，而主导受主（A 占 B 位）正好落在 B 位上，本身带着一个表达的孤对。
>
> English: In A₂B₂Te₅ the s² lone pairs of both cations are electronically active, and their antibonding states with Te p form a dispersive valence-band top that makes holes the better carriers (1.9–5× higher power factor than electrons at equal relaxation time); whether a lone pair is stereochemically expressed is set by the site, not the element: the B site next to the van der Waals gap switches expression on for any s² cation, and the dominant acceptor, A on the B site, carries an expressed lone pair.

旧版（2026-12-19，已停用）：

> In layered A₂B₂Te₅ both cations carry electronically active s² lone pairs (cation s–Te p states account for ~75–80% of the antibonding interactions near the valence-band top). In the static structure, however, only the cation next to the van der Waals gap expresses its lone pair stereochemically, because its Te environment is asymmetric (terminal Te1 vs bridging Te2). This B site hosts acceptor antisites that make the compounds p-type. Holes are also the more favourable carriers (1.6–3.8× higher power factor than electrons at 10²⁰ cm⁻³), and the strongly polar lattice screens the charged antisites, so this self-doping costs little mobility. The A cation (Sn > Pb) then sets the hole mobility.

下面按论点拆成 C1–C6（C5、C6 暂不进主线）。材料顺序：Sn₂Sb₂Te₅ / Sn₂Bi₂Te₅ / Pb₂Sb₂Te₅ / Pb₂Bi₂Te₅（另有说明除外）。

## 证据表

| # | 论点 | 已有证据（数值） | 来源文件 → 本目录结果 | 状态 | 还要算什么 |
|---|---|---|---|---|---|
| C1 | 两个阳离子都有电子上活跃的 s² 孤对 | LOBSTER：价带顶以下 1 eV 窗口内反键 COHP 中，阳离子 s–Te p 占 **80.9 / 79.9 / 80.2 / 74.5 %**；0.5 eV 窗口 **70.6 / 78.7 / 74.3 / 66.4 %**。每键 s–p 反键在每个化合物内都给出 **Sn > Sb > Pb > Bi**（Sn>Sb、Sn>Bi、Sb>Pb、Pb>Bi）。COGITO Mulliken s：Sn 1.90–1.91 < Pb 1.96 ≈ Sb 1.96 < Bi 1.98；s 能级 Sn −9.9…−10.0、Pb −11.4…−11.5、Sb −12.3…−12.5、Bi −14.0…−14.2 eV。稳健结论：Sn 最活跃、Bi 最弱，Sb 与 Pb 居中（两者先后随指标而变） | `13_…/03_轨道分解COHP/<m>/lambda_1.00/COHPCAR.lobster.gz`、`06_…/结果/<m>/all_atoms.json` → `结果/01_*.csv`、`03_*.csv` | **支持**。限制：PBE 无 SOC；0.2 eV 窗口只有 5–7 个能量格点，不可用 | L0-1 细能量网格；L0-2 SOC 下 s 占比 |
| C2 | 孤对是否立体表达由位点决定：靠近范德华间隙的 B 位让任何 s² 阳离子表达，A 位不让（2026-12-20 按 L4-1 改写；原为“只有 B 位表达，原因是 Te 环境不对称”） | **位点互换（L4-1，81 原子超胞弛豫，Sn₂Sb₂Te₅ / Pb₂Bi₂Te₅）**：t = 1 Å 的 ELF 不对称相对原 B，A_B 1.02 / 0.72，B_A 0.06 / 0.00（另两个化合物 −0.04 / 0.08），原 A 0.07 / 0.00；Ca²⁺、Cd²⁺、In³⁺、Sr²⁺、Y³⁺、La³⁺ 在 B 位 ≤ 0.19 或反号（只有 Sn₂Sb₂Te₅ 的 In 为 0.32），在 A 位也没有。Cd、In 在 B 位偏心 0.16–0.27 Å 却没有孤对瓣。宿主数据：偏心 δ：B 0.137–0.159 Å，A 0.007–0.018 Å。ELF 不对称 ΔELF（±1 Å，同一套不含半芯 d 的 POTCAR）：B 0.089–0.117，A ≤ 0.009；原混用 POTCAR 的 Bi 值 0.053–0.054 偏低，见注意 9。**位上 s–p 混合（修正孤对模型的判据）**：B 0.099–0.120，A 0.001–0.008（同一化合物内差 13–70 倍）。LOBSTER 键强比：B 短/长 1.63–1.75，A Te2/Te3 1.04–1.08。玻恩电荷各向异性 Z*zz/Z*xx：B 0.48–0.56，A 0.88–1.18。冻结畸变：B 居中能量 +72–96 meV/B，单阱谐振（E(0.5)/E(0)=0.252–0.255），k≈7.5–7.8 eV/Å²，300 K 热振幅 0.058 Å；B 居中后 ΔELF 仍保留 78–82 %（同一套不含半芯 d 的 POTCAR） | `13_…/01`、`13_…/02/结果.json`、`06_…/all_atoms.json`、`08_介电复核/源数据/<m>/OUTCAR.gz`、`13_…/14_缺陷位点因果检验/` → `结果/02–05_*.csv`、`11_*`、`14_L4-1补充判读.*` | **“表达跟位点走”强支持**（两个化合物 2×2 一致；“Sb、Bi 换到 A 位就不表达”四个化合物一致）。“因为 Te 环境不对称”只作描述：B、A 两位的结构差别就是端位 Te1 与桥位 Te2，但没有单独改变 Te 环境的计算。δ 不是孤对量度（注意 4、12） | 已完成（L4-1、L4-1b） |
| C3 | 主导受主 A_B 落在 B 位上，本身带一个表达的孤对；反位受主与施主的竞争与实测导电类型一致 | 18 个化学势顶点：最低缺陷 A_B ×11、B_Te ×6、B_A ×1；12/18 为 p 型（Sn₂Sb₂Te₅ 5/5、Sn₂Bi₂Te₅ 3/4、Pb₂Sb₂Te₅ 3/5、Pb₂Bi₂Te₅ 1/4）；6 个 n 型顶点的主要施主是 B_A（4 个）和 Te_B（2 个）。文献：Evang 2022 有序 PbSbTe 中 Pb_Sb 占优、p 型。**L4-1**：A_B 的孤对瓣为原 B 的 1.02 / 0.72；A 从 A 位移到 B 位的代价与 Cd²⁺ 相同（差 0.002 / 0.033 eV），对同尺寸的 Sr²⁺ 低 0.18 eV（Pb₂Bi₂Te₅），对同尺寸的 Ca²⁺ 低 0.087 eV（Sn₂Sb₂Te₅，未到 0.10 eV 的标准）：孤对没有一致地让 A_B 更容易形成；Bi 离开 B 位比尺寸相近的 La³⁺ 多 0.15 / 0.22 eV（La³⁺ 自己也偏好 B 位 0.33 / 0.26 eV），A、B 互换多花 0.22 / 0.30 eV（L4-3，含 SOC；前面单个反位的数不含 SOC）；Sb 没有这样的差别（对 Y³⁺ 0.02 eV；对 In³⁺ 的 0.41 eV 作废） | `03_缺陷形成能与PN型数据/<m>.zip` → `结果/08_*.csv`；实验：`实验对照_20261221/与计算对照.csv` | **定性支持，定量不可靠**：15/18 顶点最低形成能为负（稀释极限失效）；带电缺陷未充分弛豫；72/81 原子超胞不一致。**实验（2026-12-21）**：九层相的两个样品中，Pb₂Bi₂Te₅ 为 n 型（8.1×10¹⁹ cm⁻³），Sn₂Bi₂Te₅ 为 p 型（1.0×10²¹ cm⁻³），与计算多数顶点的类型一致；计算的载流子浓度比实验低约 60 倍（p）和 10 倍（n），不要引用 | L2-1 带电反位缺陷重算（用户 2026-12-19 决定本轮不做；论文中 C3 写作 “consistent with”） |
| C4 | 相同弛豫时间下空穴是更有利的载流子，来自价带色散 | **主线引用**：致密网格 BoltzTraP2，相同 τ，10²⁰ cm⁻³、300 K：PF_p/PF_n = **3.8 / 5.0 / 1.9 / 3.6**；σ/τ 的 p/n 为 3.2 / 2.9 / 1.4 / 1.9，空穴面内电导质量 0.10–0.13 对电子 0.18–0.28 mₑ，两者 Seebeck 态密度质量相近（0.8–1.0 mₑ）。**含散射（AMSET 0.5.1，致密网格 dense_if1，L4-2）**：PF_p/PF_n = **3.93 / 3.09 / 1.78 / 2.44**（三个方向平均；Pb₂Sb₂Te₅ 沿 c 为 0.93，两者持平）；空穴迁移率都高于电子。原 12×12×2 的 3.78 / 2.31 / 1.64 / 2.97 停用 | `A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step8.1_boltztrap/boltztrap_crta.json` → `结果/13_BT2xDPT_p与n对比.*`；`13_…/16_AMSET致密网格复核/<m>/dense_if1/transport.json` → `结果/12_*` | **支持**：相同 τ 与含散射两种算法下四个化合物都是空穴占优。原来担心的“Pb 系只剩约 1.1–1.2”（注意 14）没有出现。绝对 PF 只当上限 | 无（散射积分的因子 2 收敛没有验证，方法部分写明） |
| C5 | 强极性晶格屏蔽带电反位缺陷，自掺杂几乎不损失迁移率 | ε₀(xx) **392 / 358 / 298 / 346**；玻恩电荷面内 Z*xx：B 10.1–11.1（名义 +3），A 6.8–7.9（名义 +2），即 3.4–3.9 倍反常。10²⁰ 空穴：μ_IMP/μ_POP(xx) = **11.0 / 9.7 / 9.0 / 8.1**（dense_if1；10¹⁹ 时 24–35；原 12×12×2 为 14.7 / 11.7 / 15.1 / 12.5，停用） | `08_介电复核/`、`13_…/16_…/<m>/dense_if1/transport.json` → `结果/05–06_*.csv`、`12_*` | **支持**，前提是 AMSET 默认 IMP 模型（杂质浓度 = 载流子浓度，电荷 1，无补偿） | L1-5 AMSET 补偿稳健性 |
| C6 | A 阳离子（Sn > Pb）决定空穴迁移率 | 10²⁰ 空穴平均迁移率：Sn **1213 / 1054** vs Pb **665 / 734** cm²/Vs（dense_if1；原 12×12×2 为 455 / 353 / 239 / 215，停用）。BoltzTraP2 电导有效质量 m_c*（10²⁰ 空穴）：Sn 0.110 / 0.134（zz 0.152 / 0.184），Pb 0.161 / 0.159（zz 0.350 / 0.352）。价带顶 0.5 eV 内阳离子 s–p 反键中 A 位占比：Sn 系 64 / 83 %，Pb 系 34 / 58 % | `13_…/16_…/<m>/dense_if1`、`11_续算审计_DeepSeek/csv/bt2_reliable_S_sigma.csv`、COHPCAR → `结果/01、09_*.csv`、`12_*` | **支持（相关性，2 对 2）**；机制：Sn 系空穴更轻，尤其沿 c 轴轻约 2 倍 | 无（L0-2 可补 SOC 下的 A-s 占比） |

### 注意事项（写论文时要照此措辞）

1. **“直接证实”改为“定量给出”。** LOBSTER 是 PBE 无 SOC；1 eV 窗口远宽于输运相关的 0.1–0.3 eV；价带顶的阳离子 s–Te p 反键是所有 s² 碲化物（PbTe、SnTe、Bi₂Te₃）的共性。
2. **单阱谐振和“静态偏心”是对称性决定的。** B 位为 C3v，无反演中心，沿 c 位移不破坏任何对称，λ=0 本来就不是驻点（受力 1.04–1.20 eV/Å）。不要写“二阶 Jahn–Teller 失稳”，也不要把热振幅比较当作新发现。审稿人会给出不需要孤对的解释：端位 Te1 只连 3 个阳离子、欠键，把 B 拉过去（键价规则）。Bi（孤对较弱）偏心反而更大，与此一致。推荐表述：“偏心与孤对极化都是对端位/桥位不对称环境的响应”。**L4-1 后改为（2026-12-20）**：Cd²⁺、In³⁺ 放到 B 位也偏心，而且更大，但没有孤对瓣；孤对瓣只出现在坐在 B 位上的 s² 阳离子。所以写“偏心是 B 位对任何阳离子的响应；孤对表达还需要 s² 阳离子坐在这个位点上”。
3. **“B 居中后保留 78–86 % 的孤对不对称”需要限定。** 奇部最大值在 λ=0 和 λ=1 都位于 r = 1.2–1.3 Å，即 Te1、Te2 三角面中心附近。端位 Te1 与桥位 Te2 自身电子密度就不同，残余不对称可能部分来自阴离子而不是 B 的孤对。A 位对照不能排除这一点（Te2、Te3 都是 6 配位）。在 L1-2 完成前，写作“B 周围的 ELF 不对称（含不等价 Te 面的贡献）”。
4. **位上 s–p 混合是目前最干净的“立体表达”判据。** COGITO 已有的 `orb-orb dict / s-p / bond_occup`：B 0.099–0.120，A ≤ 0.008，与 ELF、键强比、玻恩电荷各向异性同向。建议论文用它与 ELF 并列，替代把 δ 当孤对量度。
5. **元素与位点的分工（论文的核心表述）。** 电子活性跟元素走（Sn 最强、Bi 最弱）；是否立体表达跟位点走（只有 B 位；L4-1 把 Sn/Pb 放到 B 位、Sb/Bi 放到 A 位，直接验证了这一点）；表达幅度在 B 位内只随元素略有变化（同一 POTCAR 下 ELF：Sb 比 Bi 高 5–25 %，位点之间约差 10 倍）；偏心量也不跟孤对强弱（Bi > Sb）。**更正（2026-12-19）**：之前写的“Sb ≈ 2×Bi”是 POTCAR 混用造成的，见注意 9。
6. **键强比的方法差异。** B 短/长键 ICOHP 比：LOBSTER 1.63–1.75，COGITO 2.43–2.85。论文建议引用 LOBSTER。`归档_勿用/20261229_缺陷统计重复计数/图/图2重绘_*` 的面板 c 目前用的是 COGITO 数值，如改用 LOBSTER 需重画。层间 Te1···Te1：LOBSTER −0.27…−0.30 eV（净弱成键），COGITO +0.36…+0.39 eV，不要写“层间净反键”。
7. **Pb₂Bi₂Te₅ 的设置与其他三个不同。** `13_…` 中该化合物照抄了 06 源 INCAR：无 IVDW、ISMEAR=−5（其他三个为 IVDW=12、ISMEAR=0）。ELF 和 LOBSTER 不受 D3 影响（几何相同），但 E(λ) 不含 D3 项。见 L1-4。
8. **电荷溢出。** 1.34 / 1.57 / 1.82 / 1.53 %。原设门槛 1.5 %，有三个略超；如改用 2 % 门槛，要在文中写明是事后调整，不要把“未过”直接改成“通过”。
9. **ELF 只能在同一套 POTCAR 之间比较。** `13_…/02_能量与ELF` 用的是 Sb（不含半芯 d）加 Bi_d、Sn_d、Pb_d。Bi_d 把 5d 壳层算进价电子密度，Bi 附近的 ELF 被拉平：t = 1 Å 时 Bi 为 0.053–0.054，换成不含半芯 d 的 Bi 后为 0.089–0.094，峰值从 0.077–0.082 变为 0.133–0.140。A 位换 Sn/Sn_d、Pb/Pb_d 对 B 位没有影响（Sb 化合物 ≤ 0.0003）。数据来自 L1-1 扫描的 dz = 0 点（结构与 λ = 1 逐位相同）和 L1-4，两者都用了不含半芯 d 的 POTCAR。这与任务单第 3 条写的 POTCAR 不同，`07_A位冻结扫描/说明.md` 写的“POTCAR 同 03”也不对。同一 POTCAR 内的比值不受影响；第三轮（L3-2）四个化合物都换成不含半芯 d 的 POTCAR 后，λ = 0 保留 78–82 %。脚本 `脚本/check_elf_potcar.py`，结果 `结果/10_ELF与POTCAR一致性.csv`。
10. **In 对照要看符号（第三轮 L3-1）。** In 换成不含半芯 d 后，t = 1 Å 处穿过 In@B 的不对称如下：
    - λ = 0（B 居中）：Sn 系为 +0.006 / +0.008，是 B 的 7–10 %；Pb 系为 −0.036 / −0.031，与 B 反号，所以不是可以扣除的背景。
    - λ = 1（弛豫结构）：Sn 系为 +0.034 / +0.045，同号，占 B 的 29–57 %（t = 1.2 Å 时为 41–57 %）；Pb 系为 −0.012 / 0.000。
    - 所以，“B 居中后仍保留”不是 Te 环境造成的；但 Sn 系弛豫结构中 B 位的不对称有一部分来自偏心几何。扣除同号 In 值后，B 仍有 0.048–0.110，是 A 位最大值的 3 倍以上。
    - 任务单第八节的判读规则只看了绝对值，第三轮汇报中“扣背景后保留 60–64 %”因此不成立，已在第九节开头更正。
11. **HSE 带隙待复核（第四轮 L4-0）。** 四个 HSE+SOC 计算都是 ISYM = 0 加 38 个不可约 k 点。Bi 化合物路径上与网格重合的点（权重 > 1）出现 0.1–0.5 eV 的价带跳变。Sn₂Bi₂Te₅ 存档的 0.137 eV 带隙正是由这样一个点决定的；去掉这些点后为 0.195 eV。AMSET 剪刀和缺陷模型的 E_gap 用的都是存档值。在 10²⁰ cm⁻³ 下带隙只影响少子，带隙变大 p 型只会更强，正文只写范围（2026-12-27 用户定，见“写法上的界线”）。
    - **结论（2026-12-27，L4-0b + L4-0c，`脚本/check_hse_isym.py` → `结果/16_HSE带形复核.*`）：不只带隙，存档 HSE 的价带形状也是错的。** 用 ISYM = 2 的自洽计算逐点对照，Sn₂Sb₂Te₅、Sn₂Bi₂Te₅ 的存档价带最多偏低 0.37 eV；原先当成跳变去掉的网格点反而接近正确值。修正带隙 0.165、0.185 eV（存档 0.135、0.137）。两个 Pb 化合物设置相同，没有修正计算，按同样有问题处理。**能带图 a 已换成输运用的 PBE+SOC 能带加剪刀（2026-12-27，用户定；`脚本/pbe_soc_path_bands.py`）。**
    - **存档 HSE 的形状错误没有进入输运**：AMSET 和 BoltzTraP2 用的是 PBE+SOC，只取了带隙；带隙改为修正值后 10²⁰ cm⁻³ 的 PF 变化 ≤ 0.4 %。但 PBE+SOC 自身的谷间高低与修正后的 HSE 不同，见注意 13 的更正。
12. **d 与 e 的因果检验（第四轮 L4-1）。** 用户 2026-12-19 同意做定点检验：中性 A_B、B_A，以及无孤对的 Cd²⁺、In³⁺（可选 Sr²⁺、La³⁺）对照，在 81 原子超胞中弛豫。比较替代原子的偏心 δ_c，以及与化学势无关的 ΔΔE₂₊、ΔΔE₃₊。
    - **结果（2026-12-20，28/30 个计算，`结果/11_*` 为本地按任务单判读，`结果/14_L4-1补充判读.*` 为补充判读）。** 任务单的 G2 只拿 Cd 作对照，判为“位点驱动”。这一判读对偏心成立，但 Cd、In 在 B 位上比原阳离子小（平均 Te 键短 0.02–0.09 Å），没有回答孤对表达本身。补充判读如下：
      - **孤对表达同时需要 s² 元素和 B 位（2×2，两个化合物一致）。** 沿 c 的 ELF 不对称（t = 1 Å，相对原 B）：s² 阳离子在 B 位有孤对瓣（原 B 1.00；A_B 1.02 / 0.72）；s² 阳离子在 A 位没有（原 A 0.07 / 0.00；B_A 0.06 / 0.00）；无孤对阳离子在 B 位没有（Cd、Sr、La ≤ 0.17，或反号；只有 Sn₂Sb₂Te₅ 的 In 为 0.32，与 L3-1 一致）；在 A 位也没有。也就是说，Sn、Pb 在自己的 A 位不表达，换到 B 位就表达；Sb、Bi 换到 A 位就不再表达。主导受主 A_B 本身带着一个立体表达的孤对。
      - **偏心不是孤对的指纹。** Cd、In 在 B 位偏心 0.16–0.27 Å，比原 B 还大，但没有孤对瓣。Pb₂Bi₂Te₅ 中尺寸相当的 La³⁺、Sr²⁺（平均键长与 Pb_B 相差 ≤ 0.04 Å）基本居中（−0.022、+0.021 Å），而 Pb_B 偏心 0.160 Å；Sn₂Sb₂Te₅ 中尺寸接近的 In 却偏心 0.159 Å。两个化合物不一致，而且 La、Sr 是离子性阳离子，所以不能写“孤对造成偏心”。注意 4 的结论不变：δ 不能当孤对量度。
      - 〔2026-12-30：本条中 Sb 对 In³⁺ 的 0.41 eV 和 In 的 0.48 eV 已作废，见下面 L4-3 结果〕**s² 的 B 阳离子被钉在 B 位，其中一部分是同尺寸三价阳离子共有的（2026-12-21 补齐 La，30/30）。** 把 Sb、Bi 从 B 位移到 A 位要 0.41 / 0.48 eV（以中性反位 B_A 计）。尺寸相近、没有孤对的三价阳离子：Sn₂Sb₂Te₅ 中的 In³⁺（平均 Te 键比 Sb 短 0.025 Å）两个位置几乎一样（0.002 eV）；Pb₂Bi₂Te₅ 中的 La³⁺（比 Bi 长 0.034 Å）也偏好 B 位，但只有 0.26 eV。所以 s² 的 B 阳离子比同尺寸的无孤对三价阳离子多 **0.41（Sb）/ 0.22 eV（Bi）**。Pb₂Bi₂Te₅ 中的 In 比 Bi 小 0.09 Å，那里的 0.48 eV 不作尺寸对照。La_A 居中（δ_c −0.031 Å），没有孤对瓣（原 B 的 0.05）。La_A 在 jzzn 上算，La_B 在 HanHai 上算；Sr_B 的两个起点也分别在两台机器上弛豫，结构几乎相同，能量只差 7 μeV，所以两台机器之间没有可见的能量偏差。
      - **A 占 B 位没有被孤对特别优待。** A 从 A 位移到 B 位的代价与 Cd 几乎相同（0.083 对 0.082 eV；0.553 对 0.520 eV），比 Sr 低 0.18 eV（只有 Pb₂Bi₂Te₅）。所以不能写“孤对让 A 更容易占 B 位”。
      - **可以写：** “the B site switches on lone-pair expression for any s² cation: Sn/Pb on the B site express as strongly as the native B cation, Sb/Bi on the A site do not, and closed-shell cations do not on either site; the dominant acceptor A_B therefore carries an expressed lone pair.” **不能写：** 孤对造成 B 位偏心；孤对让 A_B 更容易形成。
    - **L4-1b 结果（2026-12-29，10/10；能量已用原始 OUTCAR 复核）。**
      - Ca²⁺ 对照（Sn₂Sb₂Te₅，Ca_A 平均键长 3.130 Å，Sn_A 3.132 Å，尺寸合适）：ΔΔE₂₊ = −0.087 eV，没有达到事先写定的 −0.10 eV。按规则写“孤对没有一致地让 A_B 更容易形成”，这个问题到此为止。
      - Sn₂Bi₂Te₅ 对 La³⁺（La_B 比 Bi 长 0.031 Å，尺寸合适）：ΔΔE₃₊ = **+0.15 eV**，达到标准。Bi 从 B 位移到 A 位要 0.48 eV，La³⁺ 要 0.33 eV。
      - 孤对表达的位点规律在第三个化合物上也成立：Sn₂Bi₂Te₅ 中 Bi 换到 A 位后孤对瓣消失（原 B 的 −0.04），La³⁺ 在两个位点都没有。
      - Pb₂Sb₂Te₅ 对 In³⁺（In_B 比 Sb 短 0.035 Å，尺寸合适）：ΔΔE₃₊ = +0.41 eV，当时判为达到标准，**2026-12-30 作废（In³⁺ 对照失效）**。Sb 从 B 位移到 A 位要 0.415 eV，In³⁺ 只要 0.005 eV。Sb 换到 A 位后孤对瓣也消失（原 B 的 0.08）。
      - 当时据此把主线改成“四个化合物”，并得出去掉偏好后 p 型顶点 12 → 10；两条都用了 In³⁺ 的数，2026-12-30 一起作废，见 L4-3 结果。
    - **L4-3 结果（2026-12-30，12/12；能量已用原始 OUTCAR 复核）：孤对带来的 B 位偏好只在两个 Bi 化合物中成立，两个 Sb 化合物撤回。**
      - 互换一对相邻的 A、B（eV，无 SOC）：

        | 化合物 | 原化合物 S_host | 对照 S_X | 差 D | 是否 ≥ 0.10 |
        |---|---|---|---|---|
        | Sn₂Sb₂Te₅ | 0.178 | 0.108（In³⁺） | 0.071 | 否 |
        | Sn₂Bi₂Te₅ | 0.219 | −0.016（La³⁺） | **0.235** | 是 |
        | Pb₂Sb₂Te₅ | 0.230 | 0.229（In³⁺） | 0.001 | 否 |
        | Pb₂Bi₂Te₅ | 0.265 | −0.038（La³⁺） | **0.303** | 是 |

      - Y³⁺ 对照：Sn₂Sb₂Te₅ 中 ΔΔE₃₊(Y) = +0.022 eV（尺寸合适），未到 0.10；Pb₂Bi₂Te₅ 中 +0.108 eV（Y 比 Bi 小 0.075 Å，只作趋势）。Pb₂Bi₂Te₅ 的 Y³⁺、La³⁺ 一小一大，按键长内插到 Bi 约 0.18 eV。
      - **In³⁺ 对照为什么不能用**（`脚本/check_control_valence.py` → `结果/23_对照离子价态.csv`）：In 占 A 位时没有像 Sb、Bi、Y、La 那样把一个电子给导带，而是留住 5s 电子、在价带顶附近留下一个空穴（接近 In¹⁺）。所以 ΔΔE₃₊(In) 里载流子没有抵消，In 在 A 位也不是无孤对离子。原来的 0.41 / 0.41 / 0.48 eV 全部作废。
      - **按事先写定的规则**：不足 3 个化合物，不写“没有孤对阳离子的位点偏好，A/B 有序难以维持”；只写“两个 Bi 化合物中，Bi 使 A/B 互换更难”。“Sb、Bi 更难离开 B 位”去掉两个 Sb 化合物。
      - 互换后的孤对瓣（t = 1 Å，相对原 B）：到 B 位的 A 为 1.02 / 1.72 / 0.40 / 0.80，到 A 位的 Sb、Bi 为 0.15 / 0.03 / 0.23 / 0.10。方向与单个反位一致，但 Pb₂Sb₂Te₅ 的对比较弱。
      - **SOC 复核（2026-12-30，8/8，已用原始 OUTCAR 复核）：两个 Bi 化合物都通过，结论定稿。** 在已弛豫结构上做含 SOC 的单点（结构本身在无 SOC 下弛豫）：

        | 化合物 | S_host | S_La | 差 D | 无 SOC 的 D | S_host 与存档值差 |
        |---|---|---|---|---|---|
        | Sn₂Bi₂Te₅ | 0.146 | −0.078 | **0.224** | 0.235 | +0.049 |
        | Pb₂Bi₂Te₅ | 0.194 | −0.106 | **0.300** | 0.303 | +0.016 |

        SOC 把 S_host 和 S_La 都降低 0.06–0.07 eV，所以 D 几乎不变。S_La < −0.05 eV，应写“换成 La³⁺ 后互换反而更稳定”，不写“几乎不花能量”。S_host 与存档值余下的差（最大 0.049 eV）可能来自赝势或 k 网格，现有数据分不开。正文用这一组数
    - **表达的能量后果（2026-12-30 按 L4-3 改）。** 只对 Bi 成立：Bi 留在 B 位（能表达）比去 A 位（不表达）多得到的稳定，比 La³⁺ 多 0.15 / 0.22 eV（Sn₂Bi₂Te₅ / Pb₂Bi₂Te₅，单个反位，无 SOC）。B 占 A 位正是施主 B_A，所以这份偏好让 Bi 化合物中的施主更难形成。可以写“与 B 位上的孤对表达一致”，不能写成纯粹由表达造成。去掉这份偏好重解费米能级，18 个顶点的类型都不变（`结果/20_*` 最后一组），所以不能写“表达决定导电类型”。
13. **输运结果的可靠性（2026-12-19 核查）。** AMSET 的计算流程本身自洽：单位、NELECT、剪刀、全网格 ISYM = −1 都正确，见 `11_续算审计_DeepSeek`。但有三个会影响结论的问题：
    - **能带底子沿 c 太粗。** AMSET 读的是 12×12×2 的 PBE+SOC，沿 c 只有 Γ、A 两层。同一泛函的 28×28×6/7 致密网格显示，带边落在 kz = 1/7–3/7（Pb₂Bi₂Te₅ 的 CBM 在 (0, 0, 1/3)），AMSET 采不到。10²⁰ cm⁻³、300 K 下，空穴 Seebeck 两者一致：AMSET 118–126，BoltzTraP2 致密网格 113–126 μV/K。电子 Seebeck 对不上：AMSET 96 / 119 / 90 / 58，BoltzTraP2 114 / 104 / 115 / 101。BoltzTraP2 中电子 Seebeck 没有 Sn/Pb 之分，所以“Pb 系靠电子 Seebeck 低”可能是网格造成的。BoltzTraP2 是常弛豫时间近似，两者本应有差别，但 Pb₂Bi₂Te₅ 差 1.75 倍，需要用致密网格重跑 AMSET 才能判断。两次 PBE+SOC 计算的 INCAR、POTCAR、POSCAR 完全相同，只差 k 网格；复核作为任务单 L4-2 下发：先用原 12×12×2 设置复现（原 wavefunction.h5 已丢失，要重新生成），再换致密网格。
    - **能带形状是 PBE+SOC 的，剪刀只改带隙。** PBE+SOC 的带边都不在 Γ：两个 Bi 化合物的价带在 Γ–M 上有驼峰，Γ 低 0.20–0.26 eV；Pb₂Sb₂Te₅ 的价带沿 Γ–A 几乎是平的。HSE+SOC 的带边在 Γ 附近，色散更大。这符合 PBE 低估带隙、SOC 在 Γ 处造成能带反转的情形。AMSET 和 BoltzTraP2 都用 PBE+SOC，所以都受影响。HSE 一侧要等 L4-0 复核。
      - **更正（2026-12-27）：** 上面“HSE+SOC 的带边在 Γ 附近，色散更大”是存档 HSE 的 ISYM 错误造成的。修正后的 HSE+SOC 与 PBE+SOC 差得较小（均方根差 0.06–0.07 eV），Sn₂Bi₂Te₅ 的价带顶同样在 Γ–M 附近。**但这一条仍是输运的疑点**：PBE+SOC 把 Γ 以外的价带谷相对 Γ 抬高 0.12–0.17 eV，Sn₂Sb₂Te₅ 的价带顶在修正后的 HSE 网格点上是 Γ（(1/6, 0, 0) 低 136 meV），在 PBE+SOC 中则在轴外。对 PF 比的影响见下面的粗估。
      - **粗估（2026-12-27，`脚本/estimate_hse_valley_effect.py` → `结果/18_谷间高低对PF比的粗估.*`）：按修正后的 HSE 改谷间高低，空穴优势不变弱，反而变强。** 把 38 个 k 点上的“HSE − PBE+SOC”插值后加到致密能带上，300 K、10²⁰ cm⁻³、常弛豫时间：
        - PF_p/PF_n：Sn₂Sb₂Te₅ 3.7 → 6.4–9.2，Sn₂Bi₂Te₅ 4.9 → 6.4–8.1（范围来自五种插值，差别在 Γ 处的例外有多宽）。σ_p/σ_n 基本不变（3.1 → 3.2–3.5，2.9 → 2.7–2.9）。增加来自电子 Seebeck 下降（约 100 / 93 → 63–76 / 69–79 μV/K）：HSE 把 Γ 以外的导带也抬高了 0.1–0.2 eV，电子集中到 Γ 附近的一个谷。
        - **方法误差大，只能看方向。** 用四个化合物的 PBE 能带互相“修正”，与真实结果比（12 对）：典型误差 1.4–1.8 倍，最多高估 3.2 倍；变化方向 12 次对 9 次。即使按最差的高估折算，两个 Sn 化合物的 PF 比仍在 2 以上。
        - **数值不进正文。** HSE 点沿 c 只有两层，Γ–A 之间的形状是插出来的；没有真实散射。两个 Pb 化合物没有修正后的 HSE，CSV 中借用 Sn 化合物修正量的几行只是假设。
      - **散射假设的影响比谷间高低更值得注意。** 同一脚本里若假设 τ ∝ 1/DOS（声学声子、谷间散射同样强），不加 HSE 修正，Sn₂Bi₂Te₅ 的 PF_p/PF_n 就降到 0.8–1.0。AMSET（ADP + IMP + POP）给出 3.09：它的迁移率比按机制拆开为 ADP 1.2、POP 4.1、IMP 4.7，空穴优势主要来自极性光学声子散射。所以 Sn₂Bi₂Te₅ 的空穴优势依赖“极性光学声子散射为主”这一点，写正文时要交代。
    - **ε∞ 可能偏大。** DFPT 在 PBE 带隙接近 0 时给出的 ε∞ 为 92–121（xx），极性光学声子散射可能被低估，迁移率和 PF 的绝对值偏高。空穴 PF 最高 11 mW m⁻¹ K⁻²，只能当上限。
    - **受影响的论点：** 空穴 PF 高 1.6–3.8 倍；Sn 系靠迁移率、Pb 系靠电子 Seebeck 低；换 A 对空穴迁移率影响更大。在复核前，这些只能写成“AMSET（PBE+SOC 能带）给出……”，不能作为主线的支柱。COHP、ELF、缺陷模型不受影响（缺陷模型的 E_gap 除外，见注意 11）。
    - **L4-2 结论（2026-12-27）：** 本条引用的 AMSET 数字都换成致密网格的 dense_if1（`结果/12_*`，主图 f 和能带图 b 已重画）。空穴占优维持（1.8–3.9 倍）；A 位对空穴迁移率影响更大维持；“Pb 系靠电子 Seebeck 低”被旧网格放大了，删掉：致密网格下电子 Seebeck（三方向直接平均）为 116 / 118 / 105 / 102 μV/K，与 BoltzTraP2 相差 14 % 以内。按电导率加权后，Pb 系空穴的 Seebeck 仍是电子的 1.21、1.27 倍，与迁移率（1.22、1.52 倍）共同贡献；Sn 系几乎全靠迁移率。
14. **BT2 × DPT：空穴优势中哪部分与散射无关（2026-12-20，本地后处理，`脚本/bt2_dpt_pn.py`）。** 用致密网格 BoltzTraP2（S、σ/τ 与 τ 无关）加声学形变势的 τ，其他散射不计。300 K、10²⁰ cm⁻³：
    - **与散射无关的部分（可以写）**：τ 相同时 PF_p/PF_n = 3.8 / 5.0 / 1.9 / 3.6（Sn₂Sb₂Te₅ / Sn₂Bi₂Te₅ / Pb₂Sb₂Te₅ / Pb₂Bi₂Te₅）。主要来自 σ/τ：p/n 为 3.2 / 2.9 / 1.4 / 1.9，因为空穴的面内电导质量更轻（0.10–0.13 对 0.18–0.28 mₑ）。σ 加权的 Seebeck 项只有 1.2–2.0。两种载流子的 Seebeck 态密度质量相近（0.8–1.0 mₑ），所以优势不在态密度，而在色散。
    - **τ_p/τ_n 定不下来（不要写）**：
      - 只算声学散射时，τ_p/τ_n 随形变势的处理方式在 0.09 到 1.1 之间变化，PF_p/PF_n 相应在 0.35 到 4 之间。
      - 原因之一：形变势来自 12×12×2 网格。三个化合物的空穴边在 (1/6, 0, 0)，不是致密网格上的 VBM。
      - 原因之二：该态的剪切形变势 D_xy 有 5–7 eV，经典 Bardeen–Shockley 只算纵波，漏掉了这部分耦合；全张量计算把它算进去后 τ_p 降到 1/3。
      - 只有 Pb₂Bi₂Te₅ 两套网格的带边都在 A 点，两种算法一致：τ_p/τ_n ≈ 1.1，PF_p/PF_n ≈ 4。
    - **只算声学散射本来就不是这些化合物的实际情况**：AMSET 中 POP 主导（注意 13），且 AMSET 只算 ADP 时，空穴与电子的迁移率比为 1.56 / 0.63 / 0.51 / 0.17，三个化合物反而电子占优。BT2 × DPT 的绝对迁移率、PF 和 p/n 比都不进正文。
    - **风险提示**：AMSET 中两个 Pb 化合物的电子迁移率高于空穴（面内 p/n 0.84、0.57）。把这个 τ 比粗略套到上面 τ 相同的结果上，Pb 系 PF_p/PF_n 只剩约 1.1–1.2（两套能带混用，只作量级判断）。是否成立由 L4-2 决定。**L4-2 结论（2026-12-27）：不成立。** 致密网格下 Pb 系空穴迁移率也高于电子（面内 p/n 1.24、1.45），PF_p/PF_n 为 1.78 / 2.44。
    - **正文建议**：写“在相同弛豫时间下，空穴 PF 高 1.9–5 倍，主要因为价带（Te p 与阳离子 s 的反键态）色散更大、空穴更轻”。散射对 p/n 的影响见 C4（L4-2，2026-12-27）。结果 `结果/13_BT2xDPT_p与n对比.{csv,json}`。
15. **原 AMSET 结果可能是 0.4.19 算的（2026-12-20 发现，待本地确认）。** 05 的 `submit.sh` 激活的是 `amset_clean` 环境（分区 cpu192，即 jzzn），形变势步骤的 `skill_rev` 是 2026-08-29。集群流程代码（`A2B2Te5_SOC_dense/…/templates/step8.1_boltztrap/ke_common.py`）记有 “amset_clean：jzzn 上 0.4.19 的环境，2026-09-30 已删”，现在的环境 `amset051` 是 0.5.1。
    - **0.4.19 → 0.5.0 的物理改动**（PyPI 源码逐文件比较，`scattering/calculate.py` 和 `interpolation/wavefunction.py`）：0.5.0 修正了跨布里渊区边界跃迁的波函数重叠（k′ 越过区边界时平面波系数要平移一个倒格矢，0.4.19 没有平移）。官方更新说明：“can alter transport properties for systems where the band edge is located at a reciprocal zone-boundary and the dominant scattering type is from polar optical phonons”。其余差别是格式、`np.product` → `np.prod` 和复数精度（complex64 → complex128）。默认参数（`defaults.yaml`）相同。
    - **对我们的影响**：四个化合物都是 POP 为主（注意 13、14）。在 12×12×2 底网格上，Pb₂Bi₂Te₅ 空穴和电子的带边都在 A = (0, 0, 1/2)，即区边界；另外三个空穴在 (1/6, 0, 0)、电子在 Γ，但 12×12×2 沿 c 只有 Γ、A 两层，区边界附近的跃迁仍占一部分。所以主图 f、能带图、C4–C6 和注意 13、14 引用的 AMSET 数字（PF_p/PF_n、迁移率、μ_IMP/μ_POP、μ_ADP 的 p/n）都可能变，Pb₂Bi₂Te₅ 最可能。变的方向现在不能判断。
    - **不受影响的**：形变势。0.4.19 的形变势减半错误只出现在 ISPIN = 2（自旋循环里重复累加归一化），我们的 SOC 计算 deformation.h5 只有一个自旋道；0.5.1 读这个文件的代码只改了 `np.prod`。BoltzTraP2 的结果（注意 14 的相同 τ 比较）也不受影响。
    - **处理**：L4-2 改为四个化合物都先用 AMSET 0.5.1 在原 12×12×2 能带上重跑（R0）。R0 与原结果之差就是版本影响，致密网格与 R0 比。`make_amset_dense.py` 生成的 AMSET 模板改为激活 `amset051`，版本不是 0.5.1 就退出；`analyze_amset_dense.py` 把 R0 的 S 当流程核对，σ、μ、PF 的变化记为版本影响（> 20 % 立即汇报）。同时请本地从原运行目录的 `amset.log` 横幅确认版本。
    - **在确认之前**：正文里的 AMSET 数字照旧只写“AMSET（PBE+SOC 能带）给出……”（注意 13），主线一句话只用相同 τ 的 1.9–5 倍（注意 14），这一点不用改。（2026-12-27：L4-2 已确认，主线加了含散射的 1.8–3.9 倍。）
    - **结论（2026-12-27）：** 四个化合物都已用 0.5.1 重算，正文和图用 dense_if1（注意 13 末条）；版本影响见 `结果/12_*` 的 `version_effect`。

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
| `脚本/make_hse_recheck.py` → `输入_L4-0_HSE复核/` | L4-0 的 HSE+SOC 复核输入（INCAR_pre / INCAR_hse / KPOINTS / KPOINTS_OPT / POSCAR） |
| `脚本/make_defect_site_test.py` → `输入_L4-1缺陷位点/` | L4-1 的 3×3×1 超胞输入，现共 68 个计算（必做 24 个），`manifest.json` 记录缺陷原子序号 |
| `脚本/analyze_defect_site_test.py` | L4-1 后处理：δ_c、δ_ab、键长、ELF 不对称、ΔΔE₂₊ / ΔΔE₃₊ 与判读；`--dry-run` 检查起始结构。输出 `结果/11_缺陷位点因果检验_*` |
| `脚本/check_control_valence.py` → `结果/23_对照离子价态.csv` | 三价对照在 A 位是否真的给出一个电子：Sb、Bi、Y、La 是，In 不是 |
| `脚本/make_cation_swap_soc.py` → `输入_L4-3_SOC单点/`；`脚本/analyze_cation_swap_soc.py` → `结果/24_阳离子互换_SOC.{csv,json}` | L4-3 的 SOC 复核：输入、后处理和结果（正文用这一组数） |
| `脚本/make_cation_swap_test.py` → `输入_L4-3阳离子互换/` | L4-3 输入：四个化合物各两个互换超胞（原化合物、In³⁺ / La³⁺ 对照）；Y³⁺ 的 4 个在 `输入_L4-1缺陷位点/` |
| `脚本/analyze_cation_swap.py` → `结果/22_阳离子互换.{csv,json}` | L4-3 后处理：S_host、S_X、D，按事先写定的规则判读 |
| `脚本/make_amset_dense.py` → `输入_L4-2_AMSET致密网格/` | L4-2 输入：两次 PBE+SOC 的 INCAR / KPOINTS / POSCAR，19 份 settings.yaml（R0、收敛测试、主运行、可选 ε∞），提交模板；先核对两次计算只差 k 网格。`manifest.json` 记录 POTCAR、deformation.h5 的 sha256 |
| `脚本/analyze_amset_dense.py` | L4-2 后处理：R0（AMSET 0.5.1，S 作流程核对，σ / μ / PF 的变化记为版本影响，注意 15）、插值收敛、致密与原结果的 S / μ / PF、PF_p/PF_n、与 BoltzTraP2 的电子 S 比较；`--dry-run` 自检，`--eigcheck` 核对重跑的致密本征值。输出 `结果/12_AMSET致密网格复核_*` |
| `脚本/mesh_dispersion_check.py` → `结果/15_网格对色散的影响.{csv,json}` | L4-2 补充：用致密 EIGENVAL 模拟 12×12×2 插值，比较 σ/τ 和 S，把 R0 → dense_if1 的变化拆成色散和散射；同时查插值因子 1 → 2 的能带收敛 |
| `脚本/check_hse_isym.py` → `结果/16_HSE带形复核.{csv,json}` | L4-0 补充：存档 HSE+SOC 能带、修正后的 HSE+SOC 自洽和 PBE+SOC 逐点对照；带隙改变对 10¹⁹、10²⁰ 输运的影响（常弛豫时间） |
| `脚本/pbe_soc_path_bands.py` → `结果/17_PBE_SOC路径能带.{csv,json}` | 能带图 a 的数据：把 AMSET、BoltzTraP2 用的 PBE+SOC 致密网格插值到高对称路径；JSON 里有带边位置、剪刀（与 AMSET 日志核对）和插值误差（与网格外的 DFT k 点核对） |
| `脚本/estimate_hse_valley_effect.py` → `结果/18_谷间高低对PF比的粗估.{csv,json}` | 粗估：修正后的 HSE 谷间高低对 PF_p/PF_n 的影响，含方法自身的检验；只看方向，不进正文（注意 13） |
| `脚本/bt2_dpt_pn.py` → `结果/13_BT2xDPT_p与n对比.{csv,json}` | 注意 14：致密网格 BoltzTraP2 × 声学形变势 τ。τ 相同时的 PF_p/PF_n 及其 S、σ/τ 分解；τ_p/τ_n 的四种算法（经典 BS / 全张量 × Seebeck 质量 / 电导质量）；与 AMSET 各机制迁移率对照 |
| `脚本/make_kl_inputs.py` → `输入_L5_晶格热导/` | L5 输入：四个化合物的 POSCAR（与电子输运链同一几何）；`conf_set.sh`，即 kl-dft-cpu 相对默认值的全部改动（PBE-D3、无 SOC、POTCAR、4×4×1、OVERSAMPLE 4、phono3py + symfc 拟合、phono3py LBTE）；`manifest.json`，记录参数理由、POSCAR 的 sha256、安全截断和 symfc 帧数估算（`--estimate`） |
| `脚本/analyze_kl_site.py` | L5 后处理（A、B 质量差的影响另由 `脚本/kl_equal_mass.py` 对照，2026-12-28）：按位点（A、B、Te1–Te3）分解三声子线宽、模式格林艾森参数和 κ 份额；按键给出 K2、K3、−K3/K2（B–Te2 孤对一侧、B–Te1 间隙一侧、A–Te）；按事先写定的规则判 H1 / H2；`--combine` 汇总四个化合物。已用对势弹簧的已知答案测试验证（H1、H2 各一组，RTA 与 LBTE） |
| `实验对照_20261221/` | 用户 2026-12-21 提供的实验数据（`原始/`：热导表、输运四联图、Hall、EDS、XRD）与对照结果；见该目录 README |
| `脚本/exp_transport.py` | 数字化输运四联图；用 Wiedemann–Franz 拆出 κ_L；Hall、EDS 表；导电类型与缺陷顶点、Seebeck 与 BoltzTraP2（Hall 浓度下）对照 |
| `脚本/exp_xrd.py` | 本文九层结构与候选物相的模拟 XRD（pymatgen），与实验谱叠放 → `实验对照_20261221/XRD_物相对照.png` |
| `结果/证据汇总.json` | C1–C6 的汇总数值 |
| `本地补算任务单.md` | 还需本地计算的项目、输入路径、设置、输出、判读 |
| `文献核查.md` | 已发表工作与本论点的关系 |
