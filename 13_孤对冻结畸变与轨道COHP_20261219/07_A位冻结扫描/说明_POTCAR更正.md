# 07_A位冻结扫描/说明.md 的 POTCAR 更正（新增文件，不改原文）

**更正对象**：`13_…/07_A位冻结扫描/说明.md` 中"POTCAR 同 03"这句话不准确。

## 实际情况

- **07 的 28 个单点**用的 POTCAR 是 `potpaw_PBE_64` 的 **Sn / Sb / Pb / Bi / Te（不含半芯 d）**，母体化合物 NELECT = **48**（OUTCAR 的 TITEL：PAW_PBE Sn 08Apr2002、Sb 06Sep2000、Pb 08Apr2002、Bi 08Apr2002、Te 08Apr2002）。
- **03_轨道分解COHP（以及 02_能量与ELF）的原计算**用的是含半芯 d 的 **Sn_d / Pb_d / Bi_d** + Sb，NELECT = **88**。
- **09_Pb2Bi2Te5_设置统一**（L1-4）同样用的是**不含半芯 d** 的 Pb、Bi（NELECT = 48），不是 03 的 POTCAR。

## 影响与处理

- 半芯 d 会把 5d 壳层算进价电子密度：原 02 的 ΔELF(B, λ=1) 里 Bi 只有 0.053–0.054、Sb 0.110–0.117（Bi ≈ Sb 的一半）；同一 λ=1 结构改用不含半芯 d 的 POTCAR（即 07 的 `dz_p000`）后 Bi 为 0.089–0.094，Sb 只比 Bi 高 5–25 %。**主图 d 用的是 07 的这组数据。**
- 本轮（任务单第八节）把 λ=0 的 ELF（`11_ELF统一POTCAR_lambda0/`）与 In³⁺ 对照（`12_In替代ELF对照_无半芯d/`，用不含半芯 d 的 `In`）也统一到同一 POTCAR 家族；Pb₂Bi₂Te₅ 的 LOBSTER 仍用 03 的 Bi_d/Te/Pb_d（`13_Pb2Bi2Te5_LOBSTER统一设置/`），因为 LOBSTER 的基组写的是 Bi 5d 6s 6p / Pb 5d 6s 6p。
- **能量学量的提示**：07 的 k_A（13.0–13.6 eV/Å²）、c₄、Fz(A) 是在"无半芯 d"的 POTCAR 下得到的，而 02 的 k_B（7.5–7.8 eV/Å²）是"含半芯 d"的 POTCAR；两者不是同一套 POTCAR。经验上 POTCAR 的选择对能量/力的小差异影响远小于对 ELF 的影响，若正文要严格并排比较 k_A 与 k_B，建议注明各自 POTCAR，或补算 B 位扫描。**本文件仅作记录，未改动 07 的数值与脚本。**

（同一套 POTCAR 家族的 ELF 数值核对见 `14_…/结果/10_ELF与POTCAR一致性.csv`，由 `14_…/脚本/check_elf_potcar.py` 生成。）
