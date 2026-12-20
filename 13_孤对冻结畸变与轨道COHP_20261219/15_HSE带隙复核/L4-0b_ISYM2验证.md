# L4-0b：ISYM = 2 的验证（PBE+SOC 预步骤，12×12×2）

按任务单 f03c0ca 的更正：ISYM = 3 在 vasp_ncl 6.4.3 下崩溃，改用 **ISYM = 2**（自动 Γ 12×12×2 网格，其余同原 INCAR_band）。

## 1. 两个 PBE+SOC 预步骤的对比（12×12×2）

| 量 | ISYM = 0（自动网格 → 288 k） | ISYM = 2（38 个不可约 k） | 差 |
|---|---|---|---|
| 总能 E0（eV） | −34.08331713 | −34.08331708 | **5×10⁻⁸** |
| E-fermi（eV） | 6.8747 | 6.8748 | **0.1 meV** |
| Γ 处带隙（eV，EIGENVAL） | 0.252061 | 0.252074 | **0.013 meV** |
| 全网格最小带隙（eV） | 0.252061（在 Γ） | 0.252074（在 Γ） | 0.013 meV |
| NKPTS / NKDIM | 288 / 288 | 38 / 38 | — |

**三项都 < 1 meV → ISYM = 2 的 PBE+SOC 预步骤与 ISYM = 0 等价 ✓。**

（ISYM=0 的 OUTCAR/EIGENVAL 来自 HanHai 上已完成的 657470 预步骤；ISYM=2 的来自 HanHai 上跑通的 b_isym2 测试。两者都是 PBE+SOC、同一 POTCAR（Sb/Te/Sn_d）、同一 KPOINTS（Γ 12×12×2）。）

## 2. 接下来的作业（jzzn）

- L4-0b ISYM=2 的 HSE：等预步骤完成后提交（`15_HSE带隙复核/L4-0b_Sn2Sb2Te5_ISYM2/`，192 ranks）。
- 小网格对照：Γ 6×6×2，ISYM=2 与 ISYM=0 各一个 HSE SCF（`15_HSE带隙复核/L4-0b_小网格对照_6x6x2/{ISYM2,ISYM0}/`，先预步骤再 HSE）。
- 判据：Γ 处带隙差 ≤ 5 meV 即认为 ISYM = 2 的 Fock 展开正确。

（集群切换：按用户指示 2026-12-20 起不在 HanHai 计算；HanHai 上的 657464 / 658615 / 657475 已取消，全部改在 jzzn 重跑。jzzn 的 VASP 用 `software/vasp.6.4.3/bin/vasp_ncl`（与原 HSE 计算同一二进制）与 `vasp.6.4.3-optcell/bin/vasp_std`（L4-1，与 HanHai 已完成的 28 个一致），模块 aocc/4.1.0 + openmpi/4.1.5-aocc，QOS regular。）
