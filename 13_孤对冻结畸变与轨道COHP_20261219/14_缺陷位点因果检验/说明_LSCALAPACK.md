# L4-1 在 jzzn 上重跑两个单点时的 `LSCALAPACK = .FALSE.`

## 背景

L4-1 的 30 个计算里，28 个在 HanHai 上完成（`taskflow/vasp.6.4.3-optcell/bin/vasp_std`，build Sep 9 2026，**没有编 scaLAPACK**）。
按用户指示 2026-12-20 起不在 HanHai 计算，剩下的 `La_A@host` 与 `Sr_B@cen` 改在 **jzzn** 重跑（`vasp.6.4.3-optcell/bin/vasp_std`，build Jun 8 2026）。

## 现象

jzzn 的该二进制**编译了 scaLAPACK**：INCAR_sp（`NPAR = 1`、没有写 `LSCALAPACK`）时，VASP 打印 `scaLAPACK will be used`，第 1 个电子步就失败：

```
Error EDDDAV: Call to ZHEGV failed. Returncode = 7 1 8
```

弛豫（`INCAR_relax`，默认 NPAR，OUTCAR 显示 `distr: one band on NCORE= 1 cores, 96 groups`）不走 scaLAPACK，正常收敛；
所以只有单点（`NPAR = 1`）受影响。HanHai 上 28 个单点因为那份二进制没有 scaLAPACK，没有这个问题。

## 处理

在 `La_A@host/sp/INCAR` 与 `Sr_B@cen/sp/INCAR` 末尾各加一行 **`LSCALAPACK = .FALSE.`**（只改特征值求解路径，不改任何物理参数），重投后两个单点都正常完成：

| run | 弛豫步 | sp E0 (eV) | δ_c (Å) | δ_ab (Å) | dELF_t1.0 |
|---|---|---|---|---|---|
| La_A@host | 13 | −338.21543524 | −0.0308 | 0.0 | +0.0048 |
| Sr_B@cen | 14 | −334.25548693 | 0.0168 | 0.0013 | −0.0055 |

这与 HanHai 上 28 个单点的计算行为一致（无 scaLAPACK 的内部对角化）。**其余 28 个 run 的 INCAR 没有任何改动。**

（`analyze_defect_site_test.py` 与 `l41_followup.py` 在 30/30 齐全后重跑，见 `14_…/结果/11_*` 与 `14_…/结果/14_L4-1补充判读.*`。）
