# 13 功函数 / 电离能：slab 计算输入（2026-12-07）

本目录只有**输入文件和脚本，尚未运行 DFT**。体相计算没有真空能级，功函数必须补 slab 计算；体相缺陷给出的是 E_F − E_VBM，两者合起来才得到 Φ。

## 结构

- 来源：`12_能带绘图_20261021/源数据/<材料>/POSCAR`（PBE-D3 几何，与 HSE+SOC 能带同源），元素顺序不变，POTCAR 可直接复用。
- 体相每胞 1 个九原子层（NL）：Te–B–Te–A–Te–A–Te–B–Te。slab 沿 c 平移堆叠 n 个 NL，从层间 Te–Te 范德华间隙截断，得到 (0001) 面，上下都是完整 Te 面。
- slab 有反演对称，上下表面等价、无净偶极，INCAR 中偶极修正默认关闭。
- 冻结体相几何，不做表面弛豫；最短键长与体相一致（3.01–3.09 Å）。真空 20 Å。

| 材料 | 2NL 原子数 / c (Å) | 3NL 原子数 / c (Å) |
|---|---|---|
| Sn₂Sb₂Te₅ | 18 / 51.90 | 27 / 69.12 |
| Sn₂Bi₂Te₅ | 18 / 52.18 | 27 / 69.53 |
| Pb₂Sb₂Te₅ | 18 / 52.35 | 27 / 69.79 |
| Pb₂Bi₂Te₅ | 18 / 52.60 | 27 / 70.17 |

（精确值见各 `slab_*/slab_info.json` 与 `生成记录.json`。）

## 每个材料的计算

| 目录 | 内容 | 必需 | 作用 |
|---|---|---|---|
| `slab_2NL` | PBE+SOC 单点，`LVHAR`，k 12×12×1 | 是 | 真空能级与 slab 中部势 → ΔV |
| `slab_3NL` | 同上，27 原子 | 建议 | 检查 ΔV 随厚度收敛（差 < 0.05 eV 即可只用 2NL） |
| `bulk_PBE_SOC` | 体相 PBE+SOC 单点，`LVHAR`，k 12×12×4 | 是 | (E_VBM − V̄)_PBE，与 slab 同泛函同参数 |
| `bulk_HSE_SOC` | 原 step4 HSE+SOC INCAR 只加 `LVHAR`，k 为 step4 的 38 个有权重点 | 建议 | (E_VBM − V̄)_HSE，给出 HSE 级 IP/EA |

- 参数与已有计算一致：ENCUT 370、`PREC = Accurate`、`LASPH`、`LREAL = .FALSE.`、SOC (`GGA_COMPAT = .FALSE.`、`LMAXMIX = 4`)。
- `bulk_HSE_SOC` 设 `ISTART = 1`：把原 step4 的 WAVECAR 放进来续算最快；没有 WAVECAR 时建议先用 `bulk_PBE_SOC` 的 WAVECAR（需在那里改 `LWAVE = .TRUE.`）。
- `NCORE`/`KPAR` 留空（注释），按集群设置。POTCAR 与原体相计算相同，按 POSCAR 元素顺序拼接。
- 只要 ΔV 时 slab 可关 SOC 省时（静电势几乎不变）；但 slab 与 `bulk_PBE_SOC` 应保持同一设置。

## 算完后

把 LOCPOT、OUTCAR、EIGENVAL（体相）留在各自目录，然后：

```bash
python3 13_功函数_slab输入/脚本/analyze_workfunction.py 13_功函数_slab输入 --repo .
```

输出 `功函数结果.json/.csv`、各 slab 的 `planar_average.dat`（有 matplotlib 时另画势曲线）：

- ΔV = V_vac − V̄_slab中部（宏观平均窗口 = 体相 c）
- IP = ΔV − (E_VBM − V̄)_体相；EA = IP − E_g（PBE、HSE 各一套）
- Φ = IP_HSE − (E_F − E_VBM)，E_F 逐个取 `03_缺陷形成能与PN型数据` 各化学势顶点的平衡费米能级
- 对照：Φ_slab = V_vac − E_F(slab OUTCAR)，本征 slab 的 E_F 在带隙中不确定，只作参考
- 质控：`V_vac_ptp`（真空平台起伏，应 < 0.01 eV）、`V_mid_ptp_2A`（slab 中部宏观平均起伏）、2NL 与 3NL 的 ΔV 差

## 近似与边界

- ΔV 用 PBE 静电势，带边用 HSE：标准的“PBE 对齐 + 杂化泛函带边”做法，静电势对泛函不敏感。
- 只算 (0001) 范德华解理面，即实验最常测的面；其他晶面功函数可能不同。
- 未弛豫表面；vdW 解理面弛豫通常很小，需要时可放开外侧 Te 层再算一次比较。
- 缺陷平衡 E_F 沿用 03 目录的原近似模型（见其压缩包说明）。

## 脚本

- `脚本/gen_slab_inputs.py`：重新生成本目录全部输入（可改 `--vacuum`、`--nl`、`--kxy`）。
- `脚本/analyze_workfunction.py`：上述后处理，只依赖 numpy；已用合成 LOCPOT/EIGENVAL 验证对齐公式。
