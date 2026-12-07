#!/usr/bin/env python3
"""由体相 POSCAR 生成 A2B2Te5 (0001) 范德华解理面 slab 及配套 INCAR/KPOINTS。

体相原胞为 P-3m1、每胞 1 个九原子层 (NL)：Te-B-Te-A-Te-A-Te-B-Te，
中心 Te 在 z=0，范德华间隙在 z=0.5 附近。沿 c 平移堆叠 n 个 NL，
从间隙处截断，上下各露出完整 Te 面；slab 具有反演对称，上下表面等价，
无净偶极，不需要偶极修正。

用法：python3 gen_slab_inputs.py <仓库根目录> [--vacuum 20] [--nl 2 3]
只依赖 numpy。
"""
import argparse
import json
from pathlib import Path

import numpy as np

MATERIALS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
SRC = "12_能带绘图_20261021/源数据"
OUT = "13_功函数_slab输入"


def read_poscar(path):
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1])
    lat = np.array([[float(x) for x in lines[i].split()[:3]] for i in range(2, 5)]) * scale
    species = lines[5].split()
    counts = [int(x) for x in lines[6].split()]
    assert lines[7].strip()[0] in "Dd", "只支持 Direct 坐标"
    n = sum(counts)
    frac = np.array([[float(x) for x in lines[8 + i].split()[:3]] for i in range(n)])
    labels = [s for s, c in zip(species, counts) for _ in range(c)]
    return lat, species, counts, frac, labels


def build_slab(lat, species, frac, labels, n_nl, vacuum):
    c = lat[2, 2]
    assert abs(lat[2, 0]) < 1e-6 and abs(lat[2, 1]) < 1e-6, "c 轴须沿 z"
    f = frac.copy()
    f[:, 2] = (f[:, 2] + 0.5) % 1.0 - 0.5          # 以中心 Te 为原点，NL 落在 (-0.5, 0.5)
    z_nl = f[:, 2] * c
    half = z_nl.max()
    assert abs(z_nl.min() + half) < 1e-4, "NL 不对称，检查结构"
    gap = c - 2 * half                                # 层间 Te-Te 距离 (沿 z)
    thick = (n_nl - 1) * c + 2 * half
    c_new = thick + vacuum
    atoms = []
    for i in range(n_nl):
        for (fx, fy, _), z, lab in zip(f, z_nl, labels):
            atoms.append((lab, fx % 1.0, fy % 1.0, z + i * c))
    zs = np.array([a[3] for a in atoms])
    shift = c_new / 2 - (zs.min() + zs.max()) / 2   # slab 居中
    new_lat = lat.copy()
    new_lat[2] = [0.0, 0.0, c_new]
    ordered = []
    for s in species:                                 # 元素顺序与体相一致 -> POTCAR 可直接复用
        ordered += sorted([a for a in atoms if a[0] == s], key=lambda a: a[3])
    counts = [sum(1 for a in atoms if a[0] == s) for s in species]
    info = dict(n_NL=n_nl, natoms=len(atoms), c_bulk_A=round(c, 6),
                vdW_gap_z_A=round(gap, 4), slab_thickness_A=round(thick, 4),
                vacuum_A=round(vacuum, 4), c_slab_A=round(c_new, 4),
                slab_center_z_frac=0.5, slab_z_range_frac=[round((zs.min() + shift) / c_new, 6),
                                                           round((zs.max() + shift) / c_new, 6)])
    return new_lat, counts, [(a[0], a[1], a[2], (a[3] + shift) / c_new) for a in ordered], info


def write_poscar(path, title, lat, species, counts, atoms):
    out = [title, "    1.0"]
    out += ["  %20.14f %20.14f %20.14f" % tuple(v) for v in lat]
    out += ["   " + "   ".join(species), "   " + "   ".join(str(c) for c in counts), "Direct"]
    out += ["  %18.14f %18.14f %18.14f   %s" % (a[1], a[2], a[3], a[0]) for a in atoms]
    Path(path).write_text("\n".join(out) + "\n")


INCAR_SLAB = """SYSTEM   = {name} (0001) slab {nl}NL, vac {vac:.0f} A, PBE+SOC, work function
# ---- 电子结构：与体相 HSE 能带同一套 ENCUT/POTCAR，泛函用 PBE（只为得到静电势差 ΔV）
ISTART   = 0
ICHARG   = 2
PREC     = Accurate
ENCUT    = 370
GGA      = PE
LASPH    = .TRUE.
LREAL    = .FALSE.
ALGO     = Normal
EDIFF    = 1E-6
NELM     = 200
NELMIN   = 6
ISMEAR   = 0
SIGMA    = 0.01
# ---- 单点，冻结体相几何（vdW 解理面弛豫很小，第一轮不弛豫）
IBRION   = -1
NSW      = 0
ISYM     = 0
# ---- SOC（与体相一致；只要 ΔV 可关 SOC 省时，ΔV 几乎不变）
LSORBIT  = .TRUE.
GGA_COMPAT = .FALSE.
LMAXMIX  = 4
SAXIS    = 0 0 1
MAGMOM   = {magmom}*0
# ---- 输出：LVHAR 只写静电势 (Hartree+离子) 到 LOCPOT，功函数标准做法
LVHAR    = .TRUE.
LCHARG   = .FALSE.
LWAVE    = .FALSE.
LORBIT   = 11
NEDOS    = 3001
# ---- slab 上下对称、无净偶极，默认不加偶极修正；若改成非对称表面再打开：
# LDIPOL = .TRUE.
# IDIPOL = 3
# ---- 并行按集群调整
# NCORE  = 8
# KPAR   = 4
"""

INCAR_BULK_PBE = """SYSTEM   = {name} bulk PBE+SOC reference for work-function alignment
# 与 slab 同参数；用于 (E_VBM - V_avg)_bulk 及与 slab 中部势对齐
ISTART   = 0
ICHARG   = 2
PREC     = Accurate
ENCUT    = 370
GGA      = PE
LASPH    = .TRUE.
LREAL    = .FALSE.
ALGO     = Normal
EDIFF    = 1E-7
NELM     = 200
NELMIN   = 6
ISMEAR   = 0
SIGMA    = 0.01
IBRION   = -1
NSW      = 0
ISYM     = 0
LSORBIT  = .TRUE.
GGA_COMPAT = .FALSE.
LMAXMIX  = 4
SAXIS    = 0 0 1
MAGMOM   = {magmom}*0
LVHAR    = .TRUE.
LCHARG   = .FALSE.
LWAVE    = .FALSE.
LORBIT   = 11
NEDOS    = 3001
# NCORE  = 8
# KPAR   = 4
"""


def bulk_hse_incar(src_incar, name):
    """沿用 step4 HSE+SOC INCAR，只加 LVHAR，去掉能带路径相关项。"""
    keep = []
    for line in Path(src_incar).read_text().splitlines():
        key = line.split("=")[0].strip().upper()
        if key in ("SYSTEM", "KPOINTS_OPT_NKBATCH", "LVHAR", "LWAVE", "LCHARG"):
            continue
        keep.append(line)
    head = [f"SYSTEM   = {name} bulk HSE06+SOC SCF + LVHAR (work-function alignment)",
            "# 由 12_能带绘图_20261021/源数据/" + name + "/INCAR_band 改写：只增加 LVHAR，",
            "# 去掉 KPOINTS_OPT；ISTART=1 时可放入原 step4 的 WAVECAR 续算，收敛很快"]
    tail = ["LVHAR    = .TRUE.", "LCHARG   = .FALSE.", "LWAVE    = .FALSE."]
    return "\n".join(head + keep + tail) + "\n"


def weighted_kpoints(src_kpoints, name):
    """从 step4 KPOINTS 中只保留有权重的均匀网格点（去掉零权重能带路径）。"""
    lines = Path(src_kpoints).read_text().splitlines()
    pts = [l for l in lines[3:] if l.split() and float(l.split()[3]) > 0]
    hdr = f"{name} HSE SCF: {len(pts)} weighted k-points copied from step4 KPOINTS (path removed)"
    return "\n".join([hdr, str(len(pts)), "Reciprocal"] + pts) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", nargs="?", default=".")
    ap.add_argument("--vacuum", type=float, default=20.0)
    ap.add_argument("--nl", type=int, nargs="+", default=[2, 3])
    ap.add_argument("--kxy", type=int, default=12, help="面内 k 网格，与体相 step4 SCF (1/12) 一致")
    ap.add_argument("--kz-bulk", type=int, default=4)
    a = ap.parse_args()
    root = Path(a.root)
    summary = {}
    for m in MATERIALS:
        src = root / SRC / m
        lat, species, counts, frac, labels = read_poscar(src / "POSCAR")
        md = root / OUT / m
        summary[m] = {"bulk_poscar": str((src / "POSCAR").relative_to(root)), "species_order": species}
        for n in a.nl:
            d = md / f"slab_{n}NL"
            d.mkdir(parents=True, exist_ok=True)
            nlat, ncnt, atoms, info = build_slab(lat, species, frac, labels, n, a.vacuum)
            write_poscar(d / "POSCAR", f"{m} (0001) slab {n}NL vdW-cleaved, vacuum {a.vacuum:.1f} A",
                         nlat, species, ncnt, atoms)
            (d / "INCAR").write_text(INCAR_SLAB.format(name=m, nl=n, vac=a.vacuum, magmom=3 * len(atoms)))
            (d / "KPOINTS").write_text(f"Gamma {a.kxy}x{a.kxy}x1 for slab\n0\nGamma\n  {a.kxy} {a.kxy} 1\n  0 0 0\n")
            (d / "slab_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n")
            summary[m][f"slab_{n}NL"] = info
        d = md / "bulk_PBE_SOC"
        d.mkdir(parents=True, exist_ok=True)
        (d / "POSCAR").write_text((src / "POSCAR").read_text())
        (d / "INCAR").write_text(INCAR_BULK_PBE.format(name=m, magmom=3 * len(labels)))
        (d / "KPOINTS").write_text(f"Gamma {a.kxy}x{a.kxy}x{a.kz_bulk} bulk\n0\nGamma\n  {a.kxy} {a.kxy} {a.kz_bulk}\n  0 0 0\n")
        d = md / "bulk_HSE_SOC"
        d.mkdir(parents=True, exist_ok=True)
        (d / "POSCAR").write_text((src / "POSCAR").read_text())
        (d / "INCAR").write_text(bulk_hse_incar(src / "INCAR_band", m))
        (d / "KPOINTS").write_text(weighted_kpoints(src / "KPOINTS", m))
    (root / OUT / "生成记录.json").write_text(json.dumps(
        dict(vacuum_A=a.vacuum, n_NL=a.nl, kxy=a.kxy, kz_bulk=a.kz_bulk, materials=summary),
        indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
