#!/usr/bin/env python3
"""由 slab / 体相 LOCPOT 计算电离能 IP、电子亲和能 EA 与功函数 Φ。

对齐公式（能量单位 eV，LOCPOT 为 LVHAR 写出的静电势能）：
  ΔV      = V_vac − V̄_slab(中部，按一个体相 c 周期做宏观平均)
  IP_X    = ΔV − (E_VBM − V̄_bulk)_X        X = PBE+SOC 或 HSE06+SOC 体相
  EA_X    = IP_X − E_g,X
  Φ(E_F)  = IP_HSE − (E_F − E_VBM)          E_F 取缺陷平衡费米能级（相对 VBM）
另给出 slab 直接值 Φ_slab = V_vac − E_F(slab OUTCAR)，只作对照（本征 slab，E_F 在带隙内不定）。

目录约定（每个材料，即 gen_slab_inputs.py 生成的结构，算完后原地放输出）：
  <材料>/slab_2NL/{LOCPOT,OUTCAR,slab_info.json}  slab_3NL 同（可缺）
  <材料>/bulk_PBE_SOC/{LOCPOT,OUTCAR,EIGENVAL}
  <材料>/bulk_HSE_SOC/{LOCPOT,OUTCAR,EIGENVAL}      （可缺，缺时只给 PBE 结果）

用法：python3 analyze_workfunction.py <13_功函数_slab输入 目录> [--repo <仓库根>] [--materials ...]
只依赖 numpy；有 matplotlib 时另画平面平均势图。
"""
import argparse
import csv
import io
import json
import re
import zipfile
from pathlib import Path

import numpy as np

MATERIALS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]


# ---------------------------------------------------------------- 读文件
def read_locpot(path):
    """返回 (lattice 3x3, grid (ngx,ngy,ngz), data[nz,ny,nx])；只读第一个数据块。"""
    with open(path) as fh:
        lines = fh.readlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[i].split()[:3]] for i in range(2, 5)]) * scale
    i = 5
    if not lines[i].split()[0].lstrip("-").isdigit():   # VASP5 元素行
        i += 1
    nat = sum(int(x) for x in lines[i].split())
    i += 1
    if lines[i].strip()[0] in "Ss":                        # Selective dynamics
        i += 1
    i += 1 + nat                                           # 坐标类型行 + 原子坐标
    while not lines[i].split():
        i += 1
    ngx, ngy, ngz = (int(x) for x in lines[i].split()[:3])
    ntot = ngx * ngy * ngz
    vals = np.fromstring(" ".join(lines[i + 1:i + 1 + (ntot + 4) // 5 + 1]), sep=" ")[:ntot]
    if vals.size != ntot:
        raise ValueError(f"{path}: 数据点 {vals.size} != {ntot}")
    return lat, (ngx, ngy, ngz), vals.reshape(ngz, ngy, ngx)


def outcar_values(path):
    txt = Path(path).read_text(errors="ignore")
    nelect = float(re.search(r"NELECT\s*=\s*([\d.]+)", txt).group(1))
    ef = re.findall(r"E-fermi\s*:\s*(-?[\d.]+)", txt)
    nonc = bool(re.search(r"LNONCOLLINEAR\s*=\s*T", txt)) or bool(re.search(r"LSORBIT\s*=\s*T", txt))
    return nelect, (float(ef[-1]) if ef else None), nonc


def band_edges_eigenval(path, nelect, noncollinear):
    """VBM/CBM（所有 k 点，含零权重路径点）。"""
    lines = Path(path).read_text().splitlines()
    ispin = int(lines[0].split()[3])
    _, nk, nb = (int(x) for x in lines[5].split()[:3])
    nocc = int(round(nelect)) if (noncollinear or ispin == 2) else int(round(nelect / 2))
    E = []
    i = 7
    for _ in range(nk):
        while not lines[i].split():
            i += 1
        i += 1  # k 点行
        E.append([float(lines[i + b].split()[1]) for b in range(nb)])
        i += nb
    E = np.array(E)
    if ispin == 2 and not noncollinear:
        raise NotImplementedError("自旋极化 EIGENVAL 未实现；本项目均为 SOC 非共线")
    return E[:, nocc - 1].max(), E[:, nocc].min()


# ---------------------------------------------------------------- 势分析
def planar_average(data):
    return data.mean(axis=(1, 2))


def macro_average(pav, cz, window):
    """沿 z 做宽度 window(Å) 的周期性盒式平均。"""
    nz = pav.size
    w = max(1, int(round(window / cz * nz)))
    k = np.ones(w) / w
    ext = np.concatenate([pav[-w:], pav, pav[:w]])
    return np.convolve(ext, k, mode="same")[w:w + nz]


def analyse_slab(d, c_bulk):
    lat, grid, data = read_locpot(d / "LOCPOT")
    cz = lat[2, 2]
    z = np.arange(grid[2]) / grid[2]
    pav = planar_average(data)
    info = json.loads((d / "slab_info.json").read_text())
    z0, z1 = info["slab_z_range_frac"]
    vac = cz - (z1 - z0) * cz
    # 真空区：离两侧表面原子都超过 vac/4 的部分（真空中心一半）
    dist = np.minimum((z - z1) % 1.0, (z0 - z) % 1.0) * cz
    in_vac = (((z > z1) | (z < z0)) & (dist > vac / 4))
    v_vac = pav[in_vac].mean()
    vac_ptp = np.ptp(pav[in_vac])
    mac = macro_average(pav, cz, c_bulk)
    iz = int(round(0.5 * grid[2])) % grid[2]
    v_mid = mac[iz]
    # 中部平台性：中心 ±2 Å 宏观平均的起伏
    win = np.abs(z - 0.5) * cz < 2.0
    _, ef, _ = outcar_values(d / "OUTCAR")
    return dict(V_vac=v_vac, V_vac_peak_to_peak=vac_ptp, V_slab_mid_macro=v_mid,
                V_mid_ptp_2A=float(np.ptp(mac[win])), dV=v_vac - v_mid, E_F_slab=ef,
                Phi_slab_direct=(v_vac - ef) if ef is not None else None,
                _z=z * cz, _pav=pav, _mac=mac)


def analyse_bulk(d):
    _, _, data = read_locpot(d / "LOCPOT")
    vbar = float(data.mean())
    nelect, ef, nonc = outcar_values(d / "OUTCAR")
    vbm, cbm = band_edges_eigenval(d / "EIGENVAL", nelect, nonc)
    return dict(V_bulk_avg=vbar, E_VBM=vbm, E_CBM=cbm, E_g=cbm - vbm, E_VBM_minus_Vavg=vbm - vbar)


def defect_fermi_levels(repo, m):
    z = Path(repo) / "03_缺陷形成能与PN型数据" / f"{m}.zip"
    if not z.exists():
        return []
    with zipfile.ZipFile(z) as zf:
        d = json.load(io.TextIOWrapper(zf.open("计算结果/全部顶点计算结果.json"), encoding="utf-8"))
    return [dict(vertex=r["vertex"], E_F_minus_VBM=r["E_F_eq_relative_VBM_eV"],
                 type=r.get("carrier_type_model")) for r in d]


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir", nargs="?", default=".")
    ap.add_argument("--repo", default=None, help="仓库根目录（读缺陷费米能级与 HSE 带隙）")
    ap.add_argument("--materials", nargs="+", default=MATERIALS)
    a = ap.parse_args()
    wd = Path(a.workdir)
    repo = Path(a.repo) if a.repo else wd.parent
    results, rows = {}, []
    for m in a.materials:
        md = wd / m
        if not md.exists():
            continue
        bulk = {}
        for tag in ("PBE_SOC", "HSE_SOC"):
            bd = md / f"bulk_{tag}"
            if all((bd / f).exists() for f in ("LOCPOT", "OUTCAR", "EIGENVAL")):
                bulk[tag] = analyse_bulk(bd)
        poscar = (md / "bulk_PBE_SOC" / "POSCAR").read_text().splitlines()
        c_bulk = float(np.linalg.norm([float(x) for x in poscar[4].split()[:3]])) * float(poscar[1])
        slabs = {}
        for sd in sorted(md.glob("slab_*NL")):
            if (sd / "LOCPOT").exists() and (sd / "OUTCAR").exists():
                slabs[sd.name] = analyse_slab(sd, c_bulk)
        if not slabs or not bulk:
            print(f"[{m}] 缺 slab 或体相输出，跳过")
            continue
        res = {"c_bulk_A": c_bulk, "bulk": bulk, "slabs": {}, "IP_EA": {}}
        for sn, s in slabs.items():
            res["slabs"][sn] = {k: v for k, v in s.items() if not k.startswith("_")}
            np.savetxt(md / sn / "planar_average.dat", np.c_[s["_z"], s["_pav"], s["_mac"]],
                       header="z(A)  planar_avg(eV)  macro_avg(eV, window=c_bulk)", fmt="%.6f")
            for tag, b in bulk.items():
                ip = s["dV"] - b["E_VBM_minus_Vavg"]
                res["IP_EA"][f"{sn}|{tag}"] = dict(IP=ip, EA=ip - b["E_g"], E_g=b["E_g"])
                rows.append(dict(material=m, slab=sn, bulk=tag, dV=round(float(s["dV"]), 4),
                                 VBM_minus_Vavg=round(float(b["E_VBM_minus_Vavg"]), 4),
                                 IP=round(float(ip), 4), EA=round(float(ip - b["E_g"]), 4), E_g=round(float(b["E_g"]), 4),
                                 Phi_slab_direct=None if s["Phi_slab_direct"] is None
                                 else round(float(s["Phi_slab_direct"]), 4),
                                 V_vac_ptp=round(float(s["V_vac_peak_to_peak"]), 4),
                                 V_mid_ptp_2A=round(float(s["V_mid_ptp_2A"]), 4)))
        # 功函数随缺陷平衡费米能级：用最厚 slab + HSE（缺 HSE 时用 PBE）
        best_slab = sorted(slabs)[-1]
        tag = "HSE_SOC" if "HSE_SOC" in bulk else "PBE_SOC"
        ip = res["IP_EA"][f"{best_slab}|{tag}"]["IP"]
        res["Phi_vs_defect_EF"] = dict(
            basis=f"{best_slab} + bulk_{tag}",
            values=[dict(v, Phi=round(float(ip - v["E_F_minus_VBM"]), 4)) for v in defect_fermi_levels(repo, m)])
        results[m] = res
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(6, 3.2))
            s = slabs[best_slab]
            ax.plot(s["_z"], s["_pav"], lw=0.8, label="planar avg")
            ax.plot(s["_z"], s["_mac"], lw=1.4, label="macro avg")
            ax.axhline(s["V_vac"], ls="--", c="k", lw=0.8)
            ax.set_xlabel("z (Å)"); ax.set_ylabel("V (eV)")
            ax.set_title(f"{m} {best_slab}: ΔV = {s['dV']:.3f} eV"); ax.legend(fontsize=8)
            fig.tight_layout(); fig.savefig(md / f"{m}_{best_slab}_potential.png", dpi=200); plt.close(fig)
        except ImportError:
            pass
    out = wd / "功函数结果.json"
    out.write_text(json.dumps(results, indent=2, ensure_ascii=False, default=float) + "\n")
    if rows:
        with open(wd / "功函数结果.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader(); w.writerows(rows)
        for r in rows:
            print(r)
    print("写出", out)


if __name__ == "__main__":
    main()
