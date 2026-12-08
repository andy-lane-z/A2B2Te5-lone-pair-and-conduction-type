#!/usr/bin/env python3
"""把 HSE+SOC 路径能带上的各价带/导带谷换算到真空零点。

输入：
  功函数结果.json（analyze_workfunction.py 输出，取 IP/EA）
  12_能带绘图_20261021/源数据/<材料>/{投影_解析.npz, band_klabels.txt, band_summary.json}

谷的定义：顶价带 VB1 的路径局部极大（导带 CB1 的局部极小），能量在带边 WINDOW 内；
按该点（Kramers 对平均）的轨道份额分类：
  S 谷：A-s > A-p + B-p          （A 位 ns–Te 5p 反键，孤对相关）
  P 谷：A-p + B-p >= 25% 且 > A-s （阳离子 p，Γ 附近反转后的态）
  其他：以上都不满足（如 A 点 B-s/Te-p 混合态）
绝对位置：E_abs = −IP + (E − E_VBM)_路径；导带 E_abs = −IP + (E − E_VBM)_路径，
即与价带共用同一 IP，导带底绝对位置因此 = −IP + E_g(路径)。

IP 用 HSE 体相 + slab（无 HSE 时退回 PBE，并标注）。体相 SCF 网格上的 VBM 与路径 VBM
（band_summary.json 绝对本征值，同一 INCAR/结构）之差 δ 用于修正：IP_路径 = IP − δ。

用法：python3 valley_alignment.py <功函数结果.json> --repo <仓库根> [--slab slab_2NL] [--out <目录>]
只依赖 numpy。
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

MATERIALS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
WINDOW = 0.40  # eV
SRC = "12_能带绘图_20261021/源数据"


def path_labeler(kd, labels):
    def where(ik):
        x = kd[ik]
        for (a, xa), (b, xb) in zip(labels[:-1], labels[1:]):
            if abs(x - xa) < 1e-3:
                return a
            if abs(x - xb) < 1e-3:
                return b
            if xa < x < xb:
                return f"{a}→{b} {(x - xa) / (xb - xa):.2f}"
        return f"k={x:.3f}"
    return where


def local_extrema(y, kd):
    """y 的局部极大（含路径断点两侧端点），返回下标。"""
    out = []
    n = len(y)
    for k in range(n):
        left = y[k - 1] if k > 0 and kd[k] - kd[k - 1] > 1e-6 else -np.inf
        right = y[k + 1] if k < n - 1 and kd[k + 1] - kd[k] > 1e-6 else -np.inf
        if y[k] >= left and y[k] >= right:
            out.append(k)
    return out


def classify(f, cats, A, B):
    s = f[cats.index(f"{A}-s")]
    cp = f[cats.index(f"{A}-p")] + f[cats.index(f"{B}-p")]
    if s > cp:
        return "S"
    if cp >= 0.25 and cp > s:
        return "P"
    return "other"


def valleys(repo, m):
    d = np.load(Path(repo) / SRC / m / "投影_解析.npz", allow_pickle=True)
    E, F, kd, nv = d["E"], d["frac"], d["kdist"], int(d["nv"][0])
    cats = [str(c) for c in d["cats"]]
    B, A = cats[0].split("-")[0], cats[4].split("-")[0]
    labels = [(l.split()[0], float(l.split()[1]))
              for l in open(Path(repo) / SRC / m / "band_klabels.txt") if not l.startswith("#")]
    where = path_labeler(kd, labels)
    res = {}
    for name, band, frac, sign in (("VB", E[:, nv - 1], F[:, nv - 2:nv].mean(1), 1),
                                   ("CB", E[:, nv], F[:, nv:nv + 2].mean(1), -1)):
        edge = band.max() if sign == 1 else band.min()
        rows, seen = [], set()
        for k in sorted(local_extrema(sign * band, kd), key=lambda k: -sign * band[k]):
            key = round(float(band[k]), 4)
            if key in seen or abs(band[k] - edge) > WINDOW:
                continue
            seen.add(key)
            f = frac[k]
            rows.append(dict(
                k=where(k), E_rel_VBM=round(float(band[k]), 4),
                type=classify(f, cats, A, B),
                comp={c: round(float(x) * 100, 1) for c, x in zip(cats, f)}))
        res[name] = rows
    return res, A, B


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_json")
    ap.add_argument("--repo", default=".")
    ap.add_argument("--slab", default="slab_2NL", help="取哪个 slab 的 IP（2NL 已收敛）")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    wf = json.loads(Path(a.results_json).read_text())
    out_dir = Path(a.out) if a.out else Path(a.results_json).parent
    summary, detail = [], {}
    for m in MATERIALS:
        if m not in wf:
            continue
        r = wf[m]
        basis = "HSE_SOC" if f"{a.slab}|HSE_SOC" in r["IP_EA"] else "PBE_SOC"
        ip_grid = r["IP_EA"][f"{a.slab}|{basis}"]["IP"]
        bs = json.loads((Path(a.repo) / SRC / m / "band_summary.json").read_text())
        delta = None
        if basis == "HSE_SOC":
            delta = bs["vbm"]["E_eV"] - r["bulk"]["HSE_SOC"]["E_VBM"]
            if abs(delta) > 0.05:
                print(f"[{m}] 路径与 SCF 网格 VBM 差 {delta:+.4f} eV 过大，不修正，请检查")
                delta = None
        ip = ip_grid - (delta or 0.0)
        v, A, B = valleys(a.repo, m)
        for name in ("VB", "CB"):
            for row in v[name]:
                row["E_abs_vac"] = round(-ip + row["E_rel_VBM"], 4)
        vb = v["VB"]
        top = lambda t: next((x for x in vb if x["type"] == t), None)
        S, P = top("S"), top("P")
        cb = v["CB"]
        cb2 = next((x for x in cb[1:]), None)
        row = dict(
            material=m, IP_basis=f"{a.slab}+bulk_{basis}", IP_grid=round(ip_grid, 4),
            delta_VBM_path_minus_grid=None if delta is None else round(delta, 4), IP=round(ip, 4),
            P_k=P and P["k"], P_rel=P and P["E_rel_VBM"], P_abs=P and P["E_abs_vac"],
            S_k=S and S["k"], S_rel=S and S["E_rel_VBM"], S_abs=S and S["E_abs_vac"],
            S_As_pct=S and S["comp"][f"{A}-s"],
            dE_SP=(S and P) and round(S["E_rel_VBM"] - P["E_rel_VBM"], 4),
            VBM_type=vb[0]["type"],
            CBM_k=cb[0]["k"], CBM_abs=cb[0]["E_abs_vac"],
            CB2_k=cb2 and cb2["k"], CB2_minus_CBM=cb2 and round(cb2["E_rel_VBM"] - cb[0]["E_rel_VBM"], 4))
        summary.append(row)
        detail[m] = dict(summary=row, valleys=v, A=A, B=B)
    (out_dir / "谷绝对位置.json").write_text(json.dumps(detail, indent=2, ensure_ascii=False) + "\n")
    with open(out_dir / "谷绝对位置.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]))
        w.writeheader(); w.writerows(summary)
    # 替换效应（两材料都有同一 IP 基准时才算）
    by = {r["material"]: r for r in summary}
    pairs = [("Sn→Pb", "Sn2Sb2Te5", "Pb2Sb2Te5"), ("Sn→Pb", "Sn2Bi2Te5", "Pb2Bi2Te5"),
             ("Sb→Bi", "Sn2Sb2Te5", "Sn2Bi2Te5"), ("Sb→Bi", "Pb2Sb2Te5", "Pb2Bi2Te5")]
    shifts = []
    for lab, x, y in pairs:
        if x in by and y in by:
            same = by[x]["IP_basis"].split("bulk_")[1] == by[y]["IP_basis"].split("bulk_")[1]
            b = by[x]["IP_basis"].split("bulk_")[1]
            label = ("HSE_SOC" if b == "HSE_SOC" else "PBE_SOC（临时：IP 为 PBE，谷偏移为 HSE，待 HSE 体相）") if same else "混合，不可比"
            shifts.append(dict(change=lab, from_=x, to=y, basis=label,
                               dP_abs=round(by[y]["P_abs"] - by[x]["P_abs"], 4) if same else None,
                               dS_abs=round(by[y]["S_abs"] - by[x]["S_abs"], 4) if same else None,
                               d_dE_SP=round(by[y]["dE_SP"] - by[x]["dE_SP"], 4)))
    with open(out_dir / "替换引起的谷移动.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(shifts[0]))
        w.writeheader(); w.writerows(shifts)
    for r in summary:
        print(r)
    for s in shifts:
        print(s)


if __name__ == "__main__":
    main()
