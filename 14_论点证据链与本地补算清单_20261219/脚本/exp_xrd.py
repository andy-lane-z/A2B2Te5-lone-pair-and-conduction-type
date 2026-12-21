#!/usr/bin/env python3
"""Phase check of the four experimental samples: XRD vs simulated patterns (2026-12-21).

Simulates Cu Ka powder patterns (pymatgen) for
  - our relaxed nonuple A2B2Te5 (A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step3_uniform/POSCAR, PBE-D3),
  - rock-salt PbTe / SnTe / (Pb,Sb)Te with a = 6.42 A,
  - Sb2Te3, Bi2Te3 (R-3m, literature cells),
  - septuple SnSb2Te4 (R-3m, GeSb2Te4-type positions, a = 4.294, c = 41.71 A),
and draws them as sticks under the measured traces cropped from 实验对照_20261221/原始/XRD.png.

Writes 实验对照_20261221/XRD_模拟衍射线.csv and XRD_物相对照.png.
Usage:  python 14_论点证据链与本地补算清单_20261219/脚本/exp_xrd.py [repo_root]
Needs:  pymatgen, matplotlib, pillow, numpy (a CJK font such as WenQuanYi Zen Hei for the labels)
"""
import csv, logging, sys, warnings
from pathlib import Path

import numpy as np
from PIL import Image

warnings.filterwarnings("ignore")
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
EXP = ROOT / "14_论点证据链与本地补算清单_20261219" / "实验对照_20261221"
POSCAR = "A2B2Te5_SOC_dense/materials/{}/ke-dft-cpu/result/step3_uniform/POSCAR"


def simulate():
    from pymatgen.core import Lattice, Structure
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    calc = XRDCalculator("CuKa")

    def peaks(s, n=14):
        p = calc.get_pattern(s, two_theta_range=(10, 60))
        top = sorted(zip(p.x, p.y, [h[0]["hkl"] for h in p.hkls]), key=lambda t: -t[1])[:n]
        return sorted((round(float(x), 2), round(float(y), 1), " ".join(map(str, hkl))) for x, y, hkl in top)

    rs = lambda el, a: Structure.from_spacegroup("Fm-3m", Lattice.cubic(a), [el, "Te"], [[0, 0, 0], [.5, .5, .5]])
    tet = lambda B, a, c, zB, zT: Structure.from_spacegroup("R-3m", Lattice.hexagonal(a, c), [B, "Te", "Te"],
                                                            [[0, 0, zB], [0, 0, 0], [0, 0, zT]])
    sept = lambda A, B, a, c: Structure.from_spacegroup("R-3m", Lattice.hexagonal(a, c), [A, B, "Te", "Te"],
                                                        [[0, 0, 0], [0, 0, .4262], [0, 0, .1345], [0, 0, .2878]])
    sim = {}
    for m in ["Pb2Bi2Te5", "Pb2Sb2Te5", "Sn2Bi2Te5", "Sn2Sb2Te5"]:
        sim[m + " nonuple (this work)"] = peaks(Structure.from_file(ROOT / POSCAR.format(m)))
    sim["PbTe a=6.46"] = peaks(rs("Pb", 6.46))
    sim["SnTe a=6.32"] = peaks(rs("Sn", 6.32))
    sim["rock-salt a=6.42"] = peaks(rs("Pb", 6.42))
    sim["Sb2Te3"] = peaks(tet("Sb", 4.264, 30.458, .3988, .7872))
    sim["Bi2Te3"] = peaks(tet("Bi", 4.386, 30.497, .4001, .7907))
    sim["SnSb2Te4 septuple"] = peaks(sept("Sn", "Sb", 4.294, 41.71))
    return sim


def figure(sim):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    for f in ["/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc"]:
        if Path(f).exists():
            fm.fontManager.addfont(f); plt.rcParams["font.family"] = ["WenQuanYi Zen Hei"]
    plt.rcParams["axes.unicode_minus"] = False
    SUB = str.maketrans({"₂": "$_2$", "₃": "$_3$", "₄": "$_4$", "₅": "$_5$"})
    T = lambda t: t.translate(SUB)

    src = Image.open(EXP / "原始" / "XRD.png").convert("RGBA")
    bg = Image.new("RGBA", src.size, (255, 255, 255, 255)); bg.alpha_composite(src)
    im = np.array(bg.convert("RGB"))
    # plot frames (x0, x1, y0, y1) of the four single-sample panels, all spanning 10-60 deg;
    # the last number is the fraction of the frame height that holds the sample trace (above the reference cards)
    frames = {"Pb₂Bi₂Te₅": (432, 677, 11, 191, .50), "Sn₂Bi₂Te₅": (432, 677, 274, 454, .49),
              "Pb₂Sb₂Te₅": (741, 986, 11, 191, .66), "Sn₂Sb₂Te₅": (753, 998, 274, 454, .66)}
    for (x0, x1, y0, y1, _) in frames.values():           # the frame lines must be where we expect them
        assert (im[y0, x0 + 5:x1 - 5].sum(1) < 200).mean() > 0.9 and (im[y1, x0 + 5:x1 - 5].sum(1) < 200).mean() > 0.9
    C = {"calc": "#C0392B", "rs": "#2E6FD8", "tet": "#E08A1E", "sept": "#2E9E5B"}
    rows = {"Pb₂Bi₂Te₅": [("本文计算 九层 Pb₂Bi₂Te₅", "Pb2Bi2Te5 nonuple (this work)", "calc"), ("Bi₂Te₃", "Bi2Te3", "tet"), ("PbTe 岩盐", "PbTe a=6.46", "rs")],
            "Sn₂Bi₂Te₅": [("本文计算 九层 Sn₂Bi₂Te₅", "Sn2Bi2Te5 nonuple (this work)", "calc"), ("Bi₂Te₃", "Bi2Te3", "tet"), ("SnTe 岩盐", "SnTe a=6.32", "rs")],
            "Pb₂Sb₂Te₅": [("本文计算 九层 Pb₂Sb₂Te₅", "Pb2Sb2Te5 nonuple (this work)", "calc"), ("Sb₂Te₃", "Sb2Te3", "tet"), ("岩盐 a≈6.42 Å", "rock-salt a=6.42", "rs")],
            "Sn₂Sb₂Te₅": [("本文计算 九层 Sn₂Sb₂Te₅", "Sn2Sb2Te5 nonuple (this work)", "calc"), ("SnSb₂Te₄ 七层", "SnSb2Te4 septuple", "sept"), ("SnTe 岩盐", "SnTe a=6.32", "rs")]}
    verdict = {"Pb₂Bi₂Te₅": "与九层结构一致", "Sn₂Bi₂Te₅": "与九层结构一致",
               "Pb₂Sb₂Te₅": "岩盐 + Sb₂Te₃ 两相", "Sn₂Sb₂Te₅": "更像七层 SnSb₂Te₄"}
    fig = plt.figure(figsize=(7.2, 9.6))
    gs = fig.add_gridspec(8, 1, height_ratios=[2.2, 1.1] * 4, hspace=0.08)
    for k, (m, (x0, x1, y0, y1, f)) in enumerate(frames.items()):
        a = fig.add_subplot(gs[2 * k]); b = fig.add_subplot(gs[2 * k + 1], sharex=a)
        a.imshow(im[y0 + 1:int(y0 + f * (y1 - y0)), x0 + 1:x1], extent=[10, 60, 0, 1], aspect="auto", interpolation="lanczos")
        a.set_yticks([]); a.tick_params(labelbottom=False, length=0)
        for sp in a.spines.values(): sp.set_visible(False)
        a.text(10.6, .86, T(m + " 实验"), fontsize=10, va="top")
        a.text(10.6, .66, T(verdict[m]), fontsize=9, va="top", color="#333")
        for j, (lab, key, c) in enumerate(rows[m]):
            yb = 2 - j
            for x, y, _ in sim[key]:
                if y >= 3: b.plot([x, x], [yb, yb + .05 + .8 * y / 100], color=C[c], lw=2.0, solid_capstyle="butt")
            b.text(60.3, yb + .15, T(lab), fontsize=8, color="#333", va="bottom")
        b.set_ylim(-.1, 3); b.set_yticks([]); b.set_xlim(10, 60)
        for sp in ["left", "right", "top"]: b.spines[sp].set_visible(False)
        if k < 3: b.tick_params(labelbottom=False)
    b.set_xlabel("2θ (°)，Cu Kα")
    fig.text(.01, .005, "上：实验图截取（坐标按 10–60° 对齐）。下：模拟衍射线，线高为相对强度。"
             "本文计算结构为 PBE-D3 弛豫晶格，比实验偏大约 1%，峰位偏低约 0.2–0.3°。", fontsize=7, color="#555")
    plt.subplots_adjust(left=.03, right=.74, top=.99, bottom=.06)
    plt.savefig(EXP / "XRD_物相对照.png", dpi=200)


def main():
    sim = simulate()
    with open(EXP / "XRD_模拟衍射线.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f); w.writerow(["phase", "two_theta_deg", "rel_intensity", "hkl"])
        for k, v in sim.items():
            for x, y, h in v: w.writerow([k, x, y, h])
    figure(sim)
    for k, v in sim.items():
        print(f"{k:32s}", " ".join(f"{x:.2f}({y:.0f})" for x, y, _ in v if y >= 5))


if __name__ == "__main__":
    main()
