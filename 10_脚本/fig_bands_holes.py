#!/usr/bin/env python3
"""
Why holes win (companion to 图_孤对主线 panel f).

  a  PBE+SOC bands of the four compounds near the gap, the bands the transport in b is computed from, with the
     conduction band shifted rigidly to the gap AMSET was given: valence band (holes) orange, conduction band
     (electrons) gray. Zero is the VBM of the whole zone; kT (25.9 meV) from each band edge is shaded. Filled dot:
     band edge; open dot: highest point on the path where the VBM lies off the path (the two Sn compounds).
  b  Seebeck coefficient and mobility of holes and electrons at 10^20 cm^-3, 300 K (AMSET): the two
     factors of the power factor, with the hole/electron ratio of each.

Data, all already in the repository (no DFT is run):
  14_论点证据链与本地补算清单_20261219/结果/17_PBE_SOC路径能带.{csv,json}   PBE+SOC bands on the path, interpolated from
      the 28x28x7 / 28x28x6 mesh by 14_…/脚本/pbe_soc_path_bands.py; the JSON holds the band edges and the scissor.
      Used since 2026-12-27; before that the archived HSE06+SOC path bands of 12_能带绘图_20261021, whose valence
      band is wrong by up to 0.37 eV (ISYM = 0 with a hand-written k-list; 14_…/脚本/check_hse_isym.py).
  13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核/<m>/dense_if1/transport.json   AMSET 0.5.1 on the dense
      PBE+SOC bands (28x28x7 for Sb, 28x28x6 for Bi, interpolation factor 1), gap set to the HSE+SOC value.
      Used since 2026-12-27 (L4-2); before that the 12x12x2 run in 05_SOC_AMSET补算/<m>/04_AMSET输运.
b plots the conductivity-weighted Seebeck S_eff = sqrt(PF / mean_i sigma_ii), PF = mean_i(sigma_ii S_ii^2), and
the mobility averaged over xx, yy, zz, so the two printed ratios give the PF ratio of 图_孤对主线 panel f exactly:
PF_p / PF_n = (S_eff,p / S_eff,n)^2 * (mu_p / mu_n) (equal |doping|). Until 2026-12-27 b used the plain mean of
|S_ii| (S_avg, still in the source data), which does not multiply out because S and sigma are anisotropic.

    python 10_脚本/fig_bands_holes.py .

Writes 02_图表/图_能带与空穴优势.{png,pdf,svg}, one file per panel in 02_图表/图_能带与空穴优势_分图/,
and 02_图表/图_能带与空穴优势_源数据.json.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
OUTDIR = ROOT / "02_图表"
STEM = "图_能带与空穴优势"
PANELDIR = OUTDIR / f"{STEM}_分图"
BANDS = ROOT / "14_论点证据链与本地补算清单_20261219/结果/17_PBE_SOC路径能带"      # .csv, .json
AMSET = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核"
AMSET_RUN = "dense_if1"

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
KT = 0.0259                     # eV at 300 K
EWIN = (-0.5, 0.55)             # energy window of panel a, eV relative to the VBM
ON_PATH = 0.005                 # eV: a path extremum this close to the band edge is drawn as the edge
DOPING, T = 1e20, 300

# holes / electrons as in 图_孤对主线 f (orange darkened to pass 3:1 on white); b: Seebeck vs conductivity
HOLE, ELEC = "#D4761A", "#7A8088"
INK, MUTED, GRID = "#1F2328", "#5F6368", "#E3E6EA"

plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 7, "axes.linewidth": 0.6,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.labelsize": 6.8,
    "svg.fonttype": "none", "pdf.fonttype": 42, "mathtext.default": "regular",
})


def fml(m):
    return "".join(f"$_{c}$" if c.isdigit() else c for c in m)


# =========================================================================== data
def bands(m):
    info = json.loads(BANDS.with_suffix(".json").read_text(encoding="utf-8"))[m]
    with open(BANDS.with_suffix(".csv"), newline="", encoding="utf-8-sig") as f:
        rows = [r for r in csv.DictReader(f) if r["material"] == m]
    vcol = sorted((c for c in rows[0] if c[0] == "v" and c[1:].isdigit()), key=lambda c: -int(c[1:]))
    ccol = sorted((c for c in rows[0] if c[0] == "c" and c[1:].isdigit()), key=lambda c: int(c[1:]))
    k = np.array([float(r["k_path_1_per_A"]) for r in rows])
    frac = np.array([[float(r[c]) for c in ("k1", "k2", "k3")] for r in rows])
    E = np.array([[float(r[c]) for c in vcol + ccol] for r in rows])      # one band of each Kramers pair
    nv = len(vcol)
    E[:, nv:] += info["scissor_eV"]
    gap = info["gap_set_in_AMSET_eV"]
    assert E[:, 0].max() < EWIN[0] and E[:, -1].min() > EWIN[1], f"{m}: bands missing in the window"
    breaks = np.where(np.diff([int(r["segment"]) for r in rows]) != 0)[0] + 1   # path jumps: do not join across
    vb, cb = E[:, nv - 1], E[:, nv]
    assert vb.max() < 1e-3 and cb.min() > gap - 1e-3, m
    return dict(k=k, E=E, nv=nv, breaks=breaks, labels=info["labels"], gap=gap, info=info,
                k_vbm=float(k[np.argmax(vb)]), k_cbm=float(k[np.argmin(cb)]),
                frac_vbm=frac[np.argmax(vb)].tolist(), frac_cbm=frac[np.argmin(cb)].tolist(),
                vb_top=float(vb.max()), cb_bottom=float(cb.min()),
                valleys_vb=valleys(k, vb, breaks, +1, 0.0), valleys_cb=valleys(k, cb, breaks, -1, gap))


def valleys(k, e, breaks, sign, ext):
    """Local maxima (sign=+1, valence band) or minima (sign=-1) of one band along the path within kT of
    the band edge ext. Points repeated at segment joints are merged."""
    seg = np.split(np.arange(len(k)), breaks)
    found = []
    for s in seg:
        x = sign * e[s]
        for j in range(len(s)):
            left = x[j - 1] if j > 0 else -np.inf
            right = x[j + 1] if j < len(s) - 1 else -np.inf
            if x[j] >= left and x[j] >= right and abs(e[s[j]] - ext) <= KT:
                found.append((float(k[s[j]]), float(e[s[j]])))
    out = []
    for kk, ee in sorted(found):
        if not out or abs(kk - out[-1][0]) > 1e-6:
            out.append((kk, ee))
    return out


def pf_split(m):
    t = json.loads((AMSET / m / AMSET_RUN / "transport.json").read_text())
    dop = np.array(t["doping"])
    it = t["temperatures"].index(T)
    res = {}
    for name, target in (("p", DOPING), ("n", -DOPING)):
        i = int(np.argmin(abs(dop - target)))
        assert abs(dop[i] / target - 1) < 1e-6, (m, dop[i])
        S = np.diag(np.array(t["seebeck"])[i, it])            # uV/K
        sg = np.diag(np.array(t["conductivity"])[i, it])      # S/m
        mu = np.diag(np.array(t["mobility"]["overall"])[i, it])
        pf = float(np.mean(sg * (S * 1e-6) ** 2)) * 1e3        # mW m^-1 K^-2
        res[name] = dict(PF=pf, sigma=float(sg.mean()), S_eff=float(np.sqrt(pf * 1e-3 / sg.mean()) * 1e6),
                         S_avg=float(np.mean(np.abs(S))), mu=float(mu.mean()), mu_xx=float(mu[0]),
                         mu_zz=float(mu[2]))
    p, n = res["p"], res["n"]
    res["seebeck_term"] = (p["S_eff"] / n["S_eff"]) ** 2
    res["sigma_term"] = p["sigma"] / n["sigma"]
    res["pf_ratio"] = p["PF"] / n["PF"]
    assert abs(res["seebeck_term"] * res["sigma_term"] / res["pf_ratio"] - 1) < 1e-9
    # the printed ratios (S_eff, mobility) must multiply out to the PF ratio of panel f
    assert abs(res["seebeck_term"] * p["mu"] / n["mu"] / res["pf_ratio"] - 1) < 5e-3, m
    return res


def collect():
    return {m: dict(bands=bands(m), pf=pf_split(m)) for m in MATS}


# =========================================================================== drawing helpers
FIG_W, FIG_H = 7.2, 5.55
BOX = {"a": (0.0, 1.95, 7.2, 3.6), "b": (0.0, 0.0, 7.2, 1.95)}
FRAME = [0.0, 0.0]


def ax_in(fig, x, y, w, h):
    W, H = fig.get_size_inches()
    return fig.add_axes([(x - FRAME[0]) / W, (y - FRAME[1]) / H, w / W, h / H])


def ftext(fig, x, y, s, **kw):
    W, H = fig.get_size_inches()
    fig.text((x - FRAME[0]) / W, (y - FRAME[1]) / H, s, **kw)


def letter(fig, s, x, y):
    ftext(fig, x, y, s, fontsize=11, fontweight="bold", va="top", ha="left")


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# =========================================================================== a  bands
def panel_a(fig, d):
    x0, y0, w, h = BOX["a"]
    letter(fig, "a", x0 + 0.02, y0 + h - 0.02)
    aw, ah = 3.05, 1.32
    pos = [(x0 + 0.55, y0 + 1.95), (x0 + 4.0, y0 + 1.95), (x0 + 0.55, y0 + 0.22), (x0 + 4.0, y0 + 0.22)]
    for (ax_x, ax_y), m in zip(pos, MATS):
        b = d[m]["bands"]
        ax = ax_in(fig, ax_x, ax_y, aw, ah)
        k, E, nv = b["k"], b["E"], b["nv"]
        seg = np.split(np.arange(len(k)), b["breaks"])
        for band in range(E.shape[1]):
            col, lw = (HOLE, 1.0) if band < nv else (ELEC, 1.0)
            for s in seg:
                ax.plot(k[s], E[s, band], color=col, lw=lw, solid_capstyle="round")
        ax.axhspan(-KT, 0, color=HOLE, alpha=0.14, lw=0)
        ax.axhspan(b["gap"], b["gap"] + KT, color=ELEC, alpha=0.18, lw=0)
        vb, cb = E[:, nv - 1], E[:, nv]
        for e, top, edge in ((vb, b["vb_top"], 0.0), (cb, b["cb_bottom"], b["gap"])):
            face = INK if abs(top - edge) <= ON_PATH else "white"
            for xx in k[np.isclose(e, top, atol=1e-6)]:
                ax.plot(xx, top, "o", ms=4.0, mew=0.9, mec=INK, mfc=face, zorder=5)
        for name, xx in b["labels"]:
            ax.axvline(xx, color=GRID, lw=0.6, zorder=0)
        ax.set_xticks([xx for _, xx in b["labels"]])
        ax.set_xticklabels([])
        prev, low = -9, False
        for name, xx in b["labels"]:
            low = (xx - prev < 0.25) and not low
            ax.text(xx, -0.035 if not low else -0.115, name, transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=6)
            prev = xx
        ax.set_xlim(k[0], k[-1])
        ax.set_ylim(*EWIN)
        ax.set_yticks([-0.4, -0.2, 0, 0.2, 0.4])
        ax.axhline(0, color=MUTED, lw=0.5, ls=(0, (3, 2)), zorder=0)
        if ax_x < x0 + 2:
            ax.set_ylabel("E − E$_{VBM}$ (eV)")
        clean(ax)
        ax.set_title(f"{fml(m)}    E$_g$ set to {b['gap']:.3f} eV", fontsize=7, loc="left", pad=3)
        if abs(b["vb_top"]) > ON_PATH:
            kk = ", ".join(f"{x:.2f}".replace("-", "−") if abs(x) > 5e-3 else "0" for x in b["info"]["VBM_k"])
            ax.set_title(f"VBM off path, at ({kk})", fontsize=6.2, loc="right", pad=3, color=MUTED)
    handles = [Line2D([], [], color=HOLE, lw=1.4), Line2D([], [], color=ELEC, lw=1.4),
               Line2D([], [], ls="", marker="o", ms=4.0, mew=0.9, mec=INK, mfc=INK),
               Line2D([], [], ls="", marker="o", ms=4.0, mew=0.9, mec=INK, mfc="white"),
               plt.Rectangle((0, 0), 1, 1, color=HOLE, alpha=0.25, lw=0)]
    fig.legend(handles, ["valence band (holes)", "conduction band (electrons)", "band edge",
                         "highest point on path", "within kT (26 meV) of the edge"],
               ncol=5, frameon=False, fontsize=6.4, loc="upper center",
               bbox_to_anchor=((x0 + 3.95 - FRAME[0]) / fig.get_size_inches()[0],
                               (y0 + h + 0.03 - FRAME[1]) / fig.get_size_inches()[1]),
               handlelength=1.6, columnspacing=1.2, handletextpad=0.4)


# =========================================================================== b  PF split
def panel_b(fig, d):
    x0, y0, w, h = BOX["b"]
    letter(fig, "b", x0 + 0.02, y0 + h - 0.02)
    specs = (("S_eff", "conductivity-weighted Seebeck (μV K$^{-1}$)", (0, 150), [0, 50, 100, 150], 1.05),
             ("mu", "mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", (0, 1400), [0, 400, 800, 1200], 4.05))
    for key, xlabel, xlim, ticks, ax_x in specs:
        ax = ax_in(fig, x0 + ax_x, y0 + 0.40, 2.35, 1.12)
        for i, m in enumerate(MATS):
            p, n = d[m]["pf"]["p"][key], d[m]["pf"]["n"][key]
            ax.plot([n, p], [i, i], color="#C9CDD2", lw=1.6, zorder=1)
            ax.scatter(n, i, s=24, color=ELEC, zorder=3, lw=0)
            ax.scatter(p, i, s=28, color=HOLE, zorder=3, lw=0)
            r = p / n
            ax.text(xlim[1] * 1.0, i, f"×{r:.2f}", va="center", ha="left", fontsize=6.5,
                    fontweight="bold" if r > 1.2 else "normal", color=INK if r > 1.2 else MUTED)
        ax.set_xlim(*xlim)
        ax.set_xticks(ticks)
        ax.set_yticks(range(len(MATS)))
        ax.set_yticklabels([fml(m) for m in MATS] if ax_x < 2 else [])
        ax.set_ylim(len(MATS) - 0.5, -0.6)
        ax.tick_params(axis="y", length=0)
        for xx in ticks:
            ax.axvline(xx, color=GRID, lw=0.6, zorder=0)
        clean(ax)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel(xlabel, labelpad=2)
        ax.text(1.0, 1.0, "p/n", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.3, color=MUTED)
    handles = [Line2D([], [], ls="", marker="o", ms=4.6, color=HOLE),
               Line2D([], [], ls="", marker="o", ms=4.6, color=ELEC)]
    fig.legend(handles, ["holes", "electrons"], ncol=2, frameon=False, fontsize=6.5, loc="upper center",
               bbox_to_anchor=((x0 + 3.85 - FRAME[0]) / fig.get_size_inches()[0],
                               (y0 + h - 0.02 - FRAME[1]) / fig.get_size_inches()[1]),
               handletextpad=0.2, columnspacing=1.2)
    ftext(fig, x0 + 3.85, y0 + h - 0.22, "10$^{20}$ cm$^{-3}$, 300 K, AMSET.   PF ratio = (Seebeck ratio)$^2$ × (mobility ratio)",
          ha="center", va="top", fontsize=6.3, color=MUTED)


# =========================================================================== output
def draw(fig, d, which):
    {"a": panel_a, "b": panel_b}[which](fig, d)


def main():
    d = collect()
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    for p in BOX:
        draw(fig, d, p)
    OUTDIR.mkdir(exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUTDIR / f"{STEM}.{ext}", dpi=300)
    plt.close(fig)

    PANELDIR.mkdir(exist_ok=True)
    for f in PANELDIR.glob("*"):
        f.unlink()
    names = {"a": "a_PBE_SOC能带", "b": "b_Seebeck与迁移率"}
    for p, (x, y, w, h) in BOX.items():
        FRAME[0], FRAME[1] = x, y
        fig = plt.figure(figsize=(w, h))
        draw(fig, d, p)
        for ext in ("png", "pdf", "svg"):
            fig.savefig(PANELDIR / f"{names[p]}.{ext}", dpi=300)
        plt.close(fig)
    FRAME[0] = FRAME[1] = 0.0

    src = {}
    for m in MATS:
        b, p = d[m]["bands"], d[m]["pf"]
        src[m] = {
            "gap_set_eV": b["gap"], "gap_PBE_SOC_eV": b["info"]["gap_PBE_SOC_eV"], "scissor_eV": b["info"]["scissor_eV"],
            "VBM_k": b["info"]["VBM_k"], "CBM_k": b["info"]["CBM_k"],
            "path_VB_max": {"k_path_1_per_A": round(b["k_vbm"], 4), "k_frac": b["frac_vbm"], "E_eV": round(b["vb_top"], 4)},
            "path_CB_min": {"k_path_1_per_A": round(b["k_cbm"], 4), "k_frac": b["frac_cbm"], "E_eV": round(b["cb_bottom"], 4)},
            "VB_path_local_maxima_within_kT": [{"k_path_1_per_A": round(kk, 4), "E_eV": round(ee, 4)} for kk, ee in b["valleys_vb"]],
            "CB_path_local_minima_within_kT": [{"k_path_1_per_A": round(kk, 4), "E_eV": round(ee, 4)} for kk, ee in b["valleys_cb"]],
            "transport_1e20_300K": {
                c: {kk: round(v, 4) for kk, v in p[c].items()} for c in ("p", "n")},
            "seebeck_term": round(p["seebeck_term"], 4), "sigma_term": round(p["sigma_term"], 4),
            "pf_ratio": round(p["pf_ratio"], 4)}
    (OUTDIR / f"{STEM}_源数据.json").write_text(json.dumps(
        {"kT_eV": KT, "energy_window_eV": EWIN,
         "bands_source": str(BANDS.with_suffix(".csv").relative_to(ROOT)),
         "transport_source": f"{AMSET.relative_to(ROOT)}/<m>/{AMSET_RUN}/transport.json", "materials": src}, ensure_ascii=False, indent=1), encoding="utf-8")
    print("wrote", OUTDIR / f"{STEM}.png")
    for m in MATS:
        p = d[m]["pf"]
        print(f"{m}: S-term {p['seebeck_term']:.2f}  sigma-term {p['sigma_term']:.2f}  PF {p['pf_ratio']:.2f}  "
              f"path VB max {1e3 * d[m]['bands']['vb_top']:+.1f} meV, "
              f"path CB min {1e3 * (d[m]['bands']['cb_bottom'] - d[m]['bands']['gap']):+.1f} meV from the band edge")


if __name__ == "__main__":
    main()
