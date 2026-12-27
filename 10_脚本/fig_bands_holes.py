#!/usr/bin/env python3
"""
Why holes win (companion to 图_孤对主线 panel f).

  a  HSE06+SOC bands of the four compounds near the gap: valence band (holes) orange, conduction band
     (electrons) gray, band edges marked, kT (25.9 meV) below the VBM / above the CBM shaded.
  b  Seebeck coefficient and mobility of holes and electrons at 10^20 cm^-3, 300 K (AMSET): the two
     factors of the power factor, with the hole/electron ratio of each.

Data, all already in the repository (no DFT is run):
  12_能带绘图_20261021/源数据/<m>/{投影_解析.npz, band_klabels.txt, band_summary.json}   HSE06+SOC path bands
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
BANDS = ROOT / "12_能带绘图_20261021/源数据"
AMSET = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/16_AMSET致密网格复核"
AMSET_RUN = "dense_if1"

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
KT = 0.0259                     # eV at 300 K
EWIN = (-0.5, 0.55)             # energy window of panel a, eV relative to the VBM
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
    z = np.load(BANDS / m / "投影_解析.npz")
    k, E, nv = z["kdist"], z["E"], int(z["nv"][0])
    labels = []
    for line in (BANDS / m / "band_klabels.txt").read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            name, pos = line.split()
            labels.append((name, float(pos)))
    summ = json.loads((BANDS / m / "band_summary.json").read_text(encoding="utf-8"))
    dropped = []
    segid = np.concatenate([[0], np.cumsum(np.diff(k) == 0)])   # path segment of every point
    if "zero-weight" in summ["band_source"]:
        k, E, dropped, keep = drop_grid_points(m, k, E)
        segid = segid[keep]
    shift = E[:, nv - 1].max()             # re-reference to the VBM of the points kept
    E = E - shift
    # Kramers pairs (SOC + inversion): keep one band of each pair; checked degenerate within 1 meV here
    keep = [b for b in range(0, E.shape[1], 2)]
    win = [b for b in keep if E[:, b].max() > EWIN[0] - 0.2 and E[:, b].min() < EWIN[1] + 0.2]
    pair_err = max(float(np.abs(E[:, b] - E[:, b + 1]).max()) for b in win)
    assert pair_err < 2e-3, f"{m}: Kramers pairs differ by {pair_err} eV"
    breaks = np.where(np.diff(segid) != 0)[0] + 1      # path jumps (A|L, M|H ...): do not join across
    vb, cb = E[:, nv - 1], E[:, nv]
    vv, vc = valleys(k, vb, breaks, +1), valleys(k, cb, breaks, -1)
    gap = float(cb.min() - vb.max())
    kv, kc = float(k[np.argmax(vb)]), float(k[np.argmin(cb)])
    return dict(k=k, E=E, nv=nv, win=win, breaks=breaks, labels=labels, gap=gap,
                gap_stored=summ["gap_eV"], gap_type_stored=summ["gap_type"], k_vbm=kv, k_cbm=kc,
                dropped=dropped, shift=float(shift), valleys_vb=vv, valleys_cb=vc,
                n_vb=distinct(vv, labels), n_cb=distinct(vc, labels))


def drop_grid_points(m, k, E):
    """The Bi compounds' HSE path was run with zero-weight k-points after the 38 weighted SCF points
    (KPOINTS). Where a path point coincides with an SCF point the occupied bands jump up against both
    neighbours while the conduction band stays smooth: not at Γ and A (weight 1), 0.02-0.07 eV at K and H
    (weight 2), 0.1-0.5 eV at points of weight 3 and 6. PBE on the same grid shows no such jumps. A likely
    cause is ISYM = 0 with an irreducible k-point list (see the caption and task L4-0). Those points are
    dropped; Γ and A are kept. The Sb compounds were run with KPOINTS_OPT and meet the grid only at Γ."""
    pts = []
    for line in (BANDS / m / "KPOINTS").read_text().splitlines()[3:]:
        q = line.split()
        if len(q) >= 4:
            pts.append([float(x) for x in q[:4]])
    pts = np.array(pts)
    grid, path = pts[pts[:, 3] > 0, :3], pts[pts[:, 3] == 0, :3]
    assert len(path) == len(k), (m, len(path), len(k))
    keep_always = (np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 0.5]))
    drop = [i for i, q in enumerate(path)
            if np.any(np.all(np.isclose(grid, q, atol=1e-5), axis=1))
            and not any(np.allclose(q, g, atol=1e-5) for g in keep_always)]
    keep = np.setdiff1d(np.arange(len(k)), drop)
    return k[keep], E[keep], [{"index": int(i), "k_frac": [round(float(x), 4) for x in path[i]],
                               "k_path_1_per_A": round(float(k[i]), 4)} for i in drop], keep


def distinct(found, labels):
    """Number of distinct k-points among path valleys: Γ is visited twice on this path, so a valley that
    sits on a labelled point counts once per label name."""
    keys = set()
    for kk, ee in found:
        name = next((n for n, x in labels if abs(x - kk) < 1e-3), None)
        keys.add(name if name is not None else round(kk, 4))
    return len(keys)


def valleys(k, e, breaks, sign):
    """Local maxima (sign=+1, valence band) or minima (sign=-1) of one band along the path within kT of
    its extremum. Points repeated at segment joints are merged."""
    seg = np.split(np.arange(len(k)), breaks)
    ext = (e.max() if sign > 0 else e.min())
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
        for band in b["win"]:
            col, lw = (HOLE, 1.0) if band < nv else (ELEC, 1.0)
            for s in seg:
                ax.plot(k[s], E[s, band], color=col, lw=lw, solid_capstyle="round")
        ax.axhspan(-KT, 0, color=HOLE, alpha=0.14, lw=0)
        ax.axhspan(b["gap"], b["gap"] + KT, color=ELEC, alpha=0.18, lw=0)
        vb, cb = E[:, nv - 1], E[:, nv]
        for xx in k[np.isclose(vb, 0.0, atol=1e-6)]:
            ax.plot(xx, 0.0, "o", ms=4.0, mew=0, mfc=INK, zorder=5)
        for xx in k[np.isclose(cb, b["gap"], atol=1e-6)]:
            ax.plot(xx, b["gap"], "o", ms=4.0, mew=0, mfc=INK, zorder=5)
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
        ax.set_ylabel("E − E$_{VBM}$ (eV)")
        clean(ax)
        star = "*" if b["dropped"] and abs(b["gap"] - b["gap_stored"]) > 1e-3 else ""
        ax.set_title(f"{fml(m)}    E$_g$ = {b['gap']:.3f} eV{star}", fontsize=7, loc="left", pad=3)
    handles = [Line2D([], [], color=HOLE, lw=1.4), Line2D([], [], color=ELEC, lw=1.4),
               Line2D([], [], ls="", marker="o", ms=4.0, mew=0, mfc=INK),
               plt.Rectangle((0, 0), 1, 1, color=HOLE, alpha=0.25, lw=0)]
    fig.legend(handles, ["valence band (holes)", "conduction band (electrons)", "band edge",
                         "within kT (26 meV) of the edge"],
               ncol=4, frameon=False, fontsize=6.4, loc="upper center",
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
    names = {"a": "a_HSE能带", "b": "b_Seebeck与迁移率"}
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
            "HSE_SOC_gap_on_path_eV": round(b["gap"], 4), "gap_stored_in_band_summary_eV": b["gap_stored"],
            "gap_type_stored": b["gap_type_stored"], "k_VBM_path": round(b["k_vbm"], 4), "k_CBM_path": round(b["k_cbm"], 4),
            "energy_rereferenced_by_eV": round(b["shift"], 4), "dropped_grid_coincident_points": b["dropped"],
            "VB_path_local_maxima_within_kT": [{"k_path_1_per_A": round(kk, 4), "E_eV": round(ee, 4)} for kk, ee in b["valleys_vb"]],
            "CB_path_local_minima_within_kT": [{"k_path_1_per_A": round(kk, 4), "E_eV": round(ee, 4)} for kk, ee in b["valleys_cb"]],
            "transport_1e20_300K": {
                c: {kk: round(v, 4) for kk, v in p[c].items()} for c in ("p", "n")},
            "seebeck_term": round(p["seebeck_term"], 4), "sigma_term": round(p["sigma_term"], 4),
            "pf_ratio": round(p["pf_ratio"], 4)}
    (OUTDIR / f"{STEM}_源数据.json").write_text(json.dumps(
        {"kT_eV": KT, "energy_window_eV": EWIN,
         "transport_source": f"{AMSET.relative_to(ROOT)}/<m>/{AMSET_RUN}/transport.json", "materials": src}, ensure_ascii=False, indent=1), encoding="utf-8")
    print("wrote", OUTDIR / f"{STEM}.png")
    for m in MATS:
        p = d[m]["pf"]
        print(f"{m}: S-term {p['seebeck_term']:.2f}  sigma-term {p['sigma_term']:.2f}  PF {p['pf_ratio']:.2f}  "
              f"gap {d[m]['bands']['gap']:.4f} "
              f"(stored {d[m]['bands']['gap_stored']})  kVBM {d[m]['bands']['k_vbm']:.3f} kCBM {d[m]['bands']['k_cbm']:.3f} "
              f"dropped {len(d[m]['bands']['dropped'])}")


if __name__ == "__main__":
    main()
