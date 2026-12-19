"""Redraw of Fig. 2: site-selective lone-pair expression in A2B2Te5.

Every number in the figure is read from files already in this repository; no new
DFT is run. Usage (from the repository root):

    python 10_脚本/redraw_fig2_site_selective.py .

Inputs
  structure   06_COGITO成键分析与COHP/源数据/Bader_TET_ES原始密度/<m>/POSCAR
              (same geometry as the COGITO, ELF and AMSET/DFPT inputs)
  ELF         .../Bader_TET_ES原始密度/<m>/ELFCAR.gz  (PBE-D3, 28x28x108/112 grid)
  ICOHP       06_COGITO成键分析与COHP/结果/<m>/icohp_short_long.json
  defects     03_缺陷形成能与PN型数据/<m>.zip -> 计算结果/全部顶点计算结果.json
  transport   05_SOC_AMSET补算/<m>/04_AMSET输运/transport.json (SOC, 300 K)

Outputs
  02_图表/图2重绘_位点选择性孤对.{png,pdf,svg}
  02_图表/图2重绘_源数据.json   (every plotted value)
"""
import gzip
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle
from scipy.ndimage import map_coordinates

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
MATS = ["Pb2Sb2Te5", "Pb2Bi2Te5", "Sn2Sb2Te5", "Sn2Bi2Te5"]
B_EL, A_EL = ("Sb", "Bi"), ("Pb", "Sn")
STRUCT = ROOT / "06_COGITO成键分析与COHP/源数据/Bader_TET_ES原始密度"

# ---- palette (validated with the dataviz validator: CVD / normal-vision / contrast)
C_B = "#D9651A"      # B site: lone pair expressed (the highlight)
C_B_LIGHT = "#F6D2B8"
C_A = "#7A8591"      # A site: lone pair silent (context gray)
C_TE = "#D9DDE2"
C_TE_EDGE = "#8E969F"
C_BTE = "#8C4A12"    # B_Te antisite (second acceptor class)
C_PB = "#2a6fc9"     # Pb compounds (panel e)
C_SN = "#0f9d7a"     # Sn compounds (panel e)
INK, INK2, GRID = "#1a1a1a", "#5f6670", "#e6e8eb"


def fml(m):
    """Pb2Sb2Te5 -> mathtext with subscripts."""
    out = ""
    for ch in m:
        out += f"$_{ch}$" if ch.isdigit() else ch
    return out


def site_sub(a, b):
    return f"{a}$_\\mathrm{{{b}}}$"


# ---------------------------------------------------------------- data loading
def read_poscar(lines):
    s = float(lines[1])
    lat = np.array([[float(x) for x in l.split()[:3]] for l in lines[2:5]]) * s
    el = lines[5].split()
    cnt = [int(x) for x in lines[6].split()]
    n = sum(cnt)
    fr = np.array([[float(x) for x in l.split()[:3]] for l in lines[8:8 + n]])
    sp = sum(([e] * c for e, c in zip(el, cnt)), [])
    return lat, sp, fr % 1.0


def te_shell(lat, sp, fr, k, cut=3.6):
    """Te neighbours of atom k: list of (distance, cartesian vector)."""
    out = []
    shifts = np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3)
    for j, e in enumerate(sp):
        if e != "Te":
            continue
        for t in shifts:
            v = (fr[j] + t - fr[k]) @ lat
            d = np.linalg.norm(v)
            if d < cut:
                out.append((d, v))
    out.sort(key=lambda x: x[0])
    return out


def read_elfcar(path):
    lines = gzip.open(path, "rt").read().split("\n")
    lat, sp, fr = read_poscar(lines)
    i = 8 + len(sp)
    while not lines[i].strip():
        i += 1
    ng = [int(x) for x in lines[i].split()]
    i += 1
    tot = int(np.prod(ng))
    vals = []
    while len(vals) < tot:
        vals += [float(x) for x in lines[i].split()]
        i += 1
    grid = np.array(vals[:tot]).reshape(ng[::-1]).transpose(2, 1, 0)
    return lat, sp, fr, grid


def geometry(m):
    lat, sp, fr = read_poscar((STRUCT / m / "POSCAR").read_text().split("\n"))
    res = {}
    for site, els in (("B", B_EL), ("A", A_EL)):
        k = next(i for i, e in enumerate(sp) if e in els)
        sh = te_shell(lat, sp, fr, k)
        d = [x[0] for x in sh]
        # off-centring = |cation - centroid of its Te6 octahedron|
        delta = float(np.linalg.norm(np.mean([x[1] for x in sh], axis=0)))
        res[site] = {"element": sp[k], "d_short": round(min(d), 4),
                     "d_long": round(max(d), 4), "delta_A": round(delta, 4)}
    return res


def elf_asymmetry(m, r=np.linspace(0.0, 2.0, 81)):
    """dELF(r) = ELF(r on the long-bond side) - ELF(r on the short-bond side),
    sampled on the cation's threefold (c) axis, periodic cubic interpolation."""
    lat, sp, fr, g = read_elfcar(STRUCT / m / "ELFCAR.gz")
    ng = np.array(g.shape)
    c = lat[2, 2]
    out = {"r_A": r.round(4).tolist(), "grid": ng.tolist()}
    for site, els in (("B", B_EL), ("A", A_EL)):
        k = next(i for i, e in enumerate(sp) if e in els)
        sh = te_shell(lat, sp, fr, k)
        long_sign = np.sign(sh[-1][1][2])

        def prof(sign):
            pts = np.array([fr[k] + [0, 0, sign * x / c] for x in r])
            return map_coordinates(g, (pts * ng).T, order=3, mode="grid-wrap")

        out[site] = (prof(long_sign) - prof(-long_sign)).round(5).tolist()
    return out


def icohp(m):
    data = json.loads((ROOT / f"06_COGITO成键分析与COHP/结果/{m}/icohp_short_long.json").read_text())
    res = {}
    for e in data:
        a, b = e["pair"].split("-")
        cation = b if a == "Te" else a
        if "Te" not in (a, b) or cation == "Te":
            continue
        site = "B" if cation in B_EL else "A" if cation in A_EL else None
        if site is None:
            continue
        s, l = e["short"], e["long"]
        merged = l["dist_ang"] > 4.0      # Sn2Sb2Te5 Sn-Te: one 12-fold shell
        res[site] = {
            "short_d": s["dist_ang"], "short_icohp": s["icohp_ev_per_bond"],
            "long_d": s["dist_ang"] if merged else l["dist_ang"],
            "long_icohp": s["icohp_ev_per_bond"] if merged else l["icohp_ev_per_bond"],
            "merged_shell": merged,
        }
        res[site]["ratio"] = round(res[site]["short_icohp"] / res[site]["long_icohp"], 3)
    return res


def defects(m):
    z = zipfile.ZipFile(ROOT / f"03_缺陷形成能与PN型数据/{m}.zip")
    rows = []
    for v in json.loads(z.read("计算结果/全部顶点计算结果.json")):
        md = v["minimum_defect"]
        host, site = md["name"].split("_")
        cls = ("A_B" if host in A_EL and site in B_EL else
               "B_Te" if host in B_EL and site == "Te" else
               "B_A" if host in B_EL and site in A_EL else md["name"])
        sec = v["second_lowest"]
        rows.append({
            "vertex": v["vertex"], "lowest": md["name"], "q": md["q_min"],
            "Ef_eV": md["formation_energy_eV"], "class": cls,
            "second": sec["name"], "gap_to_second_meV": round(1000 * v["gap_to_second_eV"], 3),
            "p_cm3": v["p_cm3"], "n_cm3": v["n_cm3"],
            "log10_p_over_n": round(float(np.log10(v["p_over_n"])), 3),
            "type": v["carrier_type_model"],
        })
    return rows


def transport(m, T=300):
    d = json.loads((ROOT / f"05_SOC_AMSET补算/{m}/04_AMSET输运/transport.json").read_text())
    it = list(d["temperatures"]).index(T)
    dop = np.array(d["doping"])
    s = np.array(d["seebeck"])[:, it] * 1e-6
    sig = np.array(d["conductivity"])[:, it]
    # direction average of sigma_ii * S_ii^2 (report convention), mW m^-1 K^-2
    pf = np.array([np.mean([sig[i, k, k] * s[i, k, k] ** 2 for k in range(3)]) for i in range(len(dop))]) * 1e3
    o = np.argsort(dop)
    return {"doping_cm3": dop[o].tolist(), "PF_mW_mK2": pf[o].round(4).tolist()}


def s_occupation(m):
    """COGITO on-site s occupation of each cation (shows ns2 is kept on both sites)."""
    atoms = json.loads((ROOT / f"06_COGITO成键分析与COHP/结果/{m}/all_atoms.json").read_text())
    res = {}
    for v in atoms.values():
        site = "B" if v["elem"] in B_EL else "A" if v["elem"] in A_EL else None
        if site:
            res[site] = round(v["onsite_occup"]["s"][0], 4)
    return res


def collect():
    data = {"materials": MATS, "geometry": {}, "elf": {}, "icohp": {}, "defects": {}, "transport": {},
            "onsite_s": {}}
    for m in MATS:
        data["onsite_s"][m] = s_occupation(m)
        data["geometry"][m] = geometry(m)
        data["elf"][m] = elf_asymmetry(m)
        data["icohp"][m] = icohp(m)
        data["defects"][m] = defects(m)
        data["transport"][m] = transport(m)
    return data


# ---------------------------------------------------------------- drawing
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 7.5, "mathtext.fontset": "custom",
    "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold",
    "axes.linewidth": 0.7, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})


def tag(fig, x_in, y_in, letter, title, note=None, note_right=None):
    W, H = fig.get_size_inches()
    fig.text(x_in / W, y_in / H, letter, fontsize=11, fontweight="bold", va="baseline", ha="right")
    fig.text((x_in + 0.06) / W, y_in / H, title, fontsize=8.2, va="baseline", ha="left")
    if note:
        fig.text(note_right / W, y_in / H, note, fontsize=6.5, color=INK2, va="baseline", ha="right")


def panel_layer(ax, data):
    """(a) side view of the nonuple layer, real Sn2Bi2Te5 coordinates, viewed along a."""
    m = "Sn2Bi2Te5"
    lat, sp, fr = read_poscar((STRUCT / m / "POSCAR").read_text().split("\n"))
    c = lat[2, 2]
    per = lat[1, 1]                                      # projected in-plane period
    zc = lambda f: ((f + 0.5) % 1.0 - 0.5) * c           # layer centre (Te3) at z = 0
    ylo, yhi = -0.05, 2 * per + 0.05
    atoms = []
    for k, e in enumerate(sp):
        cart = fr[k] @ lat
        for t in range(-1, 4):
            y = cart[1] % per + t * per
            if ylo <= y <= yhi:
                atoms.append((e, y, zc(fr[k][2]), k))
    inside = lambda y, z: any(abs(y - a[1]) < 0.05 and abs(z - a[2]) < 0.05 for a in atoms)

    for e, y, z, k in atoms:                              # projected bonds
        if e == "Te":
            continue
        sh = te_shell(lat, sp, fr, k)
        dmin, dmax = sh[0][0], sh[-1][0]
        for d, v in sh:
            y2, z2 = y + v[1], z + v[2]
            if not inside(y2, z2):
                continue
            if e in B_EL and d > 0.5 * (dmin + dmax):
                ax.plot([y, y2], [z, z2], color=C_B, lw=1.2, ls=(0, (2.2, 1.5)), zorder=1)
            elif e in B_EL:
                ax.plot([y, y2], [z, z2], color="#3b3f45", lw=1.6, zorder=1, solid_capstyle="round")
            else:
                ax.plot([y, y2], [z, z2], color="#a3aab2", lw=1.4, zorder=1)

    for e, y, z, k in atoms:                              # lone-pair lobes on B
        if e in B_EL:
            s = -np.sign(z)                               # toward the long bonds (interior)
            ax.add_patch(Ellipse((y, z + s * 0.95), 1.0, 1.5, color=C_B, alpha=0.30, lw=0, zorder=2))
    for e, y, z, k in atoms:
        fc, ec, r = ((C_TE, C_TE_EDGE, 0.50) if e == "Te" else
                     (C_B, "#7a3509", 0.46) if e in B_EL else (C_A, "#3f4650", 0.46))
        ax.add_patch(plt.Circle((y, z), r, fc=fc, ec=ec, lw=0.6, zorder=4))

    te1 = max(abs(zc(f[2])) for f, e in zip(fr, sp) if e == "Te")
    gap = 0.5 * (te1 + (c - te1))
    for zz in (gap, -gap):
        ax.plot([ylo, yhi], [zz, zz], color=INK2, lw=0.7, ls=(0, (3, 2)))
    ax.text(0.5 * (ylo + yhi), gap + 0.2, "vdW gap", color=INK2, fontsize=6.4, va="bottom", ha="center")
    ax.text(0.5 * (ylo + yhi), -gap - 0.2, "vdW gap", color=INK2, fontsize=6.4, va="top", ha="center")

    # one B atom: delta arrow (displacement toward the vdW side) and LP tag
    zB = max(zc(f[2]) for f, e in zip(fr, sp) if e in B_EL)
    zA = max(zc(f[2]) for f, e in zip(fr, sp) if e in A_EL)
    yb = min(y for e, y, z, k in atoms if e in B_EL and z > 0)
    ax.add_patch(FancyArrowPatch((yb - 0.85, zB - 0.55), (yb - 0.85, zB + 0.75), arrowstyle="-|>",
                                 mutation_scale=6, color=INK, lw=0.9, zorder=6))
    ax.text(yb - 1.2, zB + 0.1, "δ", fontsize=8, style="italic", va="center", ha="right", zorder=6)
    ax.text(yb - 0.70, zB - 1.25, "LP", fontsize=6.4, color="#7a3509", ha="right", va="center",
            fontweight="bold", zorder=6)

    # plane labels (upper half; the lower half is its mirror image)
    te_z = sorted({round(zc(f[2]), 3) for f, e in zip(fr, sp) if e == "Te" and zc(f[2]) >= -1e-6})
    xb = yhi + 0.95
    xn, xt = xb + 0.55, xb + 2.75
    rows = [(te_z[2], "Te1", "bonded to 3 B (gap side)"),
            (zB, "B", "3 short + 3 long bonds"),
            (te_z[1], "Te2", "bonded to 3 B + 3 A"),
            (zA, "A", "6 ≈ equal bonds"),
            (te_z[0], "Te3", "bonded to 6 A")]
    for z, name, note in rows:
        site = name in ("A", "B")
        ax.text(xn, z, name, fontsize=7.4, fontweight="bold" if site else "normal", va="center",
                color=INK if site else INK2)
        ax.text(xt, z, note, fontsize=6.6, va="center", color=INK if site else INK2)
    ax.plot([xb, xb], [te_z[2], te_z[1] + 0.12], color=C_B, lw=2.0, solid_capstyle="butt")
    ax.plot([xb, xb], [te_z[1] - 0.12, te_z[0]], color=C_A, lw=2.0, solid_capstyle="butt")
    ax.text(xb - 0.05, -1.0, "B: Te1 3-bonded, Te2 6-bonded\n      → pushed off-centre\n"
            "A: 6-bonded Te on both sides\n      → stays centred", fontsize=6.3, color=INK2,
            va="top", ha="left", linespacing=1.3)

    ax.set_xlim(ylo - 2.4, xt + 8.8)
    ax.set_ylim(-gap - 1.0, gap + 1.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.annotate("", xy=(ylo - 2.0, 2.6), xytext=(ylo - 2.0, -2.6),
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, mutation_scale=7))
    ax.text(ylo - 2.15, 0, "c", fontsize=8, style="italic", ha="right", va="center")


def panel_elf(ax, data):
    """(b) ELF asymmetry on the threefold axis through each cation."""
    core = 0.6
    ax.axvspan(0, core, color="#f1f2f4", lw=0, zorder=0)
    ax.text(core / 2, 0.155, "core\n(not\nread)", ha="center", va="top", fontsize=6.2, color=INK2)
    ax.axhline(0, color=INK2, lw=0.6, zorder=1)
    peaks = {}
    for m in MATS:
        e = data["elf"][m]
        r = np.array(e["r_A"])
        msk = r >= core - 1e-9
        bel = data["geometry"][m]["B"]["element"]
        ls = "-" if bel == "Sb" else (0, (3.5, 1.8))
        ax.plot(r[msk], np.array(e["B"])[msk], color=C_B, lw=1.5, ls=ls, zorder=3)
        ax.plot(r[msk], np.array(e["A"])[msk], color=C_A, lw=1.2, zorder=2)
        peaks.setdefault(bel, []).append(float(max(np.array(e["B"])[msk])))
        peaks.setdefault("A", []).append(float(max(abs(np.array(e["A"])[msk]))))
    rng = lambda v: f"{min(v):.2f}" if f"{min(v):.2f}" == f"{max(v):.2f}" else f"{min(v):.2f}–{max(v):.2f}"
    ax.set_xlim(0, 2.0)
    ax.set_ylim(-0.03, 0.17)
    ax.set_xlabel("distance from cation along $c$ (Å)")
    ax.set_ylabel("ΔELF (long − short bond side)")
    ax.set_yticks([0, 0.05, 0.10, 0.15])
    ax.text(1.32, max(peaks["Sb"]) + 0.003, f"B = Sb ({rng(peaks['Sb'])})", fontsize=6.7, va="bottom")
    ax.text(0.66, 0.021, f"B = Bi ({rng(peaks['Bi'])})", fontsize=6.7, va="center")
    ax.text(1.98, -0.021, f"A = Pb, Sn (|ΔELF| ≤ {max(peaks['A']):.2f})", fontsize=6.7, ha="right",
            va="center")
    return peaks


def panel_matrix(ax_d, ax_i, data):
    """(c) composition test: off-centring and bond-energy split per site."""
    rows = {m: 3 - i for i, m in enumerate(MATS)}
    off = 0.17
    for m in MATS:
        y = rows[m]
        g, h = data["geometry"][m], data["icohp"][m]
        for site, col, bar, yy in (("B", C_B, C_B_LIGHT, y + off), ("A", C_A, "#d5d9de", y - off)):
            dv = g[site]["delta_A"]
            ax_d.plot([0, dv], [yy, yy], color=bar, lw=2.4, zorder=1, solid_capstyle="butt")
            ax_d.plot(dv, yy, "o", ms=5.2, mfc=col, mec="white", mew=0.8, zorder=3, clip_on=False)
            s, l = -h[site]["short_icohp"], -h[site]["long_icohp"]
            ax_i.plot([l, s], [yy, yy], color=col, lw=1.4, zorder=1)
            ax_i.plot(s, yy, "o", ms=5.2, mfc=col, mec="white", mew=0.8, zorder=3)
            ax_i.plot(l, yy, "o", ms=4.8, mfc="white", mec=col, mew=1.2, zorder=3)
        ax_i.text(-h["B"]["short_icohp"] + 0.1, y + off, f"{h['B']['ratio']:.1f}×", fontsize=6.5,
                  va="center", ha="left")
        ax_d.text(-0.025, y, fml(m), ha="right", va="center", fontsize=7.3)
    for ax in (ax_d, ax_i):
        ax.set_ylim(-0.55, 3.95)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        for yl in (0.5, 1.5, 2.5):
            ax.axhline(yl, color=GRID, lw=0.6, zorder=0)
    ax_d.set_xlim(0, 0.2)
    ax_d.set_xticks([0, 0.1, 0.2])
    ax_d.set_xticklabels(["0", "0.1", "0.2"])
    ax_d.set_xlabel("off-centring\nδ (Å)")
    ax_i.set_xlim(0.3, 2.3)
    ax_i.set_xticks([0.5, 1.0, 1.5, 2.0])
    ax_i.set_xticklabels(["0.5", "1", "1.5", "2"])
    ax_i.set_xlabel("−ICOHP\n(eV per bond)")
    ax_i.plot([], [], "o", ms=5, mfc=INK2, mec="white", label="short")
    ax_i.plot([], [], "o", ms=4.6, mfc="white", mec=INK2, mew=1.2, label="long")
    ax_i.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=6.5,
                handletextpad=0.05, columnspacing=0.6, borderaxespad=0.1)
    return ([data["icohp"][m]["B"]["ratio"] for m in MATS], [data["icohp"][m]["A"]["ratio"] for m in MATS])


def panel_defects(ax, data, fig, legend_xy):
    """(d) model conduction type at every chemical-potential vertex."""
    rows = {m: 3 - i for i, m in enumerate(MATS)}
    style = {"A_B": ("o", C_B, 6.0), "B_Te": ("D", C_BTE, 4.8), "B_A": ("s", C_A, 5.4)}
    ax.axvline(0, color=INK, lw=0.8, zorder=1)
    for y in range(4):
        ax.axhline(y, color=GRID, lw=0.6, zorder=0)
    counts = {"A_B": 0, "B_Te": 0, "B_A": 0}
    n_p = n_tot = n_neg = 0
    for m in MATS:
        for v in data["defects"][m]:
            mk, col, ms = style[v["class"]]
            counts[v["class"]] += 1
            n_tot += 1
            n_p += v["type"] == "p"
            n_neg += v["Ef_eV"] < 0
            ax.plot(v["log10_p_over_n"], rows[m], mk, ms=ms, mfc=col, mec="white", mew=0.8, zorder=3)
        ax.text(-4.9, rows[m], fml(m), ha="right", va="center", fontsize=7.3)
    ax.set_xlim(-4.5, 13.2)
    ax.set_ylim(-0.5, 3.75)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([-4, 0, 4, 8, 12])
    ax.set_xlabel("log$_{10}$(p/n) at each chemical-potential vertex")
    ax.text(-0.3, 3.55, "← n", ha="right", va="center", fontsize=6.8, color=INK2)
    ax.text(0.3, 3.55, "p →", ha="left", va="center", fontsize=6.8, color=INK2)
    ax.text(13.1, 3.55, f"{n_p} of {n_tot} vertices p-type", ha="right", va="center",
            fontsize=8, fontweight="bold")
    v3 = next(v for v in data["defects"]["Pb2Bi2Te5"] if v["type"] == "n")
    ax.annotate(f"only n point: {site_sub('Bi', 'Pb')} donor and {site_sub('Pb', 'Bi')} acceptor\n"
                f"differ by {v3['gap_to_second_meV']:.1f} meV, so it is fully compensated",
                xy=(v3["log10_p_over_n"], rows["Pb2Bi2Te5"] - 0.08), xytext=(-4.3, 1.5),
                fontsize=6.1, ha="left", va="center", color=INK2,
                bbox=dict(fc="white", ec="none", pad=0.4),
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=0, shrinkB=2))
    h = [Line2D([], [], ls="", marker="o", ms=5.6, mfc=C_B, mec="white",
                label=f"{site_sub('A', 'B')} acceptor ×{counts['A_B']}"),
         Line2D([], [], ls="", marker="D", ms=4.6, mfc=C_BTE, mec="white",
                label=f"{site_sub('B', 'Te')} acceptor ×{counts['B_Te']}"),
         Line2D([], [], ls="", marker="s", ms=5.0, mfc=C_A, mec="white",
                label=f"{site_sub('B', 'A')} donor ×{counts['B_A']}")]
    W, H = fig.get_size_inches()
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(legend_xy[0] / W, legend_xy[1] / H),
               fontsize=6.7, ncol=3, handletextpad=0.1, columnspacing=0.9, borderaxespad=0,
               title=f"lowest-energy defect ({site_sub('X', 'Y')} = X on a Y site):",
               title_fontsize=6.7, alignment="left")
    return counts, n_p, n_tot, n_neg


def panel_pf(ax_n, ax_p, data):
    """(e) power factor, AMSET + SOC, 300 K, holes vs electrons."""
    lo, hi = 1e18, 2.2e20
    ratios, ends = {}, []
    for m in MATS:
        t = data["transport"][m]
        dop, pf = np.array(t["doping_cm3"]), np.array(t["PF_mW_mK2"])
        col = C_PB if m.startswith("Pb") else C_SN
        ls = "-" if "Sb" in m else (0, (3.5, 1.8))
        neg = (dop < 0) & (abs(dop) >= lo * 0.99)
        pos = (dop > 0) & (dop >= lo * 0.99)
        ax_n.plot(-dop[neg], pf[neg], color=col, ls=ls, lw=1.5)
        ax_p.plot(dop[pos], pf[pos], color=col, ls=ls, lw=1.5)
        for v in data["defects"][m]:
            x = abs(v["p_cm3"] - v["n_cm3"])
            ax, dd, pp = ((ax_p, dop[pos], pf[pos]) if v["type"] == "p"
                          else (ax_n, -dop[neg][::-1], pf[neg][::-1]))
            ax.plot(x, np.interp(np.log10(x), np.log10(dd), pp), "o", ms=5.0, mfc=col,
                    mec="white", mew=0.8, zorder=4)
        ratios[m] = round(pf[np.argmin(abs(dop - 1e20))] / pf[np.argmin(abs(dop + 1e20))], 2)
        ends.append([pf[pos][-1], m, col])
    ends.sort()
    for i in range(1, len(ends)):                          # dodge direct labels
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + 0.75)
    for y, m, col in ends:
        ax_p.plot([2.5e20, 4.2e20], [y, y], color=col, lw=1.5, clip_on=False,
                  ls="-" if "Sb" in m else (0, (3.5, 1.8)))
        ax_p.text(4.8e20, y, fml(m), fontsize=6.6, va="center", ha="left")
    for ax in (ax_n, ax_p):
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ax.set_xticks([1e19, 1e20])
        ax.set_ylim(0, 12.5)
        ax.yaxis.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    ax_n.invert_xaxis()
    ax_p.spines["left"].set_visible(False)
    ax_p.tick_params(axis="y", left=False, labelleft=False)
    ax_n.set_ylabel("power factor (mW m$^{-1}$ K$^{-2}$)")
    ax_n.set_xlabel("electrons (cm$^{-3}$)")
    ax_p.set_xlabel("holes (cm$^{-3}$)")
    ax_n.set_title("n-type", fontsize=7, color=INK2, pad=2)
    ax_p.set_title("p-type", fontsize=7, color=INK2, pad=2)
    ax_n.text(0.06, 0.97, f"at 10$^{{20}}$ cm$^{{-3}}$, PF$_p$/PF$_n$\n"
              f"= {min(ratios.values()):.1f}–{max(ratios.values()):.1f}× in all four",
              transform=ax_n.transAxes, fontsize=6.5, va="top", ha="left")
    ax_n.text(0.06, 0.70, "dots: native-defect\ncarrier densities (d)", transform=ax_n.transAxes,
              fontsize=6.3, va="top", ha="left", color=INK2)
    return ratios


def draw(data, out_stem):
    W, H = 7.2, 6.55
    fig = plt.figure(figsize=(W, H))

    def ax_at(x0, y0, w, h):   # inches -> figure fraction
        return fig.add_axes([x0 / W, y0 / H, w / W, h / H])

    a = ax_at(0.10, 3.72, 2.62, 2.48)
    b = ax_at(3.20, 4.10, 1.60, 1.92)
    c1 = ax_at(5.72, 4.10, 0.44, 1.92)
    c2 = ax_at(6.27, 4.10, 0.86, 1.92)
    d = ax_at(1.02, 1.12, 2.30, 1.62)
    en = ax_at(4.00, 1.12, 1.02, 1.62)
    ep = ax_at(5.07, 1.12, 1.02, 1.62)

    panel_layer(a, data)
    peaks = panel_elf(b, data)
    ratios_B, ratios_A = panel_matrix(c1, c2, data)
    counts, n_p, n_tot, n_neg = panel_defects(d, data, fig, (0.30, 0.40))
    pf_ratio = panel_pf(en, ep, data)

    tag(fig, 0.30, 6.26, "a", "One layer, two lone-pair cations")
    tag(fig, 2.80, 6.26, "b", "Lone-pair lobe only on B")
    tag(fig, 5.00, 6.26, "c", "Same in all four")
    tag(fig, 0.30, 2.98, "d", "Native defects make it p-type")
    tag(fig, 3.55, 2.98, "e", "p-type also has the higher power factor",
        note="AMSET + SOC, 300 K", note_right=7.06)

    # shared key for a–c
    ky = 3.40 / H
    items = [(C_B, "#7a3509", "B site (Sb, Bi), next to the vdW gap: lone pair expressed"),
             (C_A, "#3f4650", "A site (Pb, Sn), layer interior: lone pair silent"),
             (C_TE, C_TE_EDGE, "Te")]
    x = 0.36 / W
    for fc, ec, txt in items:
        fig.patches.append(plt.Circle((x, ky), 0.05 / H, transform=fig.transFigure, fc=fc, ec=ec, lw=0.6))
        fig.text(x + 0.10 / W, ky, txt, va="center", fontsize=7)
        x += (0.32 + 0.050 * len(txt)) / W

    ns = [v for m in MATS for v in data["onsite_s"][m].values()]
    fig.text(0.30 / W, 0.06 / H,
             f"Both cations keep their s$^2$ pair (COGITO on-site s occupation {min(ns):.2f}–{max(ns):.2f}); "
             f"only B expresses it stereochemically.\n"
             f"d: the lowest $E_f$ is negative at {n_neg} of {n_tot} vertices (beyond the dilute limit), "
             f"so d shows the p/n tendency; its carrier densities are model values.",
             fontsize=6.3, color=INK2, va="bottom", ha="left", linespacing=1.35)

    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)
    return {"elf_peaks": {k: [round(x, 4) for x in v] for k, v in peaks.items()},
            "icohp_ratio_B": ratios_B, "icohp_ratio_A": ratios_A,
            "defect_class_counts": counts, "p_type_vertices": n_p, "vertices": n_tot,
            "vertices_with_negative_lowest_Ef": n_neg, "PF_p_over_n_at_1e20": pf_ratio}


if __name__ == "__main__":
    data = collect()
    out = ROOT / "02_图表/图2重绘_位点选择性孤对"
    summary = draw(data, str(out))
    data["summary"] = summary
    (ROOT / "02_图表/图2重绘_源数据.json").write_text(json.dumps(data, ensure_ascii=False, indent=1))
    print(json.dumps(summary, ensure_ascii=False))
