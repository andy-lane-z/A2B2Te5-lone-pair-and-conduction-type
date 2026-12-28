#!/usr/bin/env python3
"""
Six small panels for the paper thread, in the style of the MnIn2Se4 / Mn2In2Se5 reference
figure (polyhedral renders + compact plots). Text is kept to labels; caveats live in the caption.

  a  structure: Sn2Bi2Te5 nonuple layer, terminal Te1 vs bridging Te2/Te3   (render)
  b  SnTe6 (A) vs BiTe6 (B): same 3m site, B off-centre with a lone-pair lobe (render)
  c  both s2 pairs active: A s-Te p and B s-Te p COHP near the VBM          (line)
  d  only B is lopsided: ELF asymmetry along c vs distance from the cation   (line)
     + site swap (L4-1 supercells): the same cation on the B and the A site   (slope)
  e  antisite acceptors vs donors: log10(p/n) at every chemical-potential vertex (dot strip)
     + measured type of the two samples obtained in the nonuple phase (Expt. column)
  f  holes win: PF holes vs electrons (dumbbell); A = Sn > Pb: hole mobility vs p (line)

Data come from repository files only, through
14_论点证据链与本地补算清单_20261219/脚本/verify_thread_evidence.py and the ELF reader of
13_孤对冻结畸变与轨道COHP_20261219/02_能量与ELF/脚本/analyze_energy_elf.py (both imported).
c: Pb2Bi2Te5 is read from 13_…/13_Pb2Bi2Te5_LOBSTER统一设置/lobster_03设置 (same INCAR as the other three:
ISMEAR 0, IVDW 12); its 03 run used ISMEAR -5 without vdW and gave a spiky curve.
f: AMSET 0.5.1 on the dense PBE+SOC bands, 13_…/16_AMSET致密网格复核/<m>/dense_if1 (since 2026-12-27, L4-2;
before that the 12x12x2 run in 05_SOC_AMSET补算, which verify_thread_evidence.py still tabulates).
No DFT is run.

    python 10_脚本/fig_lone_pair_thread.py .

Writes 02_图表/图_孤对主线_位点选择与输运.{png,pdf,svg}, one file per panel in
02_图表/图_孤对主线_分图/, and 02_图表/图_孤对主线_源数据.json.
"""
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, Polygon
from scipy.spatial import ConvexHull

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
OUTDIR = ROOT / "02_图表"
PANELDIR = OUTDIR / "图_孤对主线_分图"
STEM = "图_孤对主线_位点选择与输运"


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sys.argv = [sys.argv[0], str(ROOT)]
vte = load("vte", "14_论点证据链与本地补算清单_20261219/脚本/verify_thread_evidence.py")
ael = load("ael", "13_孤对冻结畸变与轨道COHP_20261219/02_能量与ELF/脚本/analyze_energy_elf.py")

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]   # left to right, top to bottom

# palette: red/blue/green pass the adjacent-pair CVD check; orange is a labelled highlight
RED, BLUE, GREEN, ORANGE = "#D2453F", "#3B6FB6", "#2E9E5B", "#E08A1E"
GRAY, INK, MUTED = "#9AA0A6", "#1F2328", "#5F6368"
LP_PURPLE = "#8E6CC4"

# one colour per compound (validated, CVD-safe as a set): hue = A element (Sn violet, Pb teal),
# shade = B element (Sb dark, Bi light); Pb compounds are also dashed so overlapping curves stay visible
MAT_COLOR = {"Sn2Sb2Te5": "#5B3FC4", "Sn2Bi2Te5": "#A48CF0", "Pb2Sb2Te5": "#00806A", "Pb2Bi2Te5": "#4FC7A8"}
MAT_STYLE = {m: dict(color=c, ls="-" if m.startswith("Sn") else (0, (4, 1.6))) for m, c in MAT_COLOR.items()}


def mat_handles():
    return ([Line2D([], [], lw=1.6, **MAT_STYLE[m]) for m in MAT_COLOR],
            ["".join(f"$_{c}$" if c.isdigit() else c for c in m) for m in MAT_COLOR])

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
def read_poscar(path):
    L = Path(path).read_text().split("\n")
    s = float(L[1])
    lat = np.array([[float(x) for x in L[i].split()[:3]] for i in (2, 3, 4)]) * s
    el, n = L[5].split(), [int(x) for x in L[6].split()]
    sp = [e for e, k in zip(el, n) for _ in range(k)]
    fr = np.array([[float(x) for x in L[8 + i].split()[:3]] for i in range(sum(n))])
    return lat, sp, fr


def octahedra(m):
    """Off-centre shift of A and B from their Te6 centroid, and the six bond lengths (lambda = 1)."""
    lat, sp, fr = read_poscar(vte.L13 / f"01_冻结畸变结构/{m}/lambda_1.00/POSCAR")
    cart = fr @ lat
    shifts = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]) @ lat
    te = np.array([cart[i] + t for i, s in enumerate(sp) if s == "Te" for t in shifts])
    out = {}
    for i, s in enumerate(sp):
        if s == "Te":
            continue
        d = np.linalg.norm(te - cart[i], axis=1)
        idx = np.argsort(d)[:6]
        out["A" if s == vte.A_of(m) else "B"] = {
            "delta_A": round(float(np.linalg.norm(te[idx].mean(0) - cart[i])), 4),
            "bonds_A": [round(float(x), 4) for x in sorted(d[idx])]}
    return out


# Pb2Bi2Te5 COHP from the rerun with the other three compounds' INCAR (L3-3); the 03 run used ISMEAR -5
COHP_RERUN = {"Pb2Bi2Te5": "13_Pb2Bi2Te5_LOBSTER统一设置"}


def cohp_source(m):
    if m in COHP_RERUN:
        d = vte.L13 / COHP_RERUN[m]
        return d / "lobster_03设置/COHPCAR.lobster.gz", d / "结果.json", f"13_…/{COHP_RERUN[m]}/lobster_03设置"
    return (vte.L13 / f"03_轨道分解COHP/{m}/lambda_1.00/COHPCAR.lobster.gz", vte.L13 / "03_轨道分解COHP/结果.json",
            f"13_…/03_轨道分解COHP/{m}/lambda_1.00")


def cohp_read(m):
    """Summed pCOHP and integrated pCOHP of cation s - Te p pairs (A, B) and of all orbital pairs.
    LOBSTER sign: positive pCOHP = antibonding; energies relative to E_F."""
    car, resf, src = cohp_source(m)
    res = json.loads(resf.read_text(encoding="utf-8"))[m]
    L = gzip.open(car, "rt").read().splitlines()
    nc, _, ne = (int(x) for x in L[1].split()[:3])
    labels = L[2:2 + nc]
    D = np.array([list(map(float, l.split())) for l in L[2 + nc:2 + nc + ne]])
    A, B = vte.A_of(m), vte.B_of(m)
    out = {k: np.zeros(ne) for k in ("a", "b", "ia", "ib", "itot")}
    for i, lab in enumerate(labels[1:], start=1):
        mm = vte.LAB.match(lab)
        if not mm or mm.group(4) is None:
            continue
        e1, o1, e2, o2 = mm.group(2), mm.group(4), mm.group(5), mm.group(7)
        out["itot"] += D[:, 2 + 2 * i]
        if e1 == "Te" and e2 == "Te":
            continue
        cat, co, to = (e1, o1, o2) if e1 != "Te" else (e2, o2, o1)
        if co[1] == "s" and to[1] == "p":
            k = "a" if cat == A else ("b" if cat == B else None)
            if k:
                out[k] += D[:, 1 + 2 * i]
                out["i" + k] += D[:, 2 + 2 * i]
    return D[:, 0], out, res, src


def anti_pct(m, w=1.0):
    """Cation s - Te p share of the antibonding integral from E_VBM - w to E_F, as in
    verify_thread_evidence.lobster(); checked equal to it where both read the same run."""
    E, o, res, _ = cohp_read(m)
    vbm = res["VBM_minus_EF_eV"]
    win = {k: np.interp(0.0, E, o[k]) - np.interp(vbm - w, E, o[k]) for k in ("ia", "ib", "itot")}
    pct = round(100 * (win["ia"] + win["ib"]) / win["itot"], 1)
    if m not in COHP_RERUN:
        ref = vte.lobster(m, windows=(w,))[0][0]["cation_s-Te_p_percent"]
        assert abs(pct - ref) < 0.05, (m, pct, ref)
    return pct


def cohp_curves(m):
    """Summed pCOHP of cation s - Te p pairs, A and B separately (LOBSTER, PBE, lambda = 1).
    Energies returned relative to the VBM."""
    E, o, res, src = cohp_read(m)
    vbm = res["VBM_minus_EF_eV"]
    return {"E_minus_VBM_eV": (E - vbm).tolist(), "A_s-Te_p": o["a"].tolist(), "B_s-Te_p": o["b"].tolist(),
            "gap_eV_PBE_noSOC": res["gap_eV"], "source": src}


T_ELF = np.round(np.arange(0.45, 1.7001, 0.05), 3)


def elf_asymmetry(m):
    """ELF(r0 - t c) - ELF(r0 + t c) through the B and A atom at z < 0.5 (same atoms and sign as
    02_能量与ELF/结果.json: for B, -c is the long-bond Te2 side). lambda = 1.

    Read from the dz = 0 point of the A-site scan (07_A位冻结扫描/<m>/dz_p000), not from 02_能量与ELF:
    the structure is the same lambda = 1 POSCAR (checked below), but all four compounds there use one
    POTCAR family without semicore d (Sn, Sb, Pb, Bi). The 02_ runs mix Sb (no d) with Bi_d, Sn_d, Pb_d;
    the 5d shell in the Bi_d valence density flattens the ELF near Bi and makes Bi look about half of Sb.
    """
    d = vte.L13 / f"07_A位冻结扫描/{m}/dz_p000"
    ref = ael.read_poscar(vte.L13 / f"02_能量与ELF/{m}/lambda_1.00/POSCAR")
    lat, species, counts, coords = ael.read_poscar(d / "POSCAR")
    assert np.allclose(lat, ref[0]) and np.allclose(coords, ref[3], atol=1e-6), f"{m}: dz_p000 is not lambda = 1"
    elat, _, _, arr = ael.read_elf(d / "ELFCAR.gz")
    elf = ael.ELF(elat, arr)
    sl, i = {}, 0
    for s, c in zip(species, counts):
        sl[s] = list(range(i, i + c)); i += c
    z = np.array([0.0, 0.0, 1.0])
    out = {}
    for site, sp in (("B", species[0]), ("A", species[2])):
        k = [j for j in sl[sp] if coords[j, 2] < 0.5][0]
        r0 = coords[k] @ lat
        out[site] = (elf(r0[None, :] - T_ELF[:, None] * z) - elf(r0[None, :] + T_ELF[:, None] * z)).round(4).tolist()
    return out


SWAP_CSV = "14_论点证据链与本地补算清单_20261219/结果/14_L4-1补充判读.csv"
SWAP_MATS = ["Sn2Sb2Te5", "Pb2Bi2Te5"]


EXP_CSV = "14_论点证据链与本地补算清单_20261219/实验对照_20261221/与计算对照.csv"


def exp_types():
    """Measured conduction type (Hall + Seebeck sign) of the user's samples, from the experimental
    comparison written by 14_…/脚本/exp_transport.py. Only samples whose XRD matches the nonuple
    structure get a type; the two Sb samples are another phase and get None."""
    import csv
    rows = {r["sample"]: r for r in csv.DictReader(open(ROOT / EXP_CSV, encoding="utf-8-sig"))}
    return {m: (rows[m]["exp_type"] if rows[m]["phase"].startswith("nonuple") else None) for m in MATS}


def swap_data():
    """ELF asymmetry at t = 1 Å relative to the native B cation, for every cation on the B and the A site
    of the relaxed 81-atom supercells (L4-1). Read from the follow-up table written by
    14_…/脚本/l41_followup.py (one row per kind, lowest-energy start). A cation with only one site done
    (La: La_A still running) gets None on the other site."""
    import csv
    rows = list(csv.DictReader(open(ROOT / SWAP_CSV, encoding="utf-8-sig")))
    out = {}
    for m in SWAP_MATS:
        r = [x for x in rows if x["material"] == m]
        out[m] = {}
        for x in r:
            c = out[m].setdefault(x["cation"], {"s2": x["s2"] == "True", "B": None, "A": None,
                                                 "native": None})
            c[x["site"]] = float(x["dELF_over_hostB"])
            if x["kind"] == "host":
                c["native"] = x["site"]
    return out


AMSET = vte.L13 / "16_AMSET致密网格复核"
AMSET_RUN = "dense_if1"


def amset(m):
    return json.loads((AMSET / m / AMSET_RUN / "transport.json").read_text())


def pf_at(m, doping, T=300):
    """PF = mean of sigma_ii S_ii^2 over the three diagonal components (mW m^-1 K^-2), as in
    vte.transport and fig_bands_holes.py, and mu_IMP / mu_POP along xx."""
    t = amset(m)
    it, dop = t["temperatures"].index(T), np.array(t["doping"])
    i = int(np.argmin(abs(dop - doping)))
    assert abs(dop[i] / doping - 1) < 1e-6, (m, dop[i])
    S = np.diag(np.array(t["seebeck"])[i, it])            # uV/K
    sg = np.diag(np.array(t["conductivity"])[i, it])      # S/m
    imp, pop = (np.array(t["mobility"][k])[i, it][0, 0] for k in ("IMP", "POP"))
    return round(float(np.mean(sg * S ** 2)) * 1e-9, 3), round(float(imp / pop), 1)


def mobility_vs_p(m, T=300):
    t = amset(m)
    it = t["temperatures"].index(T)
    dop = np.array(t["doping"])
    rows = []
    for i in np.argsort(dop):
        if dop[i] <= 0:
            continue
        mob = {k: float(np.mean(np.diag(np.array(v)[i, it]))) for k, v in t["mobility"].items()}
        rows.append({"p_cm3": float(dop[i]), "mu_total": round(mob["overall"], 1), "mu_IMP": round(mob["IMP"], 1),
                     "mu_POP": round(mob["POP"], 1)})
    return rows


def collect():
    d = {k: {} for k in ("octa", "cohp", "elf_asym", "anti_pct", "defects", "pf", "mu_vs_p", "imp_over_pop")}
    d["elf_t_A"] = T_ELF.tolist()
    for m in MATS:
        d["octa"][m] = octahedra(m)
        d["elf_asym"][m] = elf_asymmetry(m)
        d["anti_pct"][m] = anti_pct(m, 1.0)
        d["defects"][m] = [{"vertex": r["vertex"], "lowest": r["lowest"], "class": r["class"],
                            "type": r["type"], "log10_p_over_n": r["log10_p_over_n"]} for r in vte.defects(m)]
        pf_p, d["imp_over_pop"][m] = pf_at(m, 1e20)
        d["pf"][m] = {"p": pf_p, "n": pf_at(m, -1e20)[0]}
        d["mu_vs_p"][m] = mobility_vs_p(m)
        d["cohp"][m] = cohp_curves(m)
    d["swap_rel_ELF_t1"] = swap_data()
    d["exp_type"] = exp_types()
    d["transport_source"] = f"{AMSET.relative_to(ROOT)}/<m>/{AMSET_RUN}/transport.json"
    return d


# =========================================================================== polyhedral render
def te_kind(fz):
    a = abs(fz)
    return "Te3" if a < 0.1 else ("Te2" if a < 0.3 else "Te1")


def slab(lat, sp, fr, nx, ny, A):
    cats, tes = [], []
    for i in range(-1, nx + 1):
        for j in range(-1, ny + 1):
            for s, f in zip(sp, fr):
                fz = f[2] - round(f[2])
                p = np.array([f[0] + i, f[1] + j, fz]) @ lat
                if s == "Te":
                    tes.append((te_kind(fz), p))
                elif 0 <= i < nx and 0 <= j < ny:
                    cats.append(("A" if s == A else "B", p))
    return cats, tes


def rot(azim, elev):
    a, e = np.radians(azim), np.radians(elev)
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, np.cos(e), -np.sin(e)], [0, np.sin(e), np.cos(e)]])
    return Rx @ Rz


def sphere_rgba(color, n=96):
    c = np.array(matplotlib.colors.to_rgb(color))
    u, v = np.meshgrid(np.linspace(-1, 1, n), np.linspace(1, -1, n))
    r2 = u ** 2 + v ** 2
    z = np.sqrt(np.clip(1 - r2, 0, 1))
    L = np.array([-0.45, 0.55, 0.70]); L /= np.linalg.norm(L)
    diff = np.clip(u * L[0] + v * L[1] + z * L[2], 0, 1)
    H = L + np.array([0, 0, 1]); H /= np.linalg.norm(H)
    spec_ = np.clip(u * H[0] + v * H[1] + z * H[2], 0, 1) ** 40
    rgb = np.clip(c[None, None, :] * (0.38 + 0.62 * diff[..., None]) + 0.55 * spec_[..., None], 0, 1)
    rgb = rgb * (1 - 0.35 * np.clip((np.sqrt(r2) - 0.9) * 10, 0, 1)[..., None])
    return np.dstack([rgb, np.clip((1 - np.sqrt(r2)) * n / 3, 0, 1)])


SPHERES = {}


def draw_sphere(ax, xy, r, color, z):
    if color not in SPHERES:
        SPHERES[color] = sphere_rgba(color)
    ax.imshow(SPHERES[color], extent=(xy[0] - r, xy[0] + r, xy[1] - r, xy[1] + r),
              zorder=z, interpolation="bilinear")


def octa_faces(verts):
    c = verts.mean(axis=0)
    faces = []
    for simp in ConvexHull(verts).simplices:
        tri = verts[simp]
        nrm = np.cross(tri[1] - tri[0], tri[2] - tri[0])
        nrm /= np.linalg.norm(nrm)
        if np.dot(nrm, tri.mean(axis=0) - c) < 0:
            nrm = -nrm
        faces.append((tri, nrm))
    return faces


def shade(color, nrm):
    L = np.array([-0.35, -0.75, 0.55]); L /= np.linalg.norm(L)
    f = 0.64 + 0.36 * max(0.0, float(np.dot(nrm, L)))
    return tuple(np.clip(np.array(matplotlib.colors.to_rgb(color)) * f, 0, 1))


TE_COLOR = {"Te1": GREEN, "Te2": ORANGE, "Te3": ORANGE}
POLY = {"A": "#7A98D0", "B": "#DE8079"}
EDGE = {"A": "#2F3E5C", "B": "#5A2E2A"}
CAT = {"A": BLUE, "B": RED}
VIEW = rot(-22, 9)


def render(ax, cats, tes, R, rad_te, rad_cat, alpha, bonds=False, long_cut=None):
    """Painter's algorithm in the rotated frame (depth = +y after R, far first).
    Returns projected (x, z, r) of every atom drawn."""
    te_pos = np.array([p for _, p in tes])
    items, used, drawn = [], set(), []
    for kind, p in cats:
        dd = np.linalg.norm(te_pos - p, axis=1)
        idx = np.argsort(dd)[:6]
        used.update(idx.tolist())
        for tri, nrm in octa_faces(te_pos[idx] @ R.T):
            items.append((tri[:, 1].mean(), "face", (tri, nrm, kind)))
        q = R @ p
        items.append((q[1], "atom", (q, rad_cat, CAT[kind])))
        if bonds:
            for k in idx:
                t = R @ te_pos[k]
                col = ORANGE if (long_cut is not None and dd[k] > long_cut) else "#3A3F45"
                items.append(((q[1] + t[1]) / 2, "bond", (q, t, col)))
    for k in used:
        items.append(((R @ te_pos[k])[1], "atom", (R @ te_pos[k], rad_te, TE_COLOR[tes[k][0]])))
    items.sort(key=lambda t: -t[0])
    for z, (_, typ, obj) in enumerate(items):
        zo = 1 + z * 0.01
        if typ == "face":
            tri, nrm, kind = obj
            ax.add_patch(Polygon(tri[:, [0, 2]], closed=True, facecolor=shade(POLY[kind], nrm),
                                 edgecolor=matplotlib.colors.to_rgba(EDGE[kind], 0.5), lw=0.35,
                                 alpha=alpha, zorder=zo))
        elif typ == "bond":
            q, t, col = obj
            ax.plot([q[0], t[0]], [q[2], t[2]], color=col, lw=1.7 if col == ORANGE else 1.3,
                    solid_capstyle="round", zorder=zo)
        else:
            q, r, col = obj
            draw_sphere(ax, (q[0], q[2]), r, col, zo)
            drawn.append((q[0], q[2], r))
    return np.array(drawn)


# =========================================================================== layout helpers
FIG_W, FIG_H = 7.2, 7.72
# panel boxes in inches on the full figure: (x0, y0, w, h)
BOX = {"a": (0.00, 5.10, 7.20, 2.62), "b": (0.00, 3.85, 7.20, 1.12),
       "c": (0.00, 1.90, 3.80, 1.95), "d": (3.80, 1.90, 3.40, 1.95),
       "e": (0.00, 0.00, 3.00, 1.90), "f": (3.00, 0.00, 4.20, 1.90)}
FRAME = [0.0, 0.0, FIG_W, FIG_H]   # the region of the full figure the current canvas shows
LABEL_W = 0.95                     # left label column of panels a and b
SLOT = (FIG_W - LABEL_W) / 4       # one column per compound in panels a and b


def slot_cx(i):
    return LABEL_W + SLOT * (i + 0.5)


def ax_in(fig, x, y, w, h):
    ox, oy, W, H = FRAME
    return fig.add_axes([(x - ox) / W, (y - oy) / H, w / W, h / H])


def ftext(fig, x, y, s, **kw):
    kw.setdefault("color", INK)
    ox, oy, W, H = FRAME
    return fig.text((x - ox) / W, (y - oy) / H, s, **kw)


def letter(fig, k, x, y):
    ftext(fig, x, y, k, fontsize=11, fontweight="bold", va="top", ha="left")


def title(ax, s, pad=4):
    ax.set_title(s, fontsize=7.2, loc="left", pad=pad, color=INK)


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def rows_axis(ax, show=True):
    ax.set_yticks(range(len(MATS)))
    ax.set_yticklabels([fml(m) for m in MATS] if show else [])
    ax.set_ylim(len(MATS) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    clean(ax)


# =========================================================================== a  four structures
def panel_a(fig, structs):
    x0, y0, w, h = BOX["a"]
    letter(fig, "a", x0 + 0.03, y0 + h - 0.02)
    prep, span = {}, 0.0
    for m in MATS:
        lat, sp, fr = structs[m]
        cats, tes = slab(lat, sp, fr, 2, 2, vte.A_of(m))
        tmp = plt.figure()
        pts = render(tmp.add_subplot(), cats, tes, VIEW, 0.44, 0.38, 0.36)
        plt.close(tmp)
        prep[m] = (cats, tes, pts, lat[2, 2])
        span = max(span, (VIEW @ np.array([0, 0, lat[2, 2]]))[2] + 1.6)
    H = 2.05
    s = H / span                                   # inches per Angstrom, same for all four
    yb = y0 + 0.30                                 # bottom of the structure axes
    for i, m in enumerate(MATS):
        cats, tes, pts, c = prep[m]
        xmin, xmax = (pts[:, 0] - pts[:, 2]).min(), (pts[:, 0] + pts[:, 2]).max()
        Wd = (xmax - xmin) * s
        ax = ax_in(fig, slot_cx(i) - Wd / 2, yb, Wd, H)
        ax.set_axis_off()
        render(ax, cats, tes, VIEW, 0.44, 0.38, 0.36)
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(-span / 2, span / 2)
        ax.set_aspect("equal")
        # van der Waals gap: empty space between this nonuple layer and the next one
        g = (VIEW @ np.array([0, 0, 0.47 * c]))[2]
        for lo, hi in ((g, span / 2), (-span / 2, -g)):
            ax.axhspan(lo, hi, color="#E6E8EB", lw=0, zorder=0)
        ftext(fig, slot_cx(i), yb - 0.04, fml(m), ha="center", va="top", fontsize=7.4, fontweight="bold")
        ftext(fig, slot_cx(i) - 0.06, yb - 0.21, f"A = {vte.A_of(m)}", ha="right", va="top", fontsize=6.8,
              color=BLUE, fontweight="bold")
        ftext(fig, slot_cx(i) + 0.06, yb - 0.21, f"B = {vte.B_of(m)}", ha="left", va="top", fontsize=6.8,
              color=RED, fontweight="bold")
    # layer labels in the left column, in inches (heights of the first compound)
    lab = ax_in(fig, 0.0, yb, LABEL_W, H)
    lab.set_axis_off()
    lab.set_xlim(0, LABEL_W)
    lab.set_ylim(-H / 2, H / 2)
    c0 = prep[MATS[0]][3]
    yin = lambda fz: (VIEW @ np.array([0, 0, fz * c0]))[2] * s
    # all nine atomic planes of one layer, top to bottom
    planes = [("Te1", GREEN, 0.426), ("B", RED, 0.330), ("Te2", ORANGE, 0.217), ("A", BLUE, 0.110),
              ("Te3", ORANGE, 0.0), ("A", BLUE, -0.110), ("Te2", ORANGE, -0.217), ("B", RED, -0.330),
              ("Te1", GREEN, -0.426)]
    for name, col, fz in planes:
        yy = yin(fz)
        if name.startswith("Te"):
            lab.add_patch(Ellipse((0.27, yy), 0.075, 0.075, facecolor=col, edgecolor="none"))
            lab.text(0.34, yy, name, va="center", ha="left", fontsize=6.5)
        else:
            lab.text(0.24, yy, name, va="center", ha="left", fontsize=7.2, color=col, fontweight="bold")
    g = yin(0.47)
    for lo, hi in ((g, H / 2), (-H / 2, -g)):
        lab.axhspan(lo, hi, xmin=0.18, color="#E6E8EB", lw=0, zorder=0)
        lab.text(0.24, (lo + hi) / 2, "vdW gap", va="center", ha="left", fontsize=6.3, color=MUTED, style="italic")
    lab.add_patch(FancyArrowPatch((0.08, yin(-0.15)), (0.08, yin(0.15)), arrowstyle="-|>", mutation_scale=7,
                                  lw=0.8, color=INK))
    lab.text(0.08, yin(0.2), "c", style="italic", fontsize=8, ha="center", va="bottom")
    for k, (col, t) in enumerate(((GREEN, "terminal Te"), (ORANGE, "bridging Te"))):
        yy = -H / 2 - 0.10 - k * 0.14
        lab.add_patch(Ellipse((0.27, yy), 0.075, 0.075, facecolor=col, edgecolor="none", clip_on=False))
        lab.text(0.34, yy, t, va="center", ha="left", fontsize=6.3)


# =========================================================================== b  octahedra
def panel_b(fig, d, structs):
    x0, y0, w, h = BOX["b"]
    letter(fig, "b", x0 + 0.03, y0 + h - 0.02)
    ftext(fig, 0.10, y0 + 0.62, "δ: shift from\nthe Te$_6$ centre", fontsize=6.3, color=MUTED, va="center",
          linespacing=1.25)
    ow, oh = 0.70, 0.76
    for i, m in enumerate(MATS):
        lat, sp, fr = structs[m]
        cats, tes = slab(lat, sp, fr, 1, 1, vte.A_of(m))
        te_pos = np.array([p for _, p in tes])
        for j, which in enumerate(("A", "B")):
            xc = slot_cx(i) + (j - 0.5) * 0.74
            ax = ax_in(fig, xc - ow / 2, y0 + 0.24, ow, oh)
            ax.set_axis_off()
            target = [(k, p) for k, p in cats if k == which and p[2] > 0][0]
            dd = np.linalg.norm(te_pos - target[1], axis=1)
            idx = np.argsort(dd)[:6]
            long_cut = (dd[idx].min() + dd[idx].max()) / 2 if which == "B" else None
            pts = render(ax, [target], [tes[k] for k in idx], VIEW, 0.46, 0.42, 0.28, bonds=True,
                         long_cut=long_cut)
            q = VIEW @ target[1]
            cx = ((pts[:, 0] - pts[:, 2]).min() + (pts[:, 0] + pts[:, 2]).max()) / 2
            cy = ((pts[:, 1] - pts[:, 2]).min() + (pts[:, 1] + pts[:, 2]).max()) / 2
            ax.set_xlim(cx - 3.0, cx + 3.0)
            ax.set_ylim(cy - 3.0 * oh / ow, cy + 3.0 * oh / ow)
            ax.set_aspect("equal")
            if which == "B":
                ax.add_patch(Ellipse((q[0] + 0.05, q[2] - 1.0), 0.75, 1.25, facecolor=LP_PURPLE, alpha=0.8,
                                     edgecolor="none", zorder=50))
                if i == 0:
                    ax.add_patch(FancyArrowPatch((q[0] - 1.05, q[2] - 0.45), (q[0] - 1.05, q[2] + 0.55),
                                                 arrowstyle="-|>", mutation_scale=6, lw=0.8, color=INK, zorder=52))
                    ax.text(q[0] - 1.2, q[2] + 0.05, "δ", fontsize=7, style="italic", ha="right", va="center",
                            zorder=52)
            el = vte.A_of(m) if which == "A" else vte.B_of(m)
            ftext(fig, xc, y0 + 1.01, f"{el}Te$_6$ ({which})", ha="center", va="bottom", fontsize=6.8,
                  fontweight="bold", color=CAT[which])
            ftext(fig, xc, y0 + 0.22, f"δ = {d['octa'][m][which]['delta_A']:.3f} Å", ha="center", va="top",
                  fontsize=6.4, fontweight="bold" if which == "B" else "normal")


# =========================================================================== c  COHP, four compounds
def panel_c(fig, d):
    x0, y0, w, h = BOX["c"]
    letter(fig, "c", x0 + 0.03, y0 + h - 0.02)
    ftext(fig, x0 + 0.25, y0 + h - 0.06, "Both s$^2$ pairs active", fontsize=7.2, va="top")
    aw, gap, left = 0.72, 0.10, x0 + 0.58
    for i, m in enumerate(MATS):
        cv = d["cohp"][m]
        E = np.array(cv["E_minus_VBM_eV"])
        sel = (E > -2.6) & (E < 0.12)
        ax = ax_in(fig, left + i * (aw + gap), y0 + 0.40, aw, 1.15)
        for key, col in (("B_s-Te_p", RED), ("A_s-Te_p", BLUE)):
            y = -np.array(cv[key])                    # plot -COHP: antibonding < 0
            ax.fill_betweenx(E[sel], 0, y[sel], color=col, alpha=0.12, lw=0)
            ax.plot(y[sel], E[sel], color=col, lw=1.4)
        ax.axhline(0, color=MUTED, lw=0.7, ls=(0, (3, 2)))
        ax.axvline(0, color=INK, lw=0.5)
        ax.set_xlim(-4.0, 0.6)
        ax.set_ylim(-2.5, 0.35)
        ax.set_xticks([-3, 0])
        ax.set_yticks([-2, -1, 0])
        if i == 0:
            ax.set_ylabel("E − E$_{VBM}$ (eV)")
            ax.text(-3.85, 0.05, "VBM", fontsize=6.0, color=MUTED, va="bottom")
        else:
            ax.set_yticklabels([])
        ax.set_title(fml(m), fontsize=6.6, pad=3)
        ax.text(-3.85, -2.35, f"{int(d['anti_pct'][m] + 0.5)}%", fontsize=7, fontweight="bold", va="bottom")
        clean(ax)
        if i == 2:
            ax.legend([Line2D([], [], color=BLUE, lw=1.6), Line2D([], [], color=RED, lw=1.6)],
                      ["A s–Te p", "B s–Te p"], ncol=2, frameon=False, fontsize=6.5, loc="lower center",
                      bbox_to_anchor=(0.55, 1.16), handlelength=1.4, columnspacing=0.8, borderaxespad=0.1)
    ftext(fig, left + 2 * (aw + gap) - gap / 2, y0 + 0.14, "−COHP   (% = cation s–Te p share of VBM antibonding)",
          ha="center", va="center", fontsize=6.5)


# =========================================================================== d  ELF asymmetry
def panel_d(fig, d):
    x0, y0, w, h = BOX["d"]
    letter(fig, "d", x0, y0 + h - 0.02)
    ftext(fig, x0 + 0.25, y0 + h - 0.06, "Expression follows the site", fontsize=7.2, va="top")
    t = np.array(d["elf_t_A"])
    aw, left = 0.82, x0 + 0.55
    axes = []
    for k, (site, ttl) in enumerate((("B", "B site (Sb, Bi)"), ("A", "A site (Sn, Pb)"))):
        ax = ax_in(fig, left + k * (aw + 0.08), y0 + 0.40, aw, 1.10)
        for m in MATS:
            ax.plot(t, d["elf_asym"][m][site], **MAT_STYLE[m], lw=1.5)
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.set_xlim(0.45, 1.7)
        ax.set_ylim(-0.03, 0.17)
        ax.set_xticks([0.5, 1.0, 1.5])
        ax.set_yticks([0, 0.05, 0.10, 0.15])
        if k == 0:
            ax.set_ylabel("ELF asymmetry")
        else:
            ax.set_yticklabels([])
        clean(ax)
        title(ax, ttl, pad=4)
        axes.append(ax)
    axes[1].legend(*mat_handles(), ncol=1, frameon=False, fontsize=6.0, loc="upper right",
                   bbox_to_anchor=(1.04, 1.02), handlelength=1.7, labelspacing=0.25, borderaxespad=0.1,
                   handletextpad=0.4)
    ftext(fig, left + aw + 0.04, y0 + 0.10, "distance from cation along c (Å)", ha="center", va="center",
          fontsize=6.8)

    # site swap: each cation drawn on the B site and on the A site (t = 1 Å, relative to native B).
    # s2 cations in the compound colour (filled = native site, open = swapped), closed-shell cations grey.
    sw = d["swap_rel_ELF_t1"]
    ax = ax_in(fig, x0 + 2.72, y0 + 0.40, 0.62, 1.10)
    off = {"Sn2Sb2Te5": -0.08, "Pb2Bi2Te5": 0.08}
    xs = {"B": 0.0, "A": 1.0}
    for m in SWAP_MATS:
        for el, c in sw[m].items():
            if c["s2"]:
                continue
            pts = [(xs[s] + off[m], c[s]) for s in ("B", "A") if c[s] is not None]
            ax.plot(*zip(*pts), color=GRAY, lw=0.7, zorder=1)
            ax.scatter(*zip(*pts), s=7, color=GRAY, lw=0, zorder=2)
    for m in SWAP_MATS:
        col, ls = MAT_STYLE[m]["color"], MAT_STYLE[m]["ls"]
        for el, c in sw[m].items():
            if not c["s2"]:
                continue
            ax.plot([xs["B"] + off[m], xs["A"] + off[m]], [c["B"], c["A"]], color=col, ls=ls, lw=1.2, zorder=3)
            for s in ("B", "A"):
                nat = c["native"] == s
                ax.scatter(xs[s] + off[m], c[s], s=16, zorder=4 + (not nat), linewidths=1.0,
                           facecolors=col if nat else "white", edgecolors=col)
    lab = dict(fontsize=6.0, va="center")
    for m, el in (("Sn2Sb2Te5", "Sn"), ("Pb2Bi2Te5", "Pb")):          # A cations moved onto B
        ax.text(xs["B"] + off[m] - 0.16, sw[m][el]["B"], el, ha="right", **lab)
    for m, el, dy in (("Sn2Sb2Te5", "Sb", 0.07), ("Pb2Bi2Te5", "Bi", -0.07)):   # B cations moved onto A
        ax.text(xs["A"] + 0.24, sw[m][el]["A"] + dy, el, ha="left", **lab)
    ax.text(0.22, -0.37, "no s$^2$", ha="left", color=MUTED, **lab)
    ax.axhline(0, color=MUTED, lw=0.6, zorder=0)
    ax.set_xlim(-0.72, 1.62)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["B", "A"])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(-0.46, 1.18)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_ylabel("relative to native B", labelpad=1, fontsize=6.3)
    clean(ax)
    title(ax, "Site swap", pad=4)
    ax.legend([Line2D([], [], ls="", marker="o", ms=4.0, mew=1.0, color=INK),
               Line2D([], [], ls="", marker="o", ms=4.0, mew=1.0, markerfacecolor="white", markeredgecolor=INK)],
              ["native", "swapped"], ncol=2, frameon=False, fontsize=6.0, loc="center",
              bbox_to_anchor=(0.30, -0.27), handletextpad=0.1, columnspacing=0.6, borderaxespad=0.0,
              handlelength=0.8)


# =========================================================================== e  defects
def panel_e(fig, d):
    x0, y0, w, h = BOX["e"]
    letter(fig, "e", x0 + 0.03, y0 + h - 0.02)
    ax = ax_in(fig, x0 + 0.85, y0 + 0.40, 1.80, 1.02)
    style = {"A_B": dict(facecolor=RED, edgecolor=RED), "B_Te": dict(facecolor="white", edgecolor=RED),
             "B_A": dict(facecolor=BLUE, edgecolor=BLUE)}
    ax.axvspan(-6, 0, color="#EEF0F2", lw=0, zorder=0)
    # one row per compound, all vertices on the row's line (5 / 4 / 5 / 4 corners of the stability
    # region); points closer than 0.45 decades would overlap and are moved up and down by 0.17 rows
    for i, m in enumerate(MATS):
        ax.axhline(i, color="#E3E6EA", lw=0.6, zorder=1)
        x = [r["log10_p_over_n"] for r in d["defects"][m]]
        for k, r in enumerate(d["defects"][m]):
            near = [j for j in range(len(x)) if j != k and abs(x[j] - x[k]) < 0.45]
            dy = 0 if not near else -0.17 if k < near[0] else 0.17
            ax.scatter(x[k], i + dy, s=17, lw=1.0, zorder=3, **style[r["class"]])
    ax.axvline(0, color=INK, lw=0.6)
    rows_axis(ax)
    ax.set_ylim(3.9, -0.5)
    ax.text(-0.3, 3.72, "n-type", ha="right", va="center", fontsize=6.5, color=MUTED)
    ax.text(0.3, 3.72, "p-type", ha="left", va="center", fontsize=6.5, fontweight="bold")
    ax.set_xlim(-4.4, 5.8)
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.set_xlabel("log$_{10}$(holes / electrons)  per growth condition", labelpad=2)
    # measured type, right of the plot: only the two samples obtained in the nonuple phase
    # (the Sb samples are another phase, "–"); the caption gives the Hall densities
    col = ax.get_yaxis_transform()     # x in axes units, y in data units
    xc = 1.0 + 0.17 / 1.80
    ax.text(xc, -0.62, "Expt.", transform=col, ha="center", va="bottom", fontsize=6.5, color=MUTED,
            clip_on=False)
    for i, m in enumerate(MATS):
        t = d["exp_type"][m]
        ax.text(xc, i, t if t else "–", transform=col, ha="center", va="center", clip_on=False,
                fontsize=7.5 if t else 6.5, fontweight="bold" if t else "normal", color=INK if t else MUTED)
    handles = [Line2D([], [], ls="", marker="o", ms=4.6, mew=1.1, markerfacecolor=st["facecolor"],
                      markeredgecolor=st["edgecolor"]) for st in style.values()]
    ax.legend(handles, ["A on B site (acceptor)", "B on Te site (acceptor)", "B on A site (donor)"], ncol=1,
              frameon=False, fontsize=6.3, loc="lower left", bbox_to_anchor=(-0.03, 1.0), handletextpad=0.2,
              labelspacing=0.2, borderaxespad=0.1, title="lowest-energy defect", title_fontsize=6.3,
              alignment="left")


# =========================================================================== f  transport
def panel_f(fig, d):
    x0, y0, w, h = BOX["f"]
    letter(fig, "f", x0, y0 + h - 0.02)
    ax1 = ax_in(fig, x0 + 0.95, y0 + 0.40, 1.15, 1.02)
    for i, m in enumerate(MATS):
        p, n = d["pf"][m]["p"], d["pf"][m]["n"]
        ax1.plot([n, p], [i, i], color="#C9CDD2", lw=1.6, zorder=1)
        ax1.scatter(n, i, s=24, color=GRAY, zorder=3)
        ax1.scatter(p, i, s=28, color=ORANGE, zorder=3)
        ax1.text(p + 1.2, i, f"×{p / n:.1f}", va="center", fontsize=6.6, fontweight="bold")
    rows_axis(ax1)
    ax1.set_xlim(0, 31)
    ax1.set_xticks([0, 10, 20, 30])
    ax1.set_xlabel("PF (mW m$^{-1}$ K$^{-2}$)")
    ax1.legend([Line2D([], [], ls="", marker="o", ms=4.6, color=ORANGE),
                Line2D([], [], ls="", marker="o", ms=4.6, color=GRAY)], ["holes", "electrons"], ncol=1,
               frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(-0.05, 1.0), handletextpad=0.1,
               labelspacing=0.2, borderaxespad=0.1)
    ax2 = ax_in(fig, x0 + 2.62, y0 + 0.40, 1.48, 1.02)
    for m in MATS:
        r = [x for x in d["mu_vs_p"][m] if x["p_cm3"] <= 1.05e20]
        ax2.plot([x["p_cm3"] for x in r], [x["mu_total"] for x in r], **MAT_STYLE[m], lw=1.6)
    ax2.set_xscale("log")
    ax2.set_xlim(1e17, 1.3e20)
    ax2.set_xticks([1e17, 1e18, 1e19, 1e20])
    ax2.set_xticklabels(["10$^{17}$", "10$^{18}$", "10$^{19}$", "10$^{20}$"])
    ax2.set_ylim(0, 1900)
    ax2.set_yticks([0, 500, 1000, 1500])
    ax2.set_xlabel("hole concentration (cm$^{-3}$)")
    ax2.set_ylabel("hole μ (cm$^2$/V s)", labelpad=3)
    ax2.legend(*mat_handles(), ncol=2, frameon=False, fontsize=6.0, loc="lower left", bbox_to_anchor=(-0.04, 1.0),
               handlelength=1.8, columnspacing=0.6, labelspacing=0.2, handletextpad=0.3, borderaxespad=0.1)
    clean(ax2)
    ftext(fig, x0 + 0.95, y0 + h - 0.05, "Holes win", fontsize=7.2, va="top")
    ftext(fig, x0 + 2.62, y0 + h - 0.05, "Hole mobility: A sets most of it", fontsize=7.2, va="top")


# =========================================================================== main
def main():
    d = collect()
    structs = {m: read_poscar(vte.L13 / f"01_冻结畸变结构/{m}/lambda_1.00/POSCAR") for m in MATS}
    draw = {"a": lambda f: panel_a(f, structs), "b": lambda f: panel_b(f, d, structs),
            "c": lambda f: panel_c(f, d), "d": lambda f: panel_d(f, d), "e": lambda f: panel_e(f, d),
            "f": lambda f: panel_f(f, d)}
    FRAME[:] = [0.0, 0.0, FIG_W, FIG_H]
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    for k in "abcdef":
        draw[k](fig)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUTDIR / f"{STEM}.{ext}", dpi=300)
    plt.close(fig)
    # each panel on its own canvas, same size and layout as in the full figure
    PANELDIR.mkdir(exist_ok=True)
    names = {"a": "a_四个结构", "b": "b_八面体对比", "c": "c_价带顶COHP", "d": "d_ELF不对称",
             "e": "e_缺陷与导电类型", "f": "f_功率因子与空穴迁移率"}
    for old in PANELDIR.glob("*"):
        old.unlink()
    for k in "abcdef":
        FRAME[:] = list(BOX[k])
        fig = plt.figure(figsize=BOX[k][2:])
        draw[k](fig)
        for ext in ("png", "pdf", "svg"):
            fig.savefig(PANELDIR / f"{names[k]}.{ext}", dpi=300)
        plt.close(fig)
    (OUTDIR / "图_孤对主线_源数据.json").write_text(
        json.dumps(d, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    print("wrote", OUTDIR / f"{STEM}.png")


if __name__ == "__main__":
    main()
