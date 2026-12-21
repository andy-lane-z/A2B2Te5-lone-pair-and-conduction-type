#!/usr/bin/env python3
"""Experimental transport vs calculation for the four A2B2Te5 samples (2026-12-21).

Reads only files in the repository:
  14_.../实验对照_20261221/原始/实验热导率.xlsx            total kappa(T); authoritative (user, 2026-12-21)
  14_.../实验对照_20261221/原始/输运_S_sigma_kappa_ZT.png   S, sigma, kappa, ZT figure (digitised here)
  A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step8.1_boltztrap/boltztrap_crta.json
  03_缺陷形成能与PN型数据/<m>.zip                          defect ranking per chemical-potential vertex

Hall and EDS numbers are transcribed by hand from the screenshots in 原始/ (constants below).

Writes into 14_.../实验对照_20261221/:
  输运_数字化.csv, κL_拆分.csv, Hall_四个面板.csv, EDS_成分.csv, 与计算对照.csv, 实验对照.json

Usage:  python 14_论点证据链与本地补算清单_20261219/脚本/exp_transport.py [repo_root]
Needs:  numpy, scipy, pillow, openpyxl
"""
import csv, io, json, math, sys, zipfile
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
HERE = ROOT / "14_论点证据链与本地补算清单_20261219"
EXP = HERE / "实验对照_20261221"
RAW = EXP / "原始"

LABEL = {"PbBi": "Pb2Bi2Te5", "PbSb": "Pb2Sb2Te5", "SnBi": "Sn2Bi2Te5", "SnSb": "Sn2Sb2Te5"}
ORDER = ["SnSb", "SnBi", "PbSb", "PbBi"]          # repo order: Sn2Sb2Te5 / Sn2Bi2Te5 / Pb2Sb2Te5 / Pb2Bi2Te5

# Phase verdict from exp_xrd.py (see README of 实验对照_20261221)
PHASE = {"PbBi": "nonuple (as calculated)", "SnBi": "nonuple (as calculated)",
         "PbSb": "two-phase: rock-salt a~6.42 A + Sb2Te3-type", "SnSb": "closer to septuple SnSb2Te4; not confirmed"}

# ---------------------------------------------------------------- Hall (transcribed from 原始/Hall_四个样品.png)
# Panel positions as in the screenshot. Only the two top panels can be assigned from carrier sign and
# resistivity; the two bottom ones are the Sb samples but match neither sigma in the transport figure.
HALL = [
    dict(panel="top-left",     sample="Pb2Bi2Te5", basis="n-type; only n-type sample (S<0)",
         type="N", mu_m2Vs=5.00e-3, n_m3=8.11e25, RH_m3C=7.69e-8, rho_Ohm_m=1.54e-5, phase_deg=179.8),
    dict(panel="top-right",    sample="Sn2Bi2Te5", basis="rho matches sigma(300 K)=24.2e4 S/m",
         type="P", mu_m2Vs=1.45e-3, n_m3=1.04e27, RH_m3C=5.99e-9, rho_Ohm_m=4.14e-6, phase_deg=21.0),
    dict(panel="bottom-left",  sample="Sb sample, unassigned", basis="sigma matches neither Sb sample",
         type="P", mu_m2Vs=1.39e-3, n_m3=9.07e26, RH_m3C=6.88e-9, rho_Ohm_m=4.95e-6, phase_deg=-3.0),
    dict(panel="bottom-right", sample="Sb sample, unassigned", basis="sigma matches neither Sb sample",
         type="P", mu_m2Vs=4.92e-4, n_m3=1.72e27, RH_m3C=3.62e-9, rho_Ohm_m=7.36e-6, phase_deg=3.4),
]
# ---------------------------------------------------------------- EDS (transcribed from 原始/EDS_面扫与成分.webp), at.%
EDS = {"Pb2Bi2Te5": {"Pb": 22.80, "Bi": 22.21, "Te": 55.00},
       "Pb2Sb2Te5": {"Pb": 20.55, "Sb": 21.42, "Te": 58.03},
       "Sn2Bi2Te5": {"Sn": 22.50, "Bi": 22.50, "Te": 55.00},
       "Sn2Sb2Te5": {"Sn": 21.80, "Sb": 22.40, "Te": 55.80}}


def read_xlsx():
    import openpyxl
    ws = openpyxl.load_workbook(RAW / "实验热导率.xlsx", data_only=True).worksheets[0]
    rows = [r for r in ws.iter_rows(values_only=True) if any(v is not None for v in r)]
    out = {}
    for j in range(0, len(rows[0]), 3):
        name = rows[0][j + 2]                     # 'PbBiTe', 'PbSbTe', ...
        key = name.replace("Te", "")
        out[key] = dict(T=[float(r[j]) for r in rows], k=[float(r[j + 1]) for r in rows])
    return out


def digitise():
    """Marker centroids of the 2x2 transport figure -> values, calibrated on the axis ticks."""
    src = Image.open(RAW / "输运_S_sigma_kappa_ZT.png").convert("RGBA")
    bg = Image.new("RGBA", src.size, (255, 255, 255, 255)); bg.alpha_composite(src)
    im = np.array(bg.convert("RGB")).astype(int)
    H, W, _ = im.shape
    panels = {"S": (0, 0, W // 2, H // 2), "sigma": (W // 2, 0, W, H // 2),
              "kappa": (0, H // 2, W // 2, H), "ZT": (W // 2, H // 2, W, H)}
    ticks = {"S": [50, 0, -50, -100, -150], "sigma": [35, 30, 25, 20, 15, 10, 5],
             "kappa": [3.5, 3.0, 2.5, 2.0, 1.5, 1.0], "ZT": [0.5, 0.4, 0.3, 0.2, 0.1, 0.0]}
    xt = [300, 350, 400, 450, 500, 550, 600, 650]
    cols = {"SnBi": (26, 111, 223), "SnSb": (55, 173, 107), "PbSb": (177, 119, 222)}
    gray = im.sum(2)
    res = {}
    for name, (x0, y0, x1, y1) in panels.items():
        sub = im[y0:y1, x0:x1]; d = gray[y0:y1, x0:x1] < 330
        ax = 30 + int(d[:, 30:100].sum(0).argmax())                 # y axis column
        ay = 100 + int(d[100:].sum(1).argmax())                      # x axis row
        def centres(v):
            g = []
            for t in v:
                if g and t - g[-1][-1] <= 1: g[-1].append(t)
                else: g.append([t])
            return [float(np.mean(x)) for x in g]
        yt = centres([r for r in range(d.shape[0]) if d[r, ax - 3] or d[r, ax - 4]])
        xpix = centres([c for c in range(d.shape[1]) if d[ay + 3, c] or d[ay + 4, c]])
        assert len(yt) == len(ticks[name]) and len(xpix) == len(xt), (name, yt, xpix)
        ya, yb = np.polyfit(yt, ticks[name], 1); xa, xb = np.polyfit(xpix, xt, 1)
        masks = {s: np.abs(sub - np.array(c)).sum(2) < 60 for s, c in cols.items()}
        masks["PbBi"] = ((np.abs(sub[:, :, 0] - sub[:, :, 1]) < 12) & (np.abs(sub[:, :, 1] - sub[:, :, 2]) < 12)
                         & (sub[:, :, 0] > 30) & (sub[:, :, 0] < 130))
        for s, m in masks.items():
            m2 = ndimage.binary_opening(m, structure=np.ones((3, 3)))
            lab, n = ndimage.label(m2)
            pts = [(xa * x + xb, ya * y + yb) for y, x in ndimage.center_of_mass(m2, lab, range(1, n + 1))]
            pts = sorted(p for p in pts if 280 < p[0] < 640)         # drop legend markers
            res.setdefault(s, {})[name] = pts
    return res


def lorenz_spb(S_uVK):
    """Kim et al., APL Mater. 3, 041506 (2015): L = 1.5 + exp(-|S|/116), in 1e-8 W Ohm K^-2."""
    return (1.5 + math.exp(-abs(S_uVK) / 116.0)) * 1e-8


def bt2_at(mat, n_cm3, T_index=0):
    """BoltzTraP2 CRTA (SOC dense grid) S and Lorenz number at a given carrier density, 300 K."""
    d = json.load(open(ROOT / f"A2B2Te5_SOC_dense/materials/{mat}/ke-dft-cpu/result/step8.1_boltztrap/boltztrap_crta.json"))
    c = np.array(d["carrier_conc_cm-3"][T_index]); S = np.array(d["seebeck_V_per_K"][T_index]) * 1e6
    L = np.array(d["lorenz_WOhm_per_K2"][T_index])
    sel = np.sign(c) == np.sign(n_cm3)
    cc, SS, LL = np.abs(c[sel]), S[sel], L[sel]
    o = np.argsort(cc)
    x = math.log(abs(n_cm3))
    return float(np.interp(x, np.log(cc[o]), SS[o])), float(np.interp(x, np.log(cc[o]), LL[o]))


def defect_types(mat):
    z = zipfile.ZipFile(ROOT / f"03_缺陷形成能与PN型数据/{mat}.zip")
    name = [i for i in z.infolist() if i.filename.endswith(".csv")][0]
    rows = list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8-sig"))))
    out = []
    for r in rows:
        if r["rank"] == "1":
            n, p = float(r["n_cm3"]), float(r["p_cm3"])
            out.append(dict(vertex=int(r["vertex"]), lowest=r["defect"], type="p" if p > n else "n",
                            n_cm3=n, p_cm3=p))
    return out


def main():
    kx = read_xlsx(); dig = digitise()
    T = np.array(kx["PbBi"]["T"])
    # ------------------------------------------------------------ digitised table
    rows_dig, rows_kl, summary = [], [], {}
    for s in ORDER:
        Tl = kx[s]["T"]
        def get(q):
            """Assign each digitised marker to the nearest measured temperature; None where hidden."""
            out = [None] * 8
            for x, y in dig[s][q]:
                i = int(np.argmin([abs(x - t) for t in Tl]))
                if abs(x - Tl[i]) < 20: out[i] = y
            return out
        S, sg, kp, zt = get("S"), [v * 1e4 for v in get("sigma")], get("kappa"), get("ZT")
        assert None not in S and None not in sg, (s, S, sg)
        kt = kx[s]["k"]
        for i in range(8):
            rows_dig.append(dict(sample=LABEL[s], T_K=round(kx[s]["T"][i], 2), S_uV_K=round(S[i], 1),
                                 sigma_S_m=round(sg[i], -2), kappa_xlsx=kt[i],
                                 kappa_plot="" if kp[i] is None else round(kp[i], 3),
                                 ZT_plot="" if zt[i] is None else round(zt[i], 4)))
            L = lorenz_spb(S[i]); ke = L * sg[i] * kx[s]["T"][i]
            rows_kl.append(dict(sample=LABEL[s], T_K=round(kx[s]["T"][i], 2), S_uV_K=round(S[i], 1),
                                sigma_S_m=round(sg[i], -2), L_SPB_1e8=round(L * 1e8, 3), kappa_tot=kt[i],
                                kappa_e=round(ke, 3), kappa_L=round(kt[i] - ke, 3),
                                kappa_L_if_plot="" if kp[i] is None else round(kp[i] - ke, 3)))
        kl = np.array([r["kappa_L"] for r in rows_kl if r["sample"] == LABEL[s]])
        Ts = np.array(kx[s]["T"])
        expo = -np.polyfit(np.log(Ts[:5]), np.log(np.clip(kl[:5], 1e-3, None)), 1)[0]
        ke0 = lorenz_spb(S[0]) * sg[0] * Ts[0]
        summary[s] = dict(kappa_tot_300=kt[0], kappa_e_300_SPB=round(ke0, 3),
                          kappa_L_300_SPB=round(kt[0] - ke0, 3), kappa_L_T_exponent_298_473=round(float(expo), 2),
                          kappa_e_share_300=round(ke0 / kt[0], 2), S_300=round(S[0], 1), sigma_300=round(sg[0], -2))
    # ------------------------------------------------------------ comparison with calculation (Bi pair has Hall assigned)
    hall_by = {h["sample"]: h for h in HALL if not h["sample"].startswith("Sb")}
    rows_cmp = []
    for s in ORDER:
        mat = LABEL[s]; dt = defect_types(mat)
        ntype = [v["vertex"] for v in dt if v["type"] == "n"]
        row = dict(sample=mat, phase=PHASE[s], exp_type=("n" if summary[s]["S_300"] < 0 else "p"),
                   calc_vertices_p=sum(v["type"] == "p" for v in dt), calc_vertices_n=len(ntype),
                   calc_n_vertex=";".join(map(str, ntype)),
                   calc_max_carrier_cm3=f"{max(max(v['n_cm3'], v['p_cm3']) for v in dt):.2e}")
        h = hall_by.get(mat)
        if h:
            n = h["n_m3"] * 1e-6 * (-1 if h["type"] == "N" else 1)
            S_bt2, L_bt2 = bt2_at(mat, n)
            ke = L_bt2 * summary[s]["sigma_300"] * T[0]
            row.update(hall_n_cm3=f"{n:.2e}", S_exp_300=summary[s]["S_300"], S_BT2_at_hall_n=round(S_bt2, 1),
                       L_BT2_1e8=round(L_bt2 * 1e8, 2), kappa_L_300_BT2L=round(summary[s]["kappa_tot_300"] - ke, 3),
                       kappa_L_300_SPB=summary[s]["kappa_L_300_SPB"])
            summary[s].update(hall_n_cm3=n, S_BT2_at_hall_n=round(S_bt2, 1), L_BT2=round(L_bt2 * 1e8, 2),
                              kappa_L_300_BT2L=round(summary[s]["kappa_tot_300"] - ke, 3))
        rows_cmp.append(row)
    # ------------------------------------------------------------ PbSb plotted kappa check
    pbsb = [r for r in rows_kl if r["sample"] == "Pb2Sb2Te5"]
    summary["PbSb_plot_check"] = dict(
        note=("user 2026-12-21: the xlsx kappa is authoritative. The plotted kappa (~1.1 W/mK) would give a negative "
              "kappa_L; the ZT panel was computed with it, so the plotted Pb2Sb2Te5 ZT is ~2.5x too high"),
        kappa_L_if_plot=[r["kappa_L_if_plot"] for r in pbsb])
    # ------------------------------------------------------------ write
    def wcsv(name, rows):
        with open(EXP / name, "w", newline="", encoding="utf-8-sig") as f:
            keys = list(dict.fromkeys(k for r in rows for k in r))
            w = csv.DictWriter(f, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows)
    wcsv("输运_数字化.csv", rows_dig); wcsv("κL_拆分.csv", rows_kl); wcsv("与计算对照.csv", rows_cmp)
    hall_rows = [dict(h, n_cm3=f"{h['n_m3'] * 1e-6:.3g}", mu_cm2Vs=round(h["mu_m2Vs"] * 1e4, 2),
                      sigma_S_m=round(1 / h["rho_Ohm_m"], -2)) for h in HALL]
    wcsv("Hall_四个面板.csv", hall_rows)
    eds_rows = []
    for m, c in EDS.items():
        a = "Pb" if "Pb" in c else "Sn"; b = "Bi" if "Bi" in c else "Sb"
        eds_rows.append(dict(sample=m, A=a, A_at=c[a], B=b, B_at=c[b], Te_at=c["Te"],
                             A_per_Te5=round(5 * c[a] / c["Te"], 2), B_per_Te5=round(5 * c[b] / c["Te"], 2),
                             note="Pb M/Bi M and Sn/Sb/Te L lines overlap; +-1 at.% not resolvable"))
    wcsv("EDS_成分.csv", eds_rows)
    json.dump(dict(summary={LABEL.get(k, k): v for k, v in summary.items()}, comparison=rows_cmp,
                   lorenz="SPB: Kim et al. APL Mater. 3, 041506 (2015); BT2: CRTA dense grid at the Hall density, 300 K"),
              open(EXP / "实验对照.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    # ------------------------------------------------------------ print
    print("sample      kappa_tot  kappa_e  kappa_L(SPB)  kappa_L(BT2 L)  T-exp  share_e")
    for s in ORDER:
        v = summary[s]
        print(f"{LABEL[s]:10s} {v['kappa_tot_300']:8.2f} {v['kappa_e_300_SPB']:8.2f} {v['kappa_L_300_SPB']:10.2f}"
              f" {v.get('kappa_L_300_BT2L', float('nan')):12.2f} {v['kappa_L_T_exponent_298_473']:8.2f} {v['kappa_e_share_300']:6.2f}")
    for r in rows_cmp:
        print(r)
    print("PbSb kappa_L if plotted kappa were right:", summary["PbSb_plot_check"]["kappa_L_if_plot"])


if __name__ == "__main__":
    main()
