#!/usr/bin/env python3
"""L3-3: 对比旧 03（ISMEAR=-5、无 IVDW）与新统一设置（ISMEAR=0、IVDW=12）的 Pb2Bi2Te5 -pCOHP 曲线。
输出: 图_pCOHP对比.png + 尖峰指标 (曲线粗糙度).
"""
import gzip, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
D = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "13_Pb2Bi2Te5_LOBSTER统一设置"
OLD = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "03_轨道分解COHP" / "Pb2Bi2Te5" / "lambda_1.00" / "COHPCAR.lobster.gz"
NEW = D / "lobster_03设置" / "COHPCAR.lobster.gz"

def read(path):
    lines = gzip.open(path, "rt").read().splitlines()
    ncohp, _, ne = (int(x) for x in lines[1].split()[:3])
    Ef = float(lines[1].split()[5])
    data = np.array([list(map(float, l.split())) for l in lines[2 + ncohp:2 + ncohp + ne]])
    E = data[:, 0]
    avg = data[:, 1]          # channel 0 = Average pCOHP
    integ = data[:, 2]        # channel 0 integrated
    return E, avg, integ, Ef

Eo, ao, io, Efo = read(OLD)
En, an, inew, Efn = read(NEW)
old_res = json.load(open(ROOT / "13_孤对冻结畸变与轨道COHP_20261219/03_轨道分解COHP/结果.json"))["Pb2Bi2Te5"]
new_res = json.load(open(D / "结果.json"))["Pb2Bi2Te5"]
vbm_old = old_res["VBM_minus_EF_eV"]; vbm_new = new_res["VBM_minus_EF_eV"]

def rough(E, y, a, b):
    m = (E >= a) & (E <= b)
    y2 = y[m]
    d2 = np.abs(np.diff(y2, 2))
    return float(np.mean(d2)), float(np.max(d2))
ro = rough(Eo, ao, vbm_old - 1.0, 0.0)
rn = rough(En, an, vbm_new - 1.0, 0.0)
print("旧 03:  mean|d2| %.5f  max|d2| %.5f  (窗口 [VBM-1, EF], VBM-EF=%.4f)" % (ro[0], ro[1], vbm_old))
print("新 13:  mean|d2| %.5f  max|d2| %.5f  (窗口 [VBM-1, EF], VBM-EF=%.4f)" % (rn[0], rn[1], vbm_new))
print("粗糙度比 (新/旧): mean %.3f  max %.3f" % (rn[0]/ro[0], rn[1]/ro[1]))

fig, ax = plt.subplots(figsize=(6, 3.2))
ax.plot(Eo, -ao, lw=0.9, label="03 original (ISMEAR=-5, no IVDW)")
ax.plot(En, -an, lw=0.9, label="unified (ISMEAR=0, IVDW=12)")
ax.axhline(0, c="k", lw=0.5)
ax.axvline(0, c="grey", ls="--", lw=0.7)
ax.axvline(vbm_old, c="C0", ls=":", lw=0.7); ax.axvline(vbm_new, c="C1", ls=":", lw=0.7)
ax.set_xlim(-2.0, 1.0); ax.set_xlabel("E - E_F (eV)"); ax.set_ylabel("-pCOHP (Average)")
ax.legend(fontsize=7); ax.set_title("Pb2Bi2Te5: old 03 vs unified settings")
fig.tight_layout(); fig.savefig(D / "图_pCOHP对比.png", dpi=200); plt.close(fig)
json.dump({"old_mean_abs_d2": ro[0], "old_max_abs_d2": ro[1], "new_mean_abs_d2": rn[0], "new_max_abs_d2": rn[1],
           "ratio_mean": rn[0]/ro[0], "ratio_max": rn[1]/ro[1],
           "VBM_minus_EF_old": vbm_old, "VBM_minus_EF_new": vbm_new,
           "E_F_old": Efo, "E_F_new": Efn}, open(D / "尖峰指标.json", "w"), indent=1)
print("wrote 图_pCOHP对比.png, 尖峰指标.json")