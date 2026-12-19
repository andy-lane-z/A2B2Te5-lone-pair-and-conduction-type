#!/usr/bin/env python3
"""L1-1 A 位冻结扫描: 两个 A 原子沿 c 反向对称移动 dz = -0.15...0.15 A (保持 P-3m1)。

拟合 E(dz) = 0.5*k_A*dz^2 + c3*dz^3 + c4*dz^4 (每胞 2 个 A);
报 k_A (eV/A^2), c4 (eV/A^4), Fz(A), 300 K 热振幅 sqrt(kBT/k_A);
并记录 DeltaELF(A) 随 dz 的斜率 (ELF 定义同 02: ELF(-1A)-ELF(+1A) 沿 c)。
"""
import csv, gzip, json, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
D07 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "07_A位冻结扫描"
MATS = ("Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5")
TAGS = ["dz_m015", "dz_m010", "dz_m005", "dz_p000", "dz_p005", "dz_p010", "dz_p015"]
DZ = np.array([-0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.15])
KB = 0.025852

def read_poscar(path):
    L = Path(path).read_text().splitlines()
    scale = float(L[1].split()[0])
    lat = np.array([[float(x) for x in L[2+i].split()[:3]] for i in range(3)]) * scale
    species = L[5].split(); counts = [int(x) for x in L[6].split()]
    n = sum(counts)
    coords = np.array([[float(x) for x in L[8+i].split()[:3]] for i in range(n)])
    return lat, species, counts, coords

def read_outcar(path):
    with gzip.open(path, "rt") as fh:
        txt = fh.read()
    e0 = None; forces = None
    for line in txt.splitlines():
        if "energy  without entropy" in line:
            e0 = float(line.split("=")[1].split()[0])
    idx = txt.rfind("TOTAL-FORCE (eV/Angst)")
    if idx >= 0:
        block = txt[idx:].splitlines()[2:]
        rows = []
        for l in block:
            parts = l.split()
            if len(parts) != 6: break
            rows.append([float(x) for x in parts])
        forces = np.array(rows)
    return e0, forces

def read_elf(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    species = lines[5].split(); counts = [int(x) for x in lines[6].split()]
    n = sum(counts)
    idx = 8 + n
    while idx < len(lines) and not lines[idx].strip(): idx += 1
    nx, ny, nz = [int(x) for x in lines[idx].split()[:3]]
    toks = " ".join(lines[idx+1:]).split()
    vals = np.array(toks[:nx*ny*nz], dtype=float)
    arr = vals.reshape(nz, ny, nx).transpose(2, 1, 0)
    return lat, species, counts, arr

class ELF:
    def __init__(self, lat, arr):
        self.lat = lat; self.arr = arr; self.inv = np.linalg.inv(lat)
        self.shape = np.array(arr.shape, float)
    def __call__(self, r):
        rs = np.atleast_2d(np.asarray(r, float))
        f = (rs @ self.inv) % 1.0
        grid = np.vstack([f[:, 0]*self.shape[0], f[:, 1]*self.shape[1], f[:, 2]*self.shape[2]])
        out = map_coordinates(self.arr, grid, order=3, mode="grid-wrap")
        return out[0] if np.ndim(r) == 1 else out

rows = []
for mat in MATS:
    E = []; Fz_low = []; Fz_high = []; delf = []; oddA = []
    for tag, dz in zip(TAGS, DZ):
        d = D07 / mat / tag
        lat, species, counts, coords = read_poscar(d / "POSCAR")
        e0, forces = read_outcar(d / "OUTCAR.gz")
        sl = {}; i = 0
        for s, c in zip(species, counts):
            sl[s] = list(range(i, i+c)); i += c
        A = species[2]
        ia = sl[A]
        lo = [k for k in ia if coords[k, 2] < 0.5][0]
        hi = [k for k in ia if coords[k, 2] > 0.5][0]
        E.append(e0)
        Fz_low.append(float(forces[lo, 5]))
        Fz_high.append(float(forces[hi, 5]))
        elat, esp, ec, arr = read_elf(d / "ELFCAR.gz")
        elf = ELF(elat, arr)
        r0 = coords[lo] @ lat
        zhat = np.array([0.0, 0.0, 1.0])
        em = float(elf(r0 - 1.0*zhat)); ep = float(elf(r0 + 1.0*zhat))
        delf.append(em - ep)
        dirs = []
        for ct in np.linspace(-1, 1, 21):
            st = np.sqrt(max(0.0, 1.0 - ct*ct))
            for ph in np.linspace(0, 2*np.pi, 16, endpoint=False):
                dirs.append([st*np.cos(ph), st*np.sin(ph), ct])
        dirs = np.array(dirs)
        best = 0.0
        for rr in np.arange(0.45, 1.3001, 0.05):
            o = 0.5*(elf(r0 + rr*dirs) - elf(r0 - rr*dirs))
            if np.abs(o).max() > abs(best): best = float(o[np.argmax(np.abs(o))])
        oddA.append(best)
    E = np.array(E); Fz_low = np.array(Fz_low); Fz_high = np.array(Fz_high)
    delf = np.array(delf)
    # fit E(dz) = c2 dz^2 + c3 dz^3 + c4 dz^4  (E(0)=0 参考; c2 = k/2)
    A = np.vstack([DZ**2, DZ**3, DZ**4]).T
    coef, *_ = np.linalg.lstsq(A, E - E[3], rcond=None)
    c2, c3, c4 = coef
    k = 2*c2
    pred = A @ coef
    rms = float(np.sqrt(np.mean((pred - (E - E[3]))**2)))
    rows.append(dict(material=mat, k_A_eV_per_A2=round(float(k), 3), c3_eV_per_A3=round(float(c3), 3),
                     c4_eV_per_A4=round(float(c4), 3), fit_rms_eV=round(rms, 6),
                     E_range_meV_per_cell=round(float((E.max()-E.min())*1000), 2),
                     Fz_A_low_at_dz0=round(float(Fz_low[3]), 4),
                     Fz_A_high_at_dz0=round(float(Fz_high[3]), 4),
                     Fz_A_low_at_m015=round(float(Fz_low[0]), 4),
                     Fz_A_low_at_p015=round(float(Fz_low[6]), 4),
                     thermal_rms_300K_A=round(float(np.sqrt(KB/max(abs(k), 1e-9))), 4),
                     DeltaELF_A_at_dz0=round(float(delf[3]), 4),
                     DeltaELF_A_slope_per_A=round(float((delf[6]-delf[0])/0.30), 4),
                     odd_max_A_at_dz0=round(float(oddA[3]), 4),
                     E_at_dz_m015_meV_per_cell=round(float((E[0]-E[3])*1000), 3),
                     E_at_dz_p015_meV_per_cell=round(float((E[6]-E[3])*1000), 3)))
    for tag, dz, e, fl, fh, de, od in zip(TAGS, DZ, E, Fz_low, Fz_high, delf, oddA):
        pass

with open(D07 / "结果.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
json.dump(rows, open(D07 / "结果.json", "w"), ensure_ascii=False, indent=2)
for r in rows:
    print(r)