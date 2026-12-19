#!/usr/bin/env python3
"""L1-2 B -> In3+ 替代的 ELF 对照 (同几何, 不弛豫)。

与 02_能量与ELF/脚本/analyze_energy_elf.py 同一 ELF 定义:
  DeltaELF = ELF(t=-1.0 A) - ELF(t=+1.0 A), 沿通过 In 的 c 轴 (长键侧为 -c, 与 B 相同);
  odd_max = max |0.5*(ELF(r0+r)-ELF(r0-r))| over 0.45 <= |r| <= 1.3 A 球壳。
ELF: ELFCAR 网格周期三次样条 (scipy map_coordinates, order=3, mode=grid-wrap)。
"""
import csv, gzip, json, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
D08 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219" / "08_In替代ELF对照"
MATS = ("Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5")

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
    d = {"E0": None, "NELECT": None, "NBANDS": None, "NKPTS": None, "E_fermi": None, "gap": None}
    for line in txt.splitlines():
        if "energy  without entropy" in line:
            d["E0"] = float(line.split("=")[1].split()[0])
        if "NELECT" in line and d["NELECT"] is None:
            d["NELECT"] = float(line.split("=")[1].split()[0])
        if "NBANDS=" in line and d["NBANDS"] is None:
            d["NBANDS"] = int(line.split("NBANDS=")[1].split()[0])
        if "NKPTS" in line and d["NKPTS"] is None:
            d["NKPTS"] = int(line.split("NKPTS")[1].split("=")[1].split()[0])
        if "E-fermi" in line:
            try: d["E_fermi"] = float(line.split("E-fermi")[1].split()[0])
            except Exception: pass
        if "fundamental gap" in line:
            try: d["gap"] = float(line.split(":")[1].split()[0])
            except Exception: pass
    return d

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

def elf_metrics(elf, r0, zhat):
    em = float(elf(r0 - 1.0*zhat)); ep = float(elf(r0 + 1.0*zhat))
    delta = em - ep
    dirs = []
    for ct in np.linspace(-1, 1, 21):
        st = np.sqrt(max(0.0, 1.0 - ct*ct))
        for ph in np.linspace(0, 2*np.pi, 16, endpoint=False):
            dirs.append([st*np.cos(ph), st*np.sin(ph), ct])
    dirs = np.array(dirs)
    best = 0.0; best_r = None
    for rr in np.arange(0.45, 1.3001, 0.05):
        odd = 0.5*(elf(r0 + rr*dirs) - elf(r0 - rr*dirs))
        if np.abs(odd).max() > abs(best):
            best = float(odd[np.argmax(np.abs(odd))]); best_r = float(rr)
    return delta, best, best_r

rows = []
for mat in MATS:
    for lam in ("0.00", "1.00"):
        d = D08 / mat / f"lambda_{lam}"
        lat, species, counts, coords = read_poscar(d / "POSCAR")
        oc = read_outcar(d / "OUTCAR.gz")
        elat, esp, ec, arr = read_elf(d / "ELFCAR.gz")
        elf = ELF(elat, arr)
        sl = {}; i = 0
        for s, c in zip(species, counts):
            sl[s] = list(range(i, i+c)); i += c
        ino = sl["In"]
        ii = [k for k in ino if coords[k, 2] < 0.5][0]
        r0 = coords[ii] @ lat
        dEL, odd, oddr = elf_metrics(elf, r0, np.array([0.0, 0.0, 1.0]))
        rows.append(dict([("material", mat), ("lambda_", lam), ("site", "In"),
                         ("DeltaELF_In", round(dEL, 4)), ("odd_max_In_0.45_1.3", round(odd, 4)),
                         ("odd_max_In_at_r", oddr),
                         ("E0_eV", oc["E0"]), ("NELECT", oc["NELECT"]), ("NBANDS", oc["NBANDS"]),
                         ("NKPTS", oc["NKPTS"]), ("E_fermi", oc["E_fermi"]), ("gap", oc["gap"])]))
with open(D08 / "In替代ELF.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
json.dump(rows, open(D08 / "In替代ELF.json", "w"), ensure_ascii=False, indent=2)
for r in rows:
    print(r)