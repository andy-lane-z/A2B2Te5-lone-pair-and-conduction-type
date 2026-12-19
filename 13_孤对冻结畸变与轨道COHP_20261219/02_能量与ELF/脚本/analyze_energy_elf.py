#!/usr/bin/env python3
'''后处理 02 能量与 ELF: 能量差 E(lambda)-E(1) (meV/B), B 原子 z 向受力, ELF 不对称.

输入: <02_dir>/<mat>/lambda_*/OUTCAR.gz, ELFCAR.gz (VASP 6.4.3 PBE-D3 单点).
输出: 结果.json, 能量与ELF.csv, 图_ELF奇部_Sn2Bi2Te5.png

定义 (与任务一致):
  DeltaELF = ELF(t=-1.0 A) - ELF(t=+1.0 A), 沿通过 B (或 A) 的 c 轴; B 的长键侧为 -c (朝 Te2).
  odd_max = max |0.5*(ELF(r0+r) - ELF(r0-r))| over 0.45 <= |r| <= 1.3 A (3D 球壳).
  ELF: ELFCAR 网格上的周期三次样条 (scipy map_coordinates, order=3, mode='grid-wrap').
'''
import csv, gzip, json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
D02 = HERE.parent
MATS = ('Sn2Sb2Te5', 'Sn2Bi2Te5', 'Pb2Sb2Te5', 'Pb2Bi2Te5')
LAMBDAS = ('0.00', '0.25', '0.50', '0.75', '1.00', '1.25')


def read_poscar(path):
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    species = lines[5].split(); counts = [int(x) for x in lines[6].split()]
    n = sum(counts)
    coords = np.array([[float(x) for x in lines[8+i].split()[:3]] for i in range(n)])
    return lat, species, counts, coords


def read_outcar(path):
    with gzip.open(path, 'rt') as fh:
        txt = fh.read()
    e0 = None; e_entropy = None; nbands = None; nelect = None; nkpts = None
    for line in txt.splitlines():
        if 'energy  without entropy' in line:
            e0 = float(line.split('=')[1].split()[0])
        if 'NBANDS=' in line and nbands is None:
            nbands = int(line.split('NBANDS=')[1].split()[0])
        if 'NELECT' in line and nelect is None:
            nelect = float(line.split('=')[1].split()[0])
        if 'NKPTS' in line and nkpts is None:
            nkpts = int(line.split('NKPTS')[1].split('=')[1].split()[0])
    # last TOTAL-FORCE block
    forces = None
    idx = txt.rfind('TOTAL-FORCE (eV/Angst)')
    if idx >= 0:
        block = txt[idx:].splitlines()[2:]
        rows = []
        for l in block:
            parts = l.split()
            if len(parts) != 6:
                break
            rows.append([float(x) for x in parts])
        forces = np.array(rows)
    free_toten = None
    for line in txt.splitlines():
        if 'free  energy   TOTEN' in line:
            free_toten = float(line.split('=')[1].split()[0])
    return {'E0': e0, 'free_TOTEN': free_toten, 'NBANDS': nbands, 'NELECT': nelect,
            'NKPTS': nkpts, 'forces': forces}


def read_elf(path):
    with gzip.open(path, 'rt') as fh:
        lines = fh.read().splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    species = lines[5].split(); counts = [int(x) for x in lines[6].split()]
    n = sum(counts)
    idx = 8 + n
    while idx < len(lines) and not lines[idx].strip():
        idx += 1
    nx, ny, nz = [int(x) for x in lines[idx].split()[:3]]
    toks = ' '.join(lines[idx+1:]).split()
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
        out = map_coordinates(self.arr, grid, order=3, mode='grid-wrap')
        return out[0] if np.ndim(r) == 1 else out


def elf_metrics(elf, lat, r0, zhat):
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


def main():
    rows = []; result = {}
    for mat in MATS:
        result[mat] = {}
        for lam in LAMBDAS:
            d = D02 / mat / f'lambda_{lam}'
            lat, species, counts, coords = read_poscar(d / 'POSCAR')
            oc = read_outcar(d / 'OUTCAR.gz')
            elat, esp, ec, arr = read_elf(d / 'ELFCAR.gz')
            elf = ELF(elat, arr)
            sl = {}; i = 0
            for s, c in zip(species, counts):
                sl[s] = list(range(i, i+c)); i += c
            b = sl[species[0]]; a = sl[species[2]]
            cz = lat[2, 2]
            zhat = np.array([0.0, 0.0, 1.0])
            # B: use the atom with z < 0.5 (long-bond side is -c); A: the one with z < 0.5
            bi = [i for i in b if coords[i, 2] < 0.5][0]
            ai = [i for i in a if coords[i, 2] < 0.5][0]
            rB = coords[bi] @ lat; rA = coords[ai] @ lat
            dB, oddB, oddrB = elf_metrics(elf, lat, rB, zhat)
            dA, oddA, oddrA = elf_metrics(elf, lat, rA, zhat)
            fz = [float(oc['forces'][i, 5]) for i in b] if oc['forces'] is not None else []
            fzb = float(oc['forces'][bi, 5]) if oc['forces'] is not None else float('nan')
            res = {'lambda': float(lam), 'E0_eV': oc['E0'], 'NBANDS': oc['NBANDS'], 'NELECT': oc['NELECT'],
                   'NKPTS': oc['NKPTS'], 'z_B_frac': float(coords[bi, 2]), 'z_A_frac': float(coords[ai, 2]),
                   'Fz_B_eV_per_A': fz, 'Fz_B_atom1_eV_per_A': fzb,
                   'DeltaELF_B': dB, 'DeltaELF_A': dA,
                   'odd_max_B_shell_0.45_1.3': oddB, 'odd_max_B_at_r': oddrB,
                   'odd_max_A_shell_0.45_1.3': oddA, 'odd_max_A_at_r': oddrA}
            result[mat][lam] = res
    # energy differences per B atom (2 B per cell)
    for mat in MATS:
        e1 = result[mat]['1.00']['E0_eV']
        for lam in LAMBDAS:
            res = result[mat][lam]
            res['E_minus_E1_meV_per_B'] = (res['E0_eV'] - e1) / 2.0 * 1000.0
    out = {'materials': result,
           'definitions': {'DeltaELF': 'ELF(t=-1.0 A) - ELF(t=+1.0 A) along c through the atom (B long-bond side = -c)',
                           'odd_max': 'max |0.5*(ELF(r0+r)-ELF(r0-r))| for 0.45 <= |r| <= 1.3 A, 3D shell',
                           'E_minus_E1': '(E(lambda)-E(1))/2 (2 B per cell), meV per B'}}
    (D02 / '结果.json').write_text(json.dumps(out, indent=1, ensure_ascii=False) + '\n')

    cols = ['material', 'lambda', 'E0_eV', 'E_minus_E1_meV_per_B', 'Fz_B_atom1_eV_per_A', 'Fz_B_all_eV_per_A',
            'DeltaELF_B', 'DeltaELF_A', 'odd_max_B_0.45_1.3A', 'odd_max_A_0.45_1.3A']
    with open(D02 / '能量与ELF.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for mat in MATS:
            for lam in LAMBDAS:
                r = result[mat][lam]
                w.writerow([mat, lam, f"{r['E0_eV']:.6f}", f"{r['E_minus_E1_meV_per_B']:+.3f}",
                            f"{r['Fz_B_atom1_eV_per_A']:+.4f}",
                            ';'.join(f'{x:+.4f}' for x in r['Fz_B_eV_per_A']),
                            f"{r['DeltaELF_B']:+.4f}", f"{r['DeltaELF_A']:+.4f}",
                            f"{r['odd_max_B_shell_0.45_1.3']:+.4f}", f"{r['odd_max_A_shell_0.45_1.3']:+.4f}"])
    print('wrote 结果.json, 能量与ELF.csv')
    print('mat        lam   dE(meV/B)  Fz_B1(eV/A)  dELF_B   dELF_A   odd_B    odd_A')
    for mat in MATS:
        for lam in LAMBDAS:
            r = result[mat][lam]
            print(f"{mat:10s} {lam}  {r['E_minus_E1_meV_per_B']:+9.3f}  {r['Fz_B_atom1_eV_per_A']:+11.4f}  "
                  f"{r['DeltaELF_B']:+.4f}  {r['DeltaELF_A']:+.4f}  {r['odd_max_B_shell_0.45_1.3']:+.4f}  {r['odd_max_A_shell_0.45_1.3']:+.4f}")


if __name__ == '__main__':
    main()
