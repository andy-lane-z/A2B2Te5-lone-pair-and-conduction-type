#!/usr/bin/env python3
'''Sn2Bi2Te5 中 Bi、Sn 在 (11-20) 截面的 ELF 奇部 1/2[ELF(r)-ELF(-r)], lambda=0 与 1 并排.

截面: 过原子中心、包含 c 轴与面内 [1-100] 方向 (即 (11-20) 面). r = r0 + s*e + t*zhat.
奇部按反演中心 r0: 1/2[ELF(r) - ELF(2*r0 - r)].
'''
import gzip, json, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
D02 = HERE.parent


def read_poscar(path):
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    species = lines[5].split(); counts = [int(x) for x in lines[6].split()]
    n = sum(counts)
    coords = np.array([[float(x) for x in lines[8+i].split()[:3]] for i in range(n)])
    return lat, species, counts, coords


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


def elf_eval(lat, arr, pts):
    inv = np.linalg.inv(lat)
    f = (pts @ inv) % 1.0
    grid = np.vstack([f[:, 0]*arr.shape[0], f[:, 1]*arr.shape[1], f[:, 2]*arr.shape[2]])
    return map_coordinates(arr, grid, order=3, mode='grid-wrap')


def plane_odd(mat, lam, atom_idx, s_lim=1.5, t_lim=1.5, n=121):
    d = D02 / mat / f'lambda_{lam}'
    lat, species, counts, coords = read_poscar(d / 'POSCAR')
    elat, _, _, arr = read_elf(d / 'ELFCAR.gz')
    r0 = coords[atom_idx] @ lat
    e = lat[0] - lat[1]
    e = e / np.linalg.norm(e)
    zhat = np.array([0.0, 0.0, 1.0])
    ss = np.linspace(-s_lim, s_lim, n); ts = np.linspace(-t_lim, t_lim, n)
    S, T = np.meshgrid(ss, ts)
    pts = r0[None, :] + S.reshape(-1, 1)*e[None, :] + T.reshape(-1, 1)*zhat[None, :]
    mirror = 2*r0[None, :] - pts
    odd = 0.5*(elf_eval(lat, arr, pts) - elf_eval(lat, arr, mirror)).reshape(n, n)
    return ss, ts, odd, e


def main():
    mat = 'Sn2Bi2Te5'
    lat0, species, counts, coords = read_poscar(D02 / mat / 'lambda_1.00' / 'POSCAR')
    sl = {}; i = 0
    for s, c in zip(species, counts):
        sl[s] = list(range(i, i+c)); i += c
    b_idx = [i for i in sl[species[0]] if coords[i, 2] < 0.5][0]
    a_idx = [i for i in sl[species[2]] if coords[i, 2] < 0.5][0]
    panels = [('Bi (B site)', b_idx), ('Sn (A site)', a_idx)]
    lams = ['0.00', '1.00']
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 8.6))
    for row, (lab, idx) in enumerate(panels):
        for col, lam in enumerate(lams):
            ss, ts, odd, e = plane_odd(mat, lam, idx)
            ax = axes[row, col]
            vmax = max(0.02, float(np.abs(odd).max()))
            im = ax.imshow(odd, origin='lower', extent=[ss[0], ss[-1], ts[0], ts[-1]],
                           cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cb.set_label('1/2 [ELF(r) - ELF(-r)]', fontsize=8)
            ax.set_title(f'{mat}: {lab}, lambda={lam}  (max|odd|={np.abs(odd).max():.3f})', fontsize=10)
            ax.set_xlabel('in-plane [1-100] (A)', fontsize=9)
            ax.set_ylabel('along c (A)', fontsize=9)
            ax.axhline(0, color='k', lw=0.4, alpha=0.5); ax.axvline(0, color='k', lw=0.4, alpha=0.5)
    fig.suptitle('Sn2Bi2Te5: odd part of ELF in the (11-20) plane through Bi and Sn, lambda=0 vs 1', fontsize=11)
    fig.tight_layout()
    out = D02 / '图_ELF奇部_Sn2Bi2Te5.png'
    fig.savefig(out, dpi=200)
    print('wrote', out)


if __name__ == '__main__':
    main()
