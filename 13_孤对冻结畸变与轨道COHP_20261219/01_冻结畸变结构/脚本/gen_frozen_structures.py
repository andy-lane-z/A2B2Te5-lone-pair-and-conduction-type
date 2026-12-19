#!/usr/bin/env python3
'''构造 B 孤对电子的冻结畸变结构: z_B(lambda) = z_c + lambda * (z_B0 - z_c).

对每个 B (Sb/Bi, 2c 位) 找 6 个最近邻 Te (3 短连 Te1, 3 长连 Te2, 考虑周期像),
取 6 个 Te 的笛卡尔 z 质心 z_c; 两个 B 对称移动; 晶格 / A / Te 坐标不动.
lambda = 0, 0.25, 0.5, 0.75, 1.0, 1.25 (lambda=1 为原结构).

输出: <材料>/lambda_<lambda>/POSCAR, 结构检查.json, 结构检查.csv
'''
import argparse, csv, json, math
from pathlib import Path

import numpy as np
import spglib

LAMBDAS = (0.0, 0.25, 0.5, 0.75, 1.0, 1.25)
MATS = ('Sn2Sb2Te5', 'Sn2Bi2Te5', 'Pb2Sb2Te5', 'Pb2Bi2Te5')
B_SPECIES = {'Sn2Sb2Te5': 'Sb', 'Sn2Bi2Te5': 'Bi', 'Pb2Sb2Te5': 'Sb', 'Pb2Bi2Te5': 'Bi'}


def read_poscar(path):
    lines = Path(path).read_text().splitlines()
    comment = lines[0]
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2 + i].split()[:3]] for i in range(3)]) * scale
    species = lines[5].split()
    counts = [int(x) for x in lines[6].split()]
    assert lines[7].strip().lower().startswith('direct')
    n = sum(counts)
    coords = np.array([[float(x) for x in lines[8 + i].split()[:3]] for i in range(n)])
    return comment, lat, species, counts, coords


def write_poscar(path, comment, lat, species, counts, coords):
    out = [comment, '   1.000000000000000']
    for v in lat:
        out.append(''.join(f'{x:22.16f}' for x in v))
    out.append('  ' + '  '.join(species))
    out.append('  ' + '  '.join(str(c) for c in counts))
    out.append('Direct')
    for c in coords:
        out.append(''.join(f'{x:22.16f}' for x in c))
    Path(path).write_text('\n'.join(out) + '\n')


def species_slices(species, counts):
    sl, i = {}, 0
    for s, c in zip(species, counts):
        sl[s] = slice(i, i + c)
        i += c
    return sl


def find_six_te(lat, coords, b_index, te_slice):
    cart = coords @ lat
    pos_b = cart[b_index]
    cand = []
    for j in range(te_slice.start, te_slice.stop):
        for nx in (-1, 0, 1):
            for ny in (-1, 0, 1):
                for nz in (-1, 0, 1):
                    shift = np.array([nx, ny, nz], float) @ lat
                    pos_te = cart[j] + shift
                    d = float(np.linalg.norm(pos_te - pos_b))
                    cand.append((d, j, (nx, ny, nz), pos_te))
    cand.sort(key=lambda x: x[0])
    six = cand[:6]
    d = sorted(x[0] for x in six)
    return six, d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default=str(Path(__file__).resolve().parents[1]))
    ap.add_argument('--src', default=None, help='input POSCAR dir (default ./输入_POSCAR)')
    a = ap.parse_args()
    root = Path(a.root)
    src = Path(a.src) if a.src else root / '输入_POSCAR'
    rows = []
    report = {}
    for mat in MATS:
        p_in = src / f'{mat}.vasp'
        if not p_in.exists():
            p_in = src / mat / 'POSCAR'
        comment, lat, species, counts, coords = read_poscar(p_in)
        sl = species_slices(species, counts)
        te_sl = sl['Te']
        bname = B_SPECIES[mat]
        b_idx = list(range(sl[bname].start, sl[bname].stop))
        assert len(b_idx) == 2, (mat, species, counts)
        c_z = lat[2, 2]
        info = {'material': mat, 'B_species': bname, 'species': species, 'counts': counts,
                'lattice': lat.tolist(), 'B_indices': b_idx,
                'Te_indices': list(range(te_sl.start, te_sl.stop)),
                'B_frac_z_lambda1': [float(coords[i, 2]) for i in b_idx], 'c_z': c_z,
                'source_poscar': str(p_in)}
        zc, bz0 = {}, {}
        for i in b_idx:
            six, d = find_six_te(lat, coords, i, te_sl)
            zs = [float(x[3][2]) for x in six]
            zc[i] = float(np.mean(zs))
            bz0[i] = float((coords[i] @ lat)[2])
            info.setdefault('delta_B_A', {})[str(int(i))] = float(bz0[i] - zc[i])
            info.setdefault('bonds_lambda1', {})[str(int(i))] = {
                'short_A': [float(x[0]) for x in six[:3]],
                'long_A': [float(x[0]) for x in six[3:]],
                'te_indices': [int(x[1]) for x in six],
                'images': [list(x[2]) for x in six],
                'te_z_cart_A': zs}
        report[mat] = info
        for lam in LAMBDAS:
            new = coords.copy()
            for i in b_idx:
                new[i, 2] = (zc[i] + lam * (bz0[i] - zc[i])) / c_z
            tag = f'{lam:.2f}'
            d_out = root / mat / f'lambda_{tag}'
            d_out.mkdir(parents=True, exist_ok=True)
            cmt = f'{mat}_B frozen lambda={tag} (z_B = z_c + {tag}*(z_B0 - z_c))'
            write_poscar(d_out / 'POSCAR', cmt, lat, species, counts, new)
            bonds = {}
            for i in b_idx:
                six, dd = find_six_te(lat, new, i, te_sl)
                bonds[str(int(i))] = [float(x[0]) for x in six]
            all_eq = max(max(v) - min(v) for v in bonds.values())
            cell = (lat, new, [int(x) for x in np.repeat(np.arange(len(species)), counts)])
            ds = spglib.get_symmetry_dataset(cell, symprec=1e-5)
            sg = int(ds['number']) if ds is not None else -1
            sg_sym = str(ds['international']) if ds is not None else '?'
            dmax = float(np.max(np.abs(new - coords)))
            zB = [float(new[i, 2] * c_z) for i in b_idx]
            db = [float(zB[k] - zc[b_idx[k]]) for k in range(len(b_idx))]
            bi0, bi1 = b_idx[0], b_idx[1]
            rows.append({'material': mat, 'lambda': tag,
                         'B_frac_z_1': f'{new[bi0, 2]:.6f}', 'B_frac_z_2': f'{new[bi1, 2]:.6f}',
                         'delta_B_A': f'{db[0]:+.6f}',
                         'bonds_B1_A': ' / '.join(f'{x:.4f}' for x in bonds[str(bi0)]),
                         'bonds_B2_A': ' / '.join(f'{x:.4f}' for x in bonds[str(bi1)]),
                         'bonds_spread_A': f'{all_eq:.6f}',
                         'all_six_equal_lt_0.001': 'yes' if all_eq < 1e-3 else 'no',
                         'spglib_number': sg, 'spglib_symbol': sg_sym,
                         'max_frac_diff_vs_input': f'{dmax:.2e}'})
    outj = root / '结构检查.json'
    outj.write_text(json.dumps(report, indent=1, ensure_ascii=False) + '\n')
    outc = root / '结构检查.csv'
    with open(outc, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f'wrote {outc} ({len(rows)} rows) and {outj}')
    for r in rows:
        print(r['material'], 'lam=' + r['lambda'], 'dB=' + r['delta_B_A'],
              'spread=' + r['bonds_spread_A'], 'eq=' + r['all_six_equal_lt_0.001'],
              'sg=' + str(r['spglib_number']) + '(' + r['spglib_symbol'] + ')',
              'dmax=' + r['max_frac_diff_vs_input'], 'B1=[' + r['bonds_B1_A'] + ']')


if __name__ == '__main__':
    main()
