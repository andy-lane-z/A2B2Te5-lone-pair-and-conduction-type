#!/usr/bin/env python3
'''生成 03 轨道分解 COHP 的 VASP 输入: 四个化合物 x lambda=1.00, 0.00.

同第二步 PBE-D3 设置 (06 源 INCAR/KPOINTS), 另加 ISYM=0, LWAVE=.TRUE., NSW=0, NBANDS=64
(>= 基组函数总数: Sn2Sb2Te5 46, Sn2Bi2Te5 56, Pb2Sb2Te5 46, Pb2Bi2Te5 56).
还生成 LOBSTER 的 lobsterin (basisSet pbeVaspFit2015; 与 POTCAR 价电子一致:
  Bi_d 5d 6s 6p; Pb_d 5d 6s 6p; Sn_d 4d 5s 5p; Sb, Te 5s 5p;
  COHPstartEnergy -10, COHPendEnergy 5, cohpGenerator from 2.8 to 3.7 orbitalWise).
'''
import argparse, json, re, shutil
from pathlib import Path

MATS = ('Sn2Sb2Te5', 'Sn2Bi2Te5', 'Pb2Sb2Te5', 'Pb2Bi2Te5')
LAMBDAS = ('1.00', '0.00')
POTCAR = {'Sn2Sb2Te5': ('Sb', 'Te', 'Sn_d'),
          'Sn2Bi2Te5': ('Bi_d', 'Te', 'Sn_d'),
          'Pb2Sb2Te5': ('Sb', 'Te', 'Pb_d'),
          'Pb2Bi2Te5': ('Bi_d', 'Te', 'Pb_d')}
LOBSTER_BASIS = {'Sn2Sb2Te5': [('Sb', '5s 5p'), ('Te', '5s 5p'), ('Sn', '4d 5s 5p')],
                 'Sn2Bi2Te5': [('Bi', '5d 6s 6p'), ('Te', '5s 5p'), ('Sn', '4d 5s 5p')],
                 'Pb2Sb2Te5': [('Sb', '5s 5p'), ('Te', '5s 5p'), ('Pb', '5d 6s 6p')],
                 'Pb2Bi2Te5': [('Bi', '5d 6s 6p'), ('Te', '5s 5p'), ('Pb', '5d 6s 6p')]}
NBANDS = 64


def patch_incar(text):
    out = []
    seen = set()
    for line in text.splitlines():
        key = line.split('=')[0].strip().upper() if '=' in line else ''
        if key in ('ISYM', 'LWAVE', 'NBANDS', 'NSW', 'ISTART', 'ICHARG'):
            continue
        out.append(line)
    out += ['ISYM   = 0', 'LWAVE  = .TRUE.', 'LCHARG = .TRUE.', 'NBANDS = 64',
            'ISTART = 0', 'ICHARG = 2', 'NSW    = 0', 'IBRION = -1']
    return '\n'.join(out) + '\n'


def lobsterin(mat):
    lines = ['COHPstartEnergy -10', 'COHPendEnergy   5', 'basisSet pbeVaspFit2015']
    for el, sh in LOBSTER_BASIS[mat]:
        lines.append(f'basisfunctions {el} {sh}')
    lines.append('cohpGenerator from 2.8 to 3.7 orbitalWise')
    return '\n'.join(lines) + '\n'


def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=str(here.parent))
    ap.add_argument('--repo', default=str(here.parents[2]))
    ap.add_argument('--potcar-root', default=None)
    a = ap.parse_args()
    d03 = Path(a.dir); repo = Path(a.repo)
    src06 = repo / '06_COGITO成键分析与COHP' / '源数据' / 'Bader_TET_ES原始密度'
    d01 = d03.parent / '01_冻结畸变结构'
    potroot = Path(a.potcar_root) if a.potcar_root else None
    manifest = []
    for mat in MATS:
        for lam in LAMBDAS:
            out = d03 / mat / f'lambda_{lam}'
            out.mkdir(parents=True, exist_ok=True)
            (out / 'INCAR').write_text(patch_incar((src06 / mat / 'INCAR').read_text()))
            shutil.copy2(src06 / mat / 'KPOINTS', out / 'KPOINTS')
            shutil.copy2(d01 / mat / f'lambda_{lam}' / 'POSCAR', out / 'POSCAR')
            (out / 'lobsterin').write_text(lobsterin(mat))
            if potroot is not None:
                with open(out / 'POTCAR', 'wb') as fh:
                    for ele in POTCAR[mat]:
                        fh.write((potroot / ele / 'POTCAR').read_bytes())
            manifest.append({'material': mat, 'lambda': lam, 'dir': f'{mat}/lambda_{lam}',
                             'NBANDS': NBANDS, 'potcar': list(POTCAR[mat]),
                             'lobster_basis': LOBSTER_BASIS[mat]})
    (d03 / '输入清单.json').write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + '\n')
    print(f'wrote {len(manifest)} dirs under {d03}; potcar={"yes" if potroot else "no"}')


if __name__ == '__main__':
    main()
