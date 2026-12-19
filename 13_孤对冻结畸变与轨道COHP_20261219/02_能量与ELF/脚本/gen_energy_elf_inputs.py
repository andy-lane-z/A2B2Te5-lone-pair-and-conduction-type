#!/usr/bin/env python3
'''生成 02 能量与 ELF 的 VASP 输入: 四个化合物 x 六个 lambda (PBE-D3 单点).

INCAR / KPOINTS 照抄 06_COGITO成键分析与COHP/源数据/Bader_TET_ES原始密度/<材料>/,
只把 POSCAR 换成 01_冻结畸变结构/<材料>/lambda_*/POSCAR; POTCAR 按 POSCAR 元素顺序拼接
(与 06 源 OUTCAR 的 TITEL 一致): B, Te, A.
'''
import argparse, json, shutil, sys
from pathlib import Path

MATS = ('Sn2Sb2Te5', 'Sn2Bi2Te5', 'Pb2Sb2Te5', 'Pb2Bi2Te5')
LAMBDAS = ('0.00', '0.25', '0.50', '0.75', '1.00', '1.25')
# POTCAR element names per material (order = POSCAR order: B, Te, A)
POTCAR = {'Sn2Sb2Te5': ('Sb', 'Te', 'Sn_d'),
          'Sn2Bi2Te5': ('Bi_d', 'Te', 'Sn_d'),
          'Pb2Sb2Te5': ('Sb', 'Te', 'Pb_d'),
          'Pb2Bi2Te5': ('Bi_d', 'Te', 'Pb_d')}


def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=str(here.parent), help='02_能量与ELF directory')
    ap.add_argument('--repo', default=str(here.parents[2]), help='repository root')
    ap.add_argument('--potcar-root', default=None,
                    help='directory holding <ele>/POTCAR; if given, write POTCAR')
    a = ap.parse_args()
    d02 = Path(a.dir)
    repo = Path(a.repo)
    src06 = repo / '06_COGITO成键分析与COHP' / '源数据' / 'Bader_TET_ES原始密度'
    d01 = d02.parent / '01_冻结畸变结构'
    potroot = Path(a.potcar_root) if a.potcar_root else None
    manifest = []
    for mat in MATS:
        for lam in LAMBDAS:
            out = d02 / mat / f'lambda_{lam}'
            out.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src06 / mat / 'INCAR', out / 'INCAR')
            shutil.copy2(src06 / mat / 'KPOINTS', out / 'KPOINTS')
            shutil.copy2(d01 / mat / f'lambda_{lam}' / 'POSCAR', out / 'POSCAR')
            if potroot is not None:
                with open(out / 'POTCAR', 'wb') as fh:
                    for ele in POTCAR[mat]:
                        fh.write((potroot / ele / 'POTCAR').read_bytes())
            manifest.append({'material': mat, 'lambda': lam,
                             'dir': f'{mat}/lambda_{lam}',
                             'incar_from': str((src06 / mat / 'INCAR').relative_to(repo)),
                             'kpoints_from': str((src06 / mat / 'KPOINTS').relative_to(repo)),
                             'potcar': list(POTCAR[mat]),
                             'dir_files': sorted(x.name for x in out.iterdir())})
    (d02 / '输入清单.json').write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + '\n')
    print(f'wrote {len(manifest)} input dirs under {d02}; potcar={"yes" if potroot else "no"}')


if __name__ == '__main__':
    main()
