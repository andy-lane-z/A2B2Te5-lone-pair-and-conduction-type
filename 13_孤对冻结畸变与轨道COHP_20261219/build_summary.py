#!/usr/bin/env python3
'''把 13_孤对冻结畸变与轨道COHP_20261219 下各子目录的结果汇总成 summary.csv.
summary.csv 每行: 材料, lambda, 量, 数值, 单位, 来源文件.
'''
import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
rows = []

def add(mat, lam, qty, val, unit, src):
    rows.append([mat, lam, qty, val, unit, src])

# ---- task 1: structure checks
p1 = ROOT / '01_冻结畸变结构' / '结构检查.csv'
if p1.exists():
    for r in csv.DictReader(open(p1, encoding='utf-8')):
        add(r['material'], r['lambda'], 'B-Te bonds (6, A)', r['bonds_B1_A'], 'A',
            '01_冻结畸变结构/结构检查.csv')
        add(r['material'], r['lambda'], 'delta_B', r['delta_B_A'], 'A', '01_冻结畸变结构/结构检查.csv')
        add(r['material'], r['lambda'], 'B-Te bond spread (max-min)', r['bonds_spread_A'], 'A',
            '01_冻结畸变结构/结构检查.csv')
        add(r['material'], r['lambda'], 'spglib space group number', r['spglib_number'], '-',
            '01_冻结畸变结构/结构检查.csv')
        add(r['material'], r['lambda'], 'max |frac diff| vs input POSCAR', r['max_frac_diff_vs_input'], '-',
            '01_冻结畸变结构/结构检查.csv')

# ---- task 2: energy & ELF
p2 = ROOT / '02_能量与ELF' / '能量与ELF.csv'
if p2.exists():
    for r in csv.DictReader(open(p2, encoding='utf-8')):
        add(r['material'], r['lambda'], 'E0 (energy without entropy)', r['E0_eV'], 'eV',
            '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], 'E(lambda)-E(1) per B', r['E_minus_E1_meV_per_B'], 'meV/B',
            '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], 'Fz(B) (atom 1)', r['Fz_B_atom1_eV_per_A'], 'eV/A',
            '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], 'DeltaELF(B) = ELF(-1A)-ELF(+1A) along c', r['DeltaELF_B'], '-',
            '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], '|DeltaELF(A)|', abs(float(r['DeltaELF_A'])), '-',
            '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], 'odd max |0.5[ELF(r)-ELF(-r)]| shell 0.45-1.3A (B)',
            r['odd_max_B_0.45_1.3A'], '-', '02_能量与ELF/能量与ELF.csv')
        add(r['material'], r['lambda'], 'odd max |0.5[ELF(r)-ELF(-r)]| shell 0.45-1.3A (A)',
            r['odd_max_A_0.45_1.3A'], '-', '02_能量与ELF/能量与ELF.csv')

with open(ROOT / 'summary.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['material', 'lambda', 'quantity', 'value', 'unit', 'source_file'])
    w.writerows(rows)
print(f'wrote summary.csv ({len(rows)} rows)')
