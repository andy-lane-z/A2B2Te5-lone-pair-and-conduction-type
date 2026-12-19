#!/usr/bin/env python3
'''03 轨道分解 COHP 后处理 (LOBSTER 5.1.1, PBE no SOC, orbitalWise).

读 <mat>/lambda_1.00/{lobsterout, ICOHPLIST.lobster, COHPCAR.lobster.gz, EIGENVAL}
与 06_COGITO.../审核与重绘/<mat>_total_COHP.csv; 写 结果.json, COHP_键积分.csv.

  ICOHP(E_F) = ICOHPLIST 的 'ICOHP (at) eF' (负 = 成键);
  窗口 [E_VBM-1, E_F]: 用 COHPCAR 的 running integral 在 E 轴 (相对 E_F) 上取差;
  COHP 正 = 反键 (任务要求: 用 -pCOHP, 正值 = 反键).
'''
import gzip, json, re, csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
D03 = HERE.parent
REPO = D03.parents[1]
MATS = ('Sn2Sb2Te5', 'Sn2Bi2Te5', 'Pb2Sb2Te5', 'Pb2Bi2Te5')
A_EL = {'Sn2Sb2Te5': 'Sn', 'Sn2Bi2Te5': 'Sn', 'Pb2Sb2Te5': 'Pb', 'Pb2Bi2Te5': 'Pb'}
B_EL = {'Sn2Sb2Te5': 'Sb', 'Sn2Bi2Te5': 'Bi', 'Pb2Sb2Te5': 'Sb', 'Pb2Bi2Te5': 'Bi'}


def parse_eigenval(path):
    lines = Path(path).read_text().splitlines()
    nelect, nk, nb = [int(x) for x in lines[5].split()[:3]]
    ev = []; oc = []
    for l in lines[6:]:
        p = l.split()
        if len(p) == 3:
            ev.append(float(p[1])); oc.append(float(p[2]))
    ev = np.array(ev); oc = np.array(oc)
    return float(ev[oc > 0.5].max()), float(ev[oc < 0.5].min())


def parse_icohplist(path):
    bonds = {}; orb = {}
    for l in Path(path).read_text().splitlines():
        p = l.split()
        if len(p) < 8 or not p[0].isdigit():
            continue
        k = int(p[0]); a, b = p[1], p[2]; dist = float(p[3]); val = float(p[-1])
        if '_' in a or '_' in b:
            orb.setdefault(k, []).append((a, b, dist, val))
        else:
            bonds[k] = (a, b, dist, val)
    return bonds, orb


def parse_cohpcar(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        lines = fh.read().splitlines()
    hdr = lines[1].split()
    Efermi_abs = float(hdr[5])
    labels = []
    i = 2
    while i < len(lines):
        l = lines[i]
        if l.startswith('No.') or l.strip() == 'Average':
            labels.append(l); i += 1
        else:
            break
    data = np.array([[float(x) for x in l.split()] for l in lines[i:] if l.strip()])
    E = data[:, 0]
    return E, data[:, 1:], labels, Efermi_abs


def orb_class(el, orb):
    if orb is None:
        return 'total'
    o = orb.split('_')[0]
    return o  # s / p / d


def main():
    result = {}
    csv_rows = []
    for mat in MATS:
        d = D03 / mat / 'lambda_1.00'
        if not (d / 'ICOHPLIST.lobster').exists():
            print('skip (missing):', mat); continue
        A, B = A_EL[mat], B_EL[mat]
        vbm, cbm = parse_eigenval(d / 'EIGENVAL')
        bonds, orb = parse_icohplist(d / 'ICOHPLIST.lobster')
        cp2 = d / 'COHPCAR.lobster.gz'
        if not cp2.exists():
            cp2 = d / 'COHPCAR.lobster'
        E, cols, labels, Ef_abs = parse_cohpcar(cp2)
        vbm_rel = vbm - Ef_abs
        E0 = vbm_rel - 1.0   # E_VBM - 1 eV relative to E_F
        # channel index of each label
        idx = {}
        for k, lab in enumerate(labels):
            idx[lab] = k
        def c2_of(k):
            return cols[:, 2*k + 1]
        def win(channel_k):
            c2 = c2_of(channel_k)
            return float(np.interp(0.0, E, c2) - np.interp(E0, E, c2))
        def integ(channel_k, a, b):
            c2 = c2_of(channel_k)
            return float(np.interp(b, E, c2) - np.interp(a, E, c2))
        # bond -> channel
        bond_chan = {}
        orb_chan = {}
        for lab in labels:
            m = re.match(r'^No\.(\d+):([A-Za-z]+)\d*(?:\[([^\]]+)\])?->([A-Za-z]+)\d*(?:\[([^\]]+)\])?', lab)
            if not m:
                continue
            k = int(m.group(1))
            o1, o2 = m.group(3), m.group(5)
            if o1 is None and o2 is None:
                bond_chan[k] = idx[lab]
            else:
                orb_chan.setdefault(k, []).append((o1, o2, idx[lab]))
        # group bonds by (elements, dist)
        types = {}
        for k, (a, b, dist, val) in bonds.items():
            e1 = re.sub(r'[0-9]', '', a); e2 = re.sub(r'[0-9]', '', b)
            key = tuple(sorted([e1, e2])) + (round(dist, 3),)
            types.setdefault(key, []).append(k)
        # classify: shortest B-Te = Te1 (short), next = Te2 (long); A-Te sorted -> A-Te2 / A-Te3
        bte = sorted([k for k in types if set(k[:2]) == {B, 'Te'}], key=lambda t: t[2])
        ate = sorted([k for k in types if set(k[:2]) == {A, 'Te'}], key=lambda t: t[2])
        tete = sorted([k for k in types if set(k[:2]) == {'Te'}], key=lambda t: t[2])
        cls_map = {}
        for i, k in enumerate(bte):
            cls_map[k] = 'B-Te1' if i == 0 else 'B-Te2'
        for i, k in enumerate(ate):
            cls_map[k] = 'A-Te2' if i == 0 else 'A-Te3'
        for k in tete:
            cls_map[k] = 'Te1...Te1'
        def cls_name(key):
            return cls_map.get(key, '-'.join(key[:2]))
        info = {'VBM_abs_eV': vbm, 'CBM_abs_eV': cbm, 'gap_eV': cbm - vbm,
                'E_F_abs_eV': Ef_abs, 'VBM_minus_EF_eV': vbm_rel, 'window_low_rel_eV': E0,
                'groups': {}, 'sumrule': {}, 'spilling': None}
        # spilling from lobsterout
        lo = (d / 'lobsterout').read_text() if (d / 'lobsterout').exists() else ''
        m = re.search(r'abs\. charge spilling:\s*([0-9.]+)%', lo)
        info['spilling'] = {'abs_percent': float(m.group(1)) if m else None,
                            'electrons_recovered': re.search(r'recovered by projection:\s*([0-9.]+) of ([0-9.]+)', lo).groups() if re.search(r'recovered by projection', lo) else None}
        for key in sorted(types, key=lambda t: t[2]):
            ks = types[key]
            cname = cls_name(key)
            g = {'elements': key[:2], 'distance_A': key[2], 'n_bonds': len(ks),
                 'icohp_EF_mean_eV': 0.0, 'window_mean_eV': 0.0,
                 'orbital_classes': {}}
            for k in ks:
                g['icohp_EF_mean_eV'] += bonds[k][3]
                g['window_mean_eV'] += win(bond_chan[k])
            g['icohp_EF_mean_eV'] /= len(ks); g['window_mean_eV'] /= len(ks)
            # orbital decomposition
            for k in ks:
                for o1, o2, ch in orb_chan.get(k, []):
                    s1 = re.sub(r'[0-9]', '', bonds[k][0]); s2 = re.sub(r'[0-9]', '', bonds[k][1])
                    p1 = o1.split('_')[0][-1]; p2 = o2.split('_')[0][-1]
                    if s1 in (B, A):
                        cat_p, te_p = p1, p2
                    else:
                        cat_p, te_p = p2, p1
                    lab = f'cation_{cat_p}-Te_{te_p}'
                    g['orbital_classes'].setdefault(lab, {'icohp_EF': 0.0, 'window': 0.0})
                    g['orbital_classes'][lab]['icohp_EF'] += float(np.interp(0.0, E, c2_of(ch)))
                    g['orbital_classes'][lab]['window'] += win(ch)
            for lab, dd in g['orbital_classes'].items():
                dd['icohp_EF'] /= len(ks)
                dd['window'] /= len(ks)
                dd['fraction_icohp_EF'] = dd['icohp_EF'] / g['icohp_EF_mean_eV']
                dd['fraction_window'] = dd['window'] / g['window_mean_eV']
            info['groups'][cname] = g
            # sum rule per bond (first bond) over [-6, 2] eV
            k0 = ks[0]
            It = integ(bond_chan[k0], -6.0, 2.0)
            Is = sum(integ(ch, -6.0, 2.0) for _, _, ch in orb_chan.get(k0, []))
            info['sumrule'][cname] = {'I_total': It, 'I_orbital_sum': Is,
                                      'rel_diff_percent': abs(Is - It) / max(abs(It), 1e-12) * 100 if False else (abs(Is - It) / abs(It) * 100 if abs(It) > 0 else 0.0)}
        # COGITO onset: total COHP sign change below VBM
        cp = None
        for base in D03.parents[:4]:
            cand = base / '06_COGITO成键分析与COHP' / '审核与重绘' / f'{mat}_total_COHP.csv'
            if cand.exists():
                cp = cand
                break
        onset = None
        if cp is not None:
            rows = np.array([[float(x) for x in l.split(',')] for l in cp.read_text().splitlines() if l and l[0] in '-0123456789'])
            ec, co = rows[:, 0], rows[:, 1]
            msk = (ec < vbm_rel) & (ec > -6.0)
            ec2, co2 = ec[msk], co[msk]
            # find sign changes of COHP below VBM, from VBM downward
            order = np.argsort(ec2)[::-1]
            ec3, co3 = ec2[order], co2[order]
            for i in range(len(ec3) - 1):
                if co3[i] * co3[i + 1] < 0:
                    # crossing energy (linear interp)
                    e0 = ec3[i] + (0 - co3[i]) * (ec3[i + 1] - ec3[i]) / (co3[i + 1] - co3[i])
                    onset = {'E_rel_eV': float(e0), 'E_minus_VBM_eV': float(e0 - vbm_rel),
                             'sign_above': 'positive(antibonding)' if co3[i] > 0 else 'negative(bonding)'}
                    break
        info['cogito_total_COHP_antibonding_onset'] = onset
        result[mat] = info
        # csv rows
        for cname, g in info['groups'].items():
            csv_rows.append([mat, 'lambda_1.00', cname, g['elements'][0] + '-' + g['elements'][1],
                             f"{g['distance_A']:.4f}", g['n_bonds'],
                             f"{g['icohp_EF_mean_eV']:.4f}", f"{g['window_mean_eV']:.4f}",
                             json.dumps(g['orbital_classes'], ensure_ascii=False)])
    (D03 / '结果.json').write_text(json.dumps(result, indent=1, ensure_ascii=False) + '\n')
    with open(D03 / 'COHP_键积分.csv', 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['material', 'lambda', 'group', 'elements', 'distance_A', 'n_bonds',
                    'ICOHP_at_EF_per_bond_eV', 'window_EVBM-1_to_EF_per_bond_eV', 'orbital_classes'])
        w.writerows(csv_rows)
    for mat in result:
        r = result[mat]
        print('=' * 70)
        print(mat, 'gap', round(r['gap_eV'], 4), 'VBM-E_F', round(r['VBM_minus_EF_eV'], 4),
              'window', round(r['window_low_rel_eV'], 3), '-> 0;  spilling', r['spilling']['abs_percent'])
        for cname, g in r['groups'].items():
            print(f"  {cname:10s} d={g['distance_A']:.3f} n={g['n_bonds']:2d} ICOHP(EF)={g['icohp_EF_mean_eV']:+.4f} "
                  f"win={g['window_mean_eV']:+.4f}  sumrule={r['sumrule'][cname]['rel_diff_percent']:.2f}%")
        print('  cogito onset:', r['cogito_total_COHP_antibonding_onset'])


if __name__ == '__main__':
    main()
