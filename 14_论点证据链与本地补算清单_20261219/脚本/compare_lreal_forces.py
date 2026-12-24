#!/usr/bin/env python3
"""compare_lreal_forces.py —— LREAL = Auto 与存档 LREAL = .FALSE. 同一帧的力对比.

用法: python compare_lreal_forces.py <lreal_test 根目录> <4x4x1 归档根目录> [--json out.json]
  目录结构: <root>/<m>/disp-XXXXX/{OUTCAR,vasprun.xml,OSZICAR}
输出: 每帧 最大|ΔF| (meV/Å)、RMS|ΔF| (meV/Å)、存档 RMS 力、Elapsed、SCF 步数、real space projection 行。
"""
import sys, json, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np

def last_forces(path):
    txt = Path(path).read_text(errors='replace')
    # vasprun.xml 可能很大；只取最后一次 <varray name="forces"> 块
    i = txt.rfind('name="forces"')
    if i < 0:
        raise ValueError('no forces in ' + str(path))
    j = txt.find('</varray>', i)
    blk = txt[i:j]
    rows = []
    for l in blk.splitlines():
        s = l.strip()
        if not s or s.startswith('}'): continue
        p = s.split()
        if len(p) == 3:
            try: rows.append([float(x) for x in p])
            except ValueError: pass
    return np.array(rows)

def outcar_info(d):
    oc = Path(d) / 'OUTCAR'
    t = oc.read_text(errors='replace') if oc.is_file() else ''
    el = None; dav = 0; rsp = []
    for l in t.splitlines():
        if 'Elapsed time (sec)' in l:
            try: el = float(l.split(':', 1)[1].strip())
            except Exception: pass
        if l.strip().startswith('DAV:'): dav += 1
        if 'real space projection' in l.lower() or 'real space project' in l.lower():
            rsp.append(l.rstrip())
    return el, dav, rsp

def main():
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(1)
    test_root, ref_root = Path(sys.argv[1]), Path(sys.argv[2])
    out_json = None
    if '--json' in sys.argv:
        out_json = sys.argv[sys.argv.index('--json') + 1]
    res = []
    print('%-12s %-9s %10s %10s %10s %10s %6s %6s %10s %10s' % ('material', 'frame', 'max|dF|', 'RMS|dF|', 'RMS F_ref', 'Elapsed', 'dav', 'dav_ref', 'El_el','El_ref'))
    for mdir in sorted(test_root.iterdir()):
        if not mdir.is_dir(): continue
        for fd in sorted(mdir.glob('disp-*')):
            ref = ref_root / mdir.name / fd.name
            if not (fd / 'vasprun.xml').is_file():
                print('  skip (no vasprun yet):', fd); continue
            if not (ref / 'vasprun.xml').is_file():
                print('  skip (no ref):', fd); continue
            ft = last_forces(fd / 'vasprun.xml'); fr = last_forces(ref / 'vasprun.xml')
            if ft.shape != fr.shape:
                print('  shape mismatch', fd, ft.shape, fr.shape); continue
            d = ft - fr
            maxdf = float(np.abs(d).max()) * 1000.0
            rmsdf = float(np.sqrt((d**2).mean())) * 1000.0
            rmsf = float(np.sqrt((fr**2).mean())) * 1000.0
            et, dt, rspt = outcar_info(fd)
            er, dr, rspr = outcar_info(ref)
            res.append(dict(material=mdir.name, frame=fd.name, max_dF_meV=round(maxdf,4), rms_dF_meV=round(rmsdf,4), rms_F_ref_meV=round(rmsf,4), elapsed=et, dav=dt, elapsed_ref=er, dav_ref=dr, real_space=rspt[:4]))
            print('%-12s %-9s %10.3f %10.3f %10.3f %10s %6s %6s %10s %10s' % (mdir.name, fd.name, maxdf, rmsdf, rmsf, et, dt, dr, er, et))
    print()
    for r in res:
        print('==', r['material'], r['frame'], 'real space projection lines:')
        for l in r['real_space']: print('   ', l[:200])
    if out_json:
        Path(out_json).write_text(json.dumps(res, indent=1, ensure_ascii=False))
        print('wrote', out_json)
    big = [r for r in res if r['max_dF_meV'] >= 1.0]
    if res:
        print('verdict:', 'ADOPT (all max|dF| < 1 meV/A)' if not big else 'FAIL (%d frames >= 1 meV/A)' % len(big))

if __name__ == '__main__':
    main()
