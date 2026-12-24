#!/usr/bin/env python3
"""compare_lreal_forces.py —— LREAL = Auto 与存档 LREAL = .FALSE. 同一帧的力对比.

用法: python compare_lreal_forces.py <lreal_test 根目录> <4x4x1 归档根目录> [--json out.json]
  目录结构: <root>/<m>/disp-XXXXX/{vasprun.xml,OUTCAR,OSZICAR}；归档根目录下同名 <m>/disp-XXXXX。
  如果归档根目录直接就是某一个材料的 step4_disp_4x4x1_archive/，用 --ref-per-material 指定
  "<m>=<路径>"（可重复），例如 --ref-per-material Pb2Sb2Te5=/path/to/Pb2Sb2Te5/kl-dft-cpu/step4_disp_4x4x1_archive
输出: 每帧 最大|ΔF|、RMS|ΔF|（meV/Å）、存档 RMS 力、两边 Elapsed 与 SCF 步数、提速（整帧、每步），
      位置一致性检查（确认是同一帧），real space projection 附近的行；末尾按事先写定的规则判读。

2026-12-24 修正（原版的两个问题）：
  · vasprun 的力行是 "<v>  x  y  z </v>"，按空格切是 5 段，原版只收 3 段的行，结果是空数组；
    现在用正则取最后一个 forces 块里的 <v> 行，对被截断的 vasprun 也能用。
  · "DAV:" 行在 OSZICAR 里，不在 OUTCAR 里；现在从 OSZICAR 数，没有就数 OUTCAR 的 Iteration 行。
"""
import sys, json, re
from pathlib import Path
import numpy as np

V_RE = re.compile(r"<v>\s*([-+.\dEe]+)\s+([-+.\dEe]+)\s+([-+.\dEe]+)\s*</v>")


def last_varray(path, name):
    txt = Path(path).read_text(errors="replace")
    i = txt.rfind('name="%s"' % name)
    if i < 0:
        raise ValueError("no %s in %s" % (name, path))
    j = txt.find("</varray>", i)
    a = np.array([[float(x) for x in m] for m in V_RE.findall(txt[i:j if j > 0 else None])])
    if a.size == 0:
        raise ValueError("empty %s block in %s" % (name, path))
    return a


def scf_steps(d):
    osz = Path(d) / "OSZICAR"
    if osz.is_file():
        n = sum(1 for l in osz.read_text(errors="replace").splitlines()
                if l.split()[:1] and l.split()[0] in ("DAV:", "RMM:", "CG:"))
        if n:
            return n
    oc = Path(d) / "OUTCAR"
    if oc.is_file():
        return sum(1 for l in oc.read_text(errors="replace").splitlines() if " Iteration " in l)
    return None


def outcar_info(d):
    oc = Path(d) / "OUTCAR"
    t = oc.read_text(errors="replace").splitlines() if oc.is_file() else []
    el = None
    rsp = []
    for k, l in enumerate(t):
        if "Elapsed time (sec)" in l:
            try:
                el = float(l.split(":", 1)[1].strip())
            except ValueError:
                pass
        if "real space proj" in l.lower() and len(rsp) < 12:
            rsp.extend(x.rstrip() for x in t[k:k + 3])
    return el, scf_steps(d), rsp


def ratio(a, b):
    return round(a / b, 3) if a and b else None


def main():
    args = sys.argv[1:]
    if len(args) < 2:
        print(__doc__)
        sys.exit(1)
    test_root, ref_root = Path(args[0]), Path(args[1])
    out_json = args[args.index("--json") + 1] if "--json" in args else None
    ref_map = {}
    for k, a in enumerate(args):
        if a == "--ref-per-material":
            m, p = args[k + 1].split("=", 1)
            ref_map[m] = Path(p)
    res = []
    hdr = ("material", "frame", "max|dF|", "RMS|dF|", "RMS_F_ref", "El_test", "El_ref", "scf_t", "scf_r", "x_frame", "x_step")
    print("%-11s %-10s %8s %8s %9s %9s %9s %6s %6s %7s %7s" % hdr)
    for mdir in sorted(p for p in test_root.iterdir() if p.is_dir()):
        for fd in sorted(mdir.glob("disp-*")):
            ref = ref_map.get(mdir.name, ref_root / mdir.name) / fd.name
            if not (fd / "vasprun.xml").is_file():
                print("  skip (no vasprun yet):", fd)
                continue
            if not (ref / "vasprun.xml").is_file():
                print("  skip (no reference vasprun):", ref)
                continue
            ft, fr = last_varray(fd / "vasprun.xml", "forces"), last_varray(ref / "vasprun.xml", "forces")
            pt, pr = last_varray(fd / "vasprun.xml", "positions"), last_varray(ref / "vasprun.xml", "positions")
            if ft.shape != fr.shape or pt.shape != pr.shape or pt.shape != ft.shape:
                print("  shape mismatch", fd, ft.shape, fr.shape, pt.shape, pr.shape)
                continue
            dpos = np.abs((pt - pr + 0.5) % 1.0 - 0.5).max()
            d = ft - fr
            et, st, rspt = outcar_info(fd)
            er, sr, _ = outcar_info(ref)
            r = dict(material=mdir.name, frame=fd.name, n_atoms=len(ft),
                     max_dF_meV=round(float(np.abs(d).max()) * 1e3, 4),
                     rms_dF_meV=round(float(np.sqrt((d ** 2).mean())) * 1e3, 4),
                     rms_F_ref_meV=round(float(np.sqrt((fr ** 2).mean())) * 1e3, 4),
                     max_dpos_frac=float(dpos), same_frame=bool(dpos < 1e-6),
                     elapsed_test=et, elapsed_ref=er, scf_test=st, scf_ref=sr,
                     speedup_frame=ratio(er, et),
                     speedup_per_step=ratio(er / sr if er and sr else None, et / st if et and st else None),
                     real_space_lines=rspt)
            res.append(r)
            print("%-11s %-10s %8.3f %8.3f %9.2f %9s %9s %6s %6s %7s %7s%s" % (
                r["material"], r["frame"], r["max_dF_meV"], r["rms_dF_meV"], r["rms_F_ref_meV"],
                et, er, st, sr, r["speedup_frame"], r["speedup_per_step"],
                "" if r["same_frame"] else "   <-- positions differ (max %.2e frac): not the same frame!" % dpos))
    print()
    for r in res:
        print("==", r["material"], r["frame"], "real space projection lines (test):")
        for l in r["real_space_lines"]:
            print("   ", l[:200])
    if out_json:
        Path(out_json).write_text(json.dumps(res, indent=1, ensure_ascii=False))
        print("wrote", out_json)
    if not res:
        return
    bad_frame = [r for r in res if not r["same_frame"]]
    big = [r for r in res if r["max_dF_meV"] >= 1.0]
    sp = [r["speedup_frame"] for r in res if r["speedup_frame"]]
    print("frames compared: %d; max|dF| over all = %.3f meV/A; median whole-frame speed-up = %s"
          % (len(res), max(r["max_dF_meV"] for r in res), round(float(np.median(sp)), 3) if sp else None))
    if bad_frame:
        print("verdict: CHECK INPUTS (%d frames are not the same structure as the reference)" % len(bad_frame))
    elif big:
        print("verdict: FAIL (%d frames >= 1 meV/A) -> tighten ROPT once, per the task sheet" % len(big))
    elif sp and np.median(sp) < 1.2:
        print("verdict: FORCES PASS but speed-up < 1.2x -> report, do not adopt yet")
    else:
        print("verdict: ADOPT (all max|dF| < 1 meV/A, speed-up >= 1.2x)")


if __name__ == "__main__":
    main()
