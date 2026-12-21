#!/usr/bin/env python
"""L5 inputs: kl-dft-cpu (AutoZT) for the four A2B2Te5 compounds.

Writes 14_.../输入_L5_晶格热导/:
  <m>/POSCAR      the geometry of the electronic-transport chain
                  (A2B2Te5_SOC_dense/materials/<m>/ke-dft-cpu/result/step3_uniform/POSCAR)
  conf_set.sh     the `autozt ... conf --set` commands, one block per material
  manifest.json   parameters, POSCAR sha256, supercell safe cutoff and (with
                  --estimate) the symfc count of free fc2/fc3 parameters ->
                  number of random-displacement frames

Usage (repository root):
  python 14_论点证据链与本地补算清单_20261219/脚本/make_kl_inputs.py . [--estimate]
--estimate needs phonopy + symfc.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
POTCAR = {"Sn": "Sn_d", "Pb": "Pb_d", "Sb": "Sb", "Bi": "Bi_d", "Te": "Te"}
SUPERCELL = (4, 4, 1)
OVERSAMPLE = 4
# step -> list of (section.key, value); values are what `conf` must show
SETS = {
    "step1_std_opt": [("params.FUNC", "pbe-d3"),
                      ("params.PHONON_SOC", "off"),
                      ("params.POTCAR_VARIANT", None)],      # per material
    "step4_disp": [("params.SUPERCELL", "%d %d %d" % SUPERCELL),
                   ("params.OVERSAMPLE", str(OVERSAMPLE))],
    "step5_fc": [("params.FIT_ENGINE", "pheasy")],         # 2026-12-21: user chose pheasy on the 3090
    "step6_kappa": [("params.SOLVER", "phono3py"),
                    ("params.BTE_METHOD", "lbte")],
}
WHY = {
    "params.FUNC": "全文是 PBE-D3(BJ)；kl-dft-cpu 默认 pbesol，层间声子也需要 D3",
    "params.PHONON_SOC": "与 L4-1、ELF 同口径（无 SOC）；SOC 声子贵 4–8 倍",
    "params.POTCAR_VARIANT": "与电子输运链的 TITEL 相同",
    "params.SUPERCELL": "auto 也会给 4×4×1（3 倍只有 11.3 Å < 12 Å），显式写防判错",
    "params.OVERSAMPLE": "方程数/参数数 ≈ 3 时 κ 偏低约 10 %",
    "params.FIT_ENGINE": "用户 2026-12-21 定：与 AutoZT 默认流程一致，pheasy（ALASSO）在 3090 的 GPU 上拟合；"
                         "S5 同时导出 phono3py 格式的 fc2/fc3，S6 照用 phono3py",
    "params.SOLVER": "位点分析读 phono3py 的 kappa-m*.hdf5",
    "params.BTE_METHOD": "完整解；9 原子胞的碰撞矩阵 < 2 GB",
}


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_poscar(p):
    L = Path(p).read_text().split("\n")
    s = float(L[1].split()[0])
    lat = np.array([[float(x) for x in L[i].split()[:3]] for i in (2, 3, 4)]) * s
    el = L[5].split()
    n = [int(x) for x in L[6].split()]
    return lat, el, n


def safe_cutoff(lat, sc):
    vol = abs(np.linalg.det(lat))
    h = [vol / np.linalg.norm(np.cross(lat[(i + 1) % 3], lat[(i + 2) % 3]))
         for i in range(3)]
    return min(h[i] * sc[i] for i in range(3)) / 2.0, h


def estimate(poscar, cut):
    from phonopy.interface.vasp import read_vasp
    from phonopy.structure.cells import get_supercell
    from symfc import Symfc
    from symfc.utils.utils import SymfcAtoms
    u = read_vasp(str(poscar))
    sc = get_supercell(u, np.diag(SUPERCELL))
    a = SymfcAtoms(numbers=sc.numbers, cell=sc.cell,
                   scaled_positions=sc.scaled_positions)
    s = Symfc(a, cutoff={3: cut}, use_mkl=False, log_level=0)
    s.compute_basis_set(orders=[2, 3])
    n2 = s.basis_set[2].basis_set.shape[1]
    n3 = s.basis_set[3].basis_set.shape[1]
    nat = len(sc)
    frames = {ov: max(10, math.ceil((n2 + n3) / (3 * nat)) * ov) for ov in (3, OVERSAMPLE)}
    return {"cut3_A": cut, "nfree2": int(n2), "nfree3": int(n3),
            "natom_supercell": nat,
            "frames_oversample3": frames[3], "frames_oversample%d" % OVERSAMPLE: frames[OVERSAMPLE]}


def main():
    root = Path(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else ".").resolve()
    do_est = "--estimate" in sys.argv
    out = root / "14_论点证据链与本地补算清单_20261219" / "输入_L5_晶格热导"
    out.mkdir(parents=True, exist_ok=True)
    man = {"purpose": "L5: lattice thermal conductivity with kl-dft-cpu, then site- and "
                      "bond-resolved anharmonicity (analyze_kl_site.py)",
           "skill": "kl-dft-cpu", "cluster": "jzzn (cpu192); S5 fit on the 3090 (GPU, pheasy)",
           "supercell": list(SUPERCELL), "oversample": OVERSAMPLE,
           "defaults_kept": {"S4 METHOD": "alm", "S4 CUT3_MAX": "auto (7.0 A)",
                             "S4 KSPACING": "0.03", "S4 FORCE_EDIFF": "1E-7",
                             "S4 FORCE_LREAL": ".FALSE.", "S3 nac": "on",
                             "S5 IMAG_THR": "0.10 THz", "S5 PHEASY_FIT_METHOD": "ALASSO",
                             "S5 CUT3_SCAN": "auto (one fit per S4 cutoff candidate)", "S6 MESH": "auto (MESH_LENGTH 40, 3 %)",
                             "S6 NAC": "auto", "S6 ISOTOPE": "true"},
           "sets": {}, "materials": {}}
    sh = ["#!/bin/bash",
          "# L5: kl-dft-cpu 参数（由 make_kl_inputs.py 生成，不要手改）。",
          "# 用法：先按任务单 L5 建项目、放 POSCAR、autozt init；再",
          "#   P=<项目名> bash conf_set.sh",
          "# 每条命令只写本材料、本步的项目 step.conf；最后用 conf 显示核对。",
          "set -euo pipefail",
          ': "${P:?set P to the AutoZT project prefix, e.g. P=A2B2Te5_kl}"',
          ""]
    for m in MATS:
        src = root / "A2B2Te5_SOC_dense" / "materials" / m / "ke-dft-cpu" / "result" / "step3_uniform" / "POSCAR"
        d = out / m
        d.mkdir(exist_ok=True)
        shutil.copyfile(src, d / "POSCAR")
        lat, el, n = read_poscar(src)
        pv = ",".join("%s:%s" % (e, POTCAR[e]) for e in el)
        sc_cut, h = safe_cutoff(lat, SUPERCELL)
        info = {"poscar_src": str(src.relative_to(root)), "poscar_sha256": sha256(src),
                "elements": el, "counts": n, "a_A": float(np.linalg.norm(lat[0])),
                "c_A": float(np.linalg.norm(lat[2])),
                "perp_heights_A": [round(x, 4) for x in h],
                "supercell_safe_cutoff_A": round(sc_cut, 3), "potcar_variant": pv,
                "natom_supercell": int(sum(n) * np.prod(SUPERCELL))}
        if do_est:
            info["frame_estimate_symfc"] = [estimate(src, c) for c in (6.0, 7.0)]
        man["materials"][m] = info
        sh.append("# ---- %s" % m)
        for step, kvs in SETS.items():
            args = []
            for k, v in kvs:
                v = pv if k == "params.POTCAR_VARIANT" else v
                args.append('--set "%s=%s"' % (k, v))
            sh.append('autozt -tt kl-dft-cpu -p "$P/%s" -j %s conf %s' % (m, step, " ".join(args)))
        for step in SETS:
            sh.append('autozt -tt kl-dft-cpu -p "$P/%s" -j %s conf' % (m, step))
        sh.append("")
    for step, kvs in SETS.items():
        man["sets"][step] = {k: ({"value": v or "<per material>", "why": WHY[k]}) for k, v in kvs}
    (out / "conf_set.sh").write_text("\n".join(sh) + "\n", encoding="utf-8")
    (out / "manifest.json").write_text(json.dumps(man, ensure_ascii=False, indent=1),
                                       encoding="utf-8")
    print("[OK] wrote", out)
    for m, i in man["materials"].items():
        line = "%-10s a=%.4f c=%.4f safe=%.2f A  %s" % (m, i["a_A"], i["c_A"],
                                                       i["supercell_safe_cutoff_A"], i["potcar_variant"])
        if do_est:
            line += "  frames(ov3/ov%d): " % OVERSAMPLE + ", ".join(
                "%.0fA %d/%d" % (e["cut3_A"], e["frames_oversample3"],
                                 e["frames_oversample%d" % OVERSAMPLE])
                for e in i["frame_estimate_symfc"])
        print(line)


if __name__ == "__main__":
    main()
