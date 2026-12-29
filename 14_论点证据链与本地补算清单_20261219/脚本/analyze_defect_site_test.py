#!/usr/bin/env python3
"""
Analysis of task L4-1 (本地补算任务单 第九节): off-centring and site energetics of A on the B site,
against isovalent substituents without a lone pair.

Reads 14_…/输入_L4-1缺陷位点/manifest.json (written by make_defect_site_test.py) and the results in
13_孤对冻结畸变与轨道COHP_20261219/14_缺陷位点因果检验/<m>/<run>/:
    relax/CONTCAR, relax/OSZICAR        relaxation (LREAL = Auto)
    sp/OUTCAR.gz                        single point on that CONTCAR (LREAL = .FALSE.); energies come from here
    sp/ELFCAR.gz                        optional; needed for the ELF columns
Runs that are missing are skipped.

Per run
  delta_c   shift of the substituent from the centroid of its six Te along the outward c axis (A); on the
            B site > 0 means toward the terminal Te1, as the host B; on the A site > 0 means toward Te2
  delta_ab  in-plane part of the same shift (A)
  bonds     three shortest and three longest of the six cation-Te distances (A)
  dELF_t    ELF(r0 - t c_out) - ELF(r0 + t c_out) through the substituent, t = 1.0 / 1.2 A and the maximum
            over 0.45-1.7 A; same sign as 图_孤对主线 d (> 0: more ELF on the inner side, i.e. the Te2 side
            on the B site)
Per compound (lowest-energy start of every defect; ΔE between starts is reported)
  ddE_2plus = [E(A_B) - E_bulk] - [E(Cd_B) - E(Cd_A)]     < 0: A moves from the A to the B site more
              easily than Cd does
  ddE_3plus = [E(B_A) - E_bulk] - [E(In_A) - E(In_B)]     > 0: B leaves the B site less easily than In does
  (with Sr, Ca / La, Y in place of Cd / In when those optional runs exist). Chemical potentials cancel in each
  difference, and so do the carriers: A_B and Cd_B both leave one hole, B_A and In_A both add one
  electron, Cd_A and In_B are isovalent.  [2026-12-30: not true for In_A, which keeps its s2 pair and leaves a hole;
  ddE_3plus_In is therefore not usable, see check_control_valence.py.  Y and La are fine.]  Neutral cells only; no finite-size correction is needed for
  these differences at the level of the 0.1 eV threshold used below.

    python 14_论点证据链与本地补算清单_20261219/脚本/analyze_defect_site_test.py .
    python 14_论点证据链与本地补算清单_20261219/脚本/analyze_defect_site_test.py . --dry-run   # inputs only

Writes 14_…/结果/11_缺陷位点因果检验_逐个计算.csv, 11_缺陷位点因果检验_汇总.csv and
11_缺陷位点因果检验.json (with --dry-run: prints the starting geometry and writes nothing).
"""
import csv
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

argv = sys.argv[1:]
DRY = "--dry-run" in argv
opt = {argv[i]: argv[i + 1] for i in range(len(argv) - 1) if argv[i] in ("--results", "--out")}
args = [a for i, a in enumerate(argv) if not a.startswith("--") and (i == 0 or argv[i - 1] not in opt)]
ROOT = Path(args[0] if args else ".").resolve()
L13 = ROOT / "13_孤对冻结畸变与轨道COHP_20261219"
INP = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-1缺陷位点"
RES = Path(opt.get("--results", L13 / "14_缺陷位点因果检验")).resolve()        # --results: other location
OUTD = Path(opt.get("--out", ROOT / "14_论点证据链与本地补算清单_20261219/结果")).resolve()

sys.argv = [sys.argv[0], str(ROOT)]
spec = importlib.util.spec_from_file_location("ael", L13 / "02_能量与ELF/脚本/analyze_energy_elf.py")
ael = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ael)

T = np.round(np.arange(0.45, 1.7001, 0.05), 3)
FAMILY = {"Sn", "Sb", "Pb", "Bi", "Te", "In", "Cd", "Sr_sv", "La", "Ca_sv", "Y_sv"}

# decision thresholds (task sheet section 九)
D_OFF = 0.10      # A: "off-centred"
D_CEN = 0.03      # A: "centred"
D_LP = 0.05       # A: lone-pair cation off-centred by at least this much more than the control
E_CUT = 0.10      # eV


def read_struct(p):
    lat, species, counts, fr = ael.read_poscar(p)
    sp = [e for e, c in zip(species, counts) for _ in range(c)]
    return lat, sp, fr


def geometry(lat, sp, fr, i):
    d = fr - fr[i]
    d -= np.round(d)
    cart = d @ lat
    te = [j for j, e in enumerate(sp) if e == "Te"]
    r = np.linalg.norm(cart[te], axis=1)
    near = np.argsort(r)[:6]
    cen = cart[[te[j] for j in near]].mean(axis=0)          # relative to atom i
    shift = -cen
    sign = 1.0 if fr[i, 2] % 1.0 < 0.5 else -1.0              # outward c for this half of the layer
    b = np.sort(r[near])
    return {"delta_c_A": round(float(sign * shift[2]), 4),
            "delta_ab_A": round(float(np.hypot(shift[0], shift[1])), 4),
            "short3_A": round(float(b[:3].mean()), 4), "long3_A": round(float(b[3:].mean()), 4),
            "seventh_Te_A": round(float(np.sort(r)[6]), 3)}, sign


def outcar(p):
    titles, nelect, e0, zval, ions = [], None, None, None, None
    with gzip.open(p, "rt", errors="replace") as f:
        for line in f:
            if "TITEL" in line:
                titles.append(line.split()[3])
            elif "NELECT" in line and nelect is None:
                nelect = float(line.split()[2])
            elif line.strip().startswith("ZVAL") and "mass and valenz" not in line:   # line after "Ionic Valenz"
                zval = [float(x) for x in line.split("=")[1].split()]
            elif "ions per type" in line:
                ions = [int(x) for x in line.split("=")[1].split()]
            elif "energy(sigma->0)" in line:
                e0 = float(line.split("energy(sigma->0)")[1].replace("=", " ").split()[0])
    expect = float(np.dot(zval, ions)) if zval and ions and len(zval) == len(ions) else None
    return titles, nelect, expect, e0


def oszicar_last(p):
    e = n = None
    for line in p.read_text(errors="replace").splitlines():
        if " F=" in line:
            n = int(line.split()[0])
            e = float(line.split("E0=")[1].split()[0])
    return n, e


def elf_cols(d, lat, fr, i, sign):
    f = d / "sp/ELFCAR.gz"
    if not f.exists():
        return {}
    elat, _, _, arr = ael.read_elf(f)
    elf = ael.ELF(elat, arr)
    r0 = fr[i] @ lat
    c = np.array([0.0, 0.0, sign])
    prof = elf(r0[None, :] - T[:, None] * c) - elf(r0[None, :] + T[:, None] * c)
    k = int(np.argmax(np.abs(prof)))
    return {"dELF_t1.0": round(float(prof[np.where(T == 1.0)[0][0]]), 4),
            "dELF_t1.2": round(float(prof[np.where(T == 1.2)[0][0]]), 4),
            "dELF_max": round(float(prof[k]), 4), "t_at_max_A": float(T[k])}


def per_run(m, name, info):
    d = (INP if DRY else RES) / m / name
    struct = d / "POSCAR" if DRY else d / "relax/CONTCAR"
    if not struct.exists():
        return None
    lat, sp, fr = read_struct(struct)
    row = {"material": m, "run": name, "label": info["label"], "element": info["element"],
           "site": info["site"], "start": info["start"], "required": info["required"]}
    want = info["species_order"]
    got = []
    for e in sp:
        if e not in got:
            got.append(e)
    assert got == want, (m, name, got, want)
    if info["label"] == "bulk":
        for s, key in (("B", "host_B_index"), ("A", "host_A_index")):
            g, _ = geometry(lat, sp, fr, info[key])
            row.update({f"host_{s}_{k}": v for k, v in g.items()})
        i, sign = info["host_B_index"], 1.0
    else:
        i = info["defect_index"]
        assert sp[i] == info["element"], (m, name, sp[i], info["element"])
        g, sign = geometry(lat, sp, fr, i)
        row.update(g)
    if DRY:
        return row
    n, e_relax = oszicar_last(d / "relax/OSZICAR") if (d / "relax/OSZICAR").exists() else (None, None)
    row["relax_ionic_steps"], row["E_relax_eV"] = n, e_relax
    sp_out = d / "sp/OUTCAR.gz"
    if sp_out.exists():
        titles, nelect, expect, e0 = outcar(sp_out)
        row.update({"POTCAR": " ".join(titles), "NELECT": nelect, "NELECT_expected": expect, "E_eV": e0,
                    "POTCAR_ok": set(titles) <= FAMILY and nelect == expect})
    if info["label"] == "bulk":
        for s, key in (("B", "host_B_index"), ("A", "host_A_index")):
            _, sg = geometry(lat, sp, fr, info[key])
            row.update({f"host_{s}_{k}": v for k, v in elf_cols(d, lat, fr, info[key], sg).items()})
    else:
        row.update(elf_cols(d, lat, fr, i, sign))
    return row


def best(rows, label):
    c = [r for r in rows if r["label"] == label and r.get("E_eV") is not None]
    if not c:
        return None, None
    c.sort(key=lambda r: r["E_eV"])
    spread = round(c[-1]["E_eV"] - c[0]["E_eV"], 4) if len(c) > 1 else None
    return c[0], spread


def summary(m, rows, A, B):
    s = {"material": m}
    bulk = next((r for r in rows if r["label"] == "bulk" and r.get("E_eV") is not None), None)
    pick = {}
    for lab in ("A_B", "B_A", "Cd_B", "Cd_A", "In_B", "In_A", "Sr_B", "Sr_A", "La_B", "La_A", "Ca_B", "Ca_A", "Y_B", "Y_A"):
        r, spread = best(rows, lab)
        pick[lab] = r
        if r:
            s[f"{lab}_start"] = r["start"]
            s[f"{lab}_delta_c_A"] = r["delta_c_A"]
            s[f"{lab}_delta_ab_A"] = r["delta_ab_A"]
            s[f"{lab}_dELF_t1.0"] = r.get("dELF_t1.0")
            s[f"{lab}_E_spread_between_starts_eV"] = spread
    if bulk:
        s["host_B_delta_c_A"], s["host_A_delta_c_A"] = bulk["host_B_delta_c_A"], bulk["host_A_delta_c_A"]
        s["host_B_dELF_t1.0"] = bulk.get("host_B_dELF_t1.0")

    def dd(x_b, x_a, host_label, two):
        need = [bulk, pick[host_label], pick[x_b], pick[x_a]]
        if not all(need):
            return None
        h, xb, xa = pick[host_label]["E_eV"], pick[x_b]["E_eV"], pick[x_a]["E_eV"]
        return round((h - bulk["E_eV"]) - ((xb - xa) if two else (xa - xb)), 4)

    s["ddE_2plus_Cd_eV"] = dd("Cd_B", "Cd_A", "A_B", True)
    s["ddE_3plus_In_eV"] = dd("In_B", "In_A", "B_A", False)
    s["ddE_2plus_Sr_eV"] = dd("Sr_B", "Sr_A", "A_B", True)
    s["ddE_3plus_La_eV"] = dd("La_B", "La_A", "B_A", False)
    s["ddE_2plus_Ca_eV"] = dd("Ca_B", "Ca_A", "A_B", True)      # L4-1b, size-matched to Sn
    s["ddE_3plus_Y_eV"] = dd("Y_B", "Y_A", "B_A", False)       # L4-3, second trivalent control

    # geometry verdicts
    ab, cdb, inb = pick["A_B"], pick["Cd_B"], pick["In_B"]
    a_starts = [r for r in rows if r["label"] == "A_B"]
    if ab:
        both = all(r["delta_c_A"] >= D_OFF for r in a_starts) if len(a_starts) > 1 else ab["delta_c_A"] >= D_OFF
        s["G1_A_offcentred_on_B"] = bool(ab["delta_c_A"] >= D_OFF and both)
    if ab and cdb:
        s["G2_A_minus_Cd_on_B_A"] = round(ab["delta_c_A"] - cdb["delta_c_A"], 4)
        s["G2_lone_pair_driven"] = bool(s["G2_A_minus_Cd_on_B_A"] >= D_LP)
        s["G2_site_driven"] = bool(cdb["delta_c_A"] >= 0.7 * ab["delta_c_A"]) if ab["delta_c_A"] > 0 else None
    if bulk and inb:
        s["host_B_minus_In_on_B_A"] = round(bulk["host_B_delta_c_A"] - inb["delta_c_A"], 4)
    if pick["B_A"]:
        s["G3_B_on_A"] = ("off-centred" if abs(pick["B_A"]["delta_c_A"]) >= D_OFF else
                         "centred" if abs(pick["B_A"]["delta_c_A"]) <= D_CEN else "intermediate")
    e2 = s["ddE_2plus_Cd_eV"]
    s["E1_A_on_B_favoured_vs_Cd"] = None if e2 is None else bool(e2 <= -E_CUT)
    e3 = s["ddE_3plus_In_eV"]
    s["E2_B_keeps_B_site_vs_In"] = None if e3 is None else bool(e3 >= E_CUT)
    if all(k in s for k in ("G1_A_offcentred_on_B", "G2_lone_pair_driven")) and e2 is not None:
        if s["G1_A_offcentred_on_B"] and s["G2_lone_pair_driven"] and s["E1_A_on_B_favoured_vs_Cd"]:
            s["wording"] = "causal (if the other required compound agrees)"
        elif s.get("G2_site_driven"):
            s["wording"] = "site-driven off-centring: no lone-pair causal statement"
        elif s["G1_A_offcentred_on_B"]:
            s["wording"] = "A off-centres on B, energy not decisive: keep 'also the site of'"
        else:
            s["wording"] = "keep 'also the site of'"
    return s


def main():
    man = json.loads((INP / "manifest.json").read_text(encoding="utf-8"))
    rows, summ = [], []
    for m, cm in man["compounds"].items():
        r_m = [r for r in (per_run(m, n, info) for n, info in cm["runs"].items()) if r]
        rows += r_m
        if DRY:
            continue
        if r_m:
            summ.append(summary(m, r_m, cm["A"], cm["B"]))
    if DRY:
        keys = ["material", "run", "delta_c_A", "delta_ab_A", "short3_A", "long3_A",
                "host_B_delta_c_A", "host_A_delta_c_A"]
        for r in rows:
            print("  ".join(f"{k}={r[k]}" for k in keys if k in r))
        return
    if not rows:
        print(f"no results under {RES}")
        return
    OUTD.mkdir(exist_ok=True)
    for name, data in (("11_缺陷位点因果检验_逐个计算.csv", rows), ("11_缺陷位点因果检验_汇总.csv", summ)):
        keys = []
        for r in data:
            keys += [k for k in r if k not in keys]
        with open(OUTD / name, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(data)
    (OUTD / "11_缺陷位点因果检验.json").write_text(
        json.dumps({"thresholds": {"off_A": D_OFF, "centred_A": D_CEN, "lone_pair_extra_A": D_LP, "energy_eV": E_CUT},
                    "summary": summ, "runs": rows}, ensure_ascii=False, indent=1), encoding="utf-8")
    for s in summ:
        print(json.dumps(s, ensure_ascii=False))


if __name__ == "__main__":
    main()
