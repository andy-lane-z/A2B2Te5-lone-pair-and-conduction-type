#!/usr/bin/env python3
"""
Analysis of task L4-3 (本地补算任务单): exchange of one A and one B cation, with and without a lone pair on the B cation.

    S_host = E(swap_host) - E(bulk),  S_X = E(swap_X) - E(X_B),  D = S_host - S_X        (eV per exchanged pair)

Energies come from the single points: swap_* from 13_…/18_阳离子互换/<m>/<run>/, bulk and X_B (lowest start) from
13_…/14_缺陷位点因果检验/<m>/.  Runs that are missing are skipped.  The rules below were fixed before the calculations
were submitted (task sheet, 2026-12-29); do not change them.

    python 14_论点证据链与本地补算清单_20261219/脚本/analyze_cation_swap.py .

Writes 14_…/结果/22_阳离子互换.csv and .json.
"""
import csv
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.argv = [sys.argv[0], str(ROOT)]
spec = importlib.util.spec_from_file_location("l41a", HERE / "analyze_defect_site_test.py")
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)

INP = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-3阳离子互换"
RES = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/18_阳离子互换"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/结果"
D_CUT = 0.10       # eV: the exchange counts as harder with the lone-pair cation
S_CUT = 0.05       # eV: |S_X| below this counts as "costs almost nothing" (kT at 800 K = 0.069 eV)
SIZE = 0.05        # A:  X on the B site against the host B, mean cation-Te distance
MOVED = 1.0        # A:  a swapped atom that ends further than this from its start has left its site


def max_force(p):
    """Largest force in the last TOTAL-FORCE block (eV/A)."""
    L = gzip.open(p, "rt", errors="replace").read().split("TOTAL-FORCE (eV/Angst)")
    if len(L) < 2:
        return None
    F = []
    for l in L[-1].splitlines()[2:]:                    # after the title and the dashed line, up to the closing dashes
        if l.strip().startswith("---"):
            break
        F.append([float(x) for x in l.split()[3:6]])
    return round(float(np.linalg.norm(F, axis=1).max()), 4)


def reference(m, label):
    """(energy, mean cation-Te distance on the B site) of the lowest start of a L4-1 run."""
    man = json.loads((a.INP / "manifest.json").read_text(encoding="utf-8"))["compounds"][m]["runs"]
    c = []
    for name, info in man.items():
        d = a.RES / m / name
        if info["label"] != label or not (d / "sp/OUTCAR.gz").exists():
            continue
        lat, sp, fr = a.read_struct(d / "relax/CONTCAR")
        g, _ = a.geometry(lat, sp, fr, info["host_B_index"] if label == "bulk" else info["defect_index"])
        c.append((a.outcar(d / "sp/OUTCAR.gz")[3], (g["short3_A"] + g["long3_A"]) / 2))
    return min(c) if c else (None, None)


def main():
    man = json.loads((INP / "manifest.json").read_text(encoding="utf-8"))
    runs, summ = [], {}
    for m, cm in man["compounds"].items():
        S, bond = {}, {}
        for name, info in cm["runs"].items():
            d = RES / m / name
            e_ref, bond[info["reference"]] = reference(m, info["reference"])
            if not (d / "sp/OUTCAR.gz").exists():
                continue
            titles, nelect, expect, e = a.outcar(d / "sp/OUTCAR.gz")
            lat, sp, fr = a.read_struct(d / "relax/CONTCAR")
            _, sp0, fr0 = a.read_struct(INP / m / name / "POSCAR")
            assert sp == sp0, (m, name, "species order differs from the input POSCAR")
            row = {"material": m, "run": name, "reference": info["reference"], "E_eV": e, "E_reference_eV": e_ref,
                   "S_eV": None if e_ref is None else round(e - e_ref, 4), "POTCAR": " ".join(titles),
                   "POTCAR_ok": titles == info["potcar"] and nelect == expect, "max_force_sp": max_force(d / "sp/OUTCAR.gz")}
            row["relax_ionic_steps"], row["E_relax_eV"] = a.oszicar_last(d / "relax/OSZICAR")
            for key, i in (("A_on_B", info["A_on_B_index"]), ("on_A", info["on_A_index"])):
                g, sign = a.geometry(lat, sp, fr, i)
                x = fr[i] - fr0[i]
                row.update({f"{key}_element": sp[i], f"{key}_moved_A": round(float(np.linalg.norm((x - np.round(x)) @ lat)), 3),
                            f"{key}_delta_c_A": g["delta_c_A"], f"{key}_mean_bond_A": round((g["short3_A"] + g["long3_A"]) / 2, 4)})
                row.update({f"{key}_{k}": v for k, v in a.elf_cols(d, lat, fr, i, sign).items()})
            row["sites_kept"] = row["A_on_B_moved_A"] < MOVED and row["on_A_moved_A"] < MOVED
            row["usable"] = bool(row["POTCAR_ok"] and row["sites_kept"] and row["S_eV"] is not None)
            runs.append(row)
            if row["usable"]:
                S["host" if name == "swap_host" else "X"] = row["S_eV"]
        X = cm["X"]
        s = {"X": X, "S_host_eV": S.get("host"), "S_X_eV": S.get("X"), "D_eV": None}
        if bond.get("bulk") and bond.get(f"{X}_B"):
            s["X_minus_B_bond_A"] = round(bond[f"{X}_B"] - bond["bulk"], 4)
            s["size_ok"] = abs(s["X_minus_B_bond_A"]) <= SIZE
        if len(S) == 2:
            s["D_eV"] = round(S["host"] - S["X"], 4)
            s["harder_with_lone_pair"] = s["D_eV"] >= D_CUT
            s["exchange_of_X"] = "spontaneous" if S["X"] <= -S_CUT else "almost free" if S["X"] <= S_CUT else "costs energy"
        summ[m] = s
    if not runs:
        print("no results under", RES)
        return
    full = {m: s for m, s in summ.items() if s["D_eV"] is not None and s.get("size_ok")}
    hard = [m for m, s in full.items() if s["harder_with_lone_pair"]]
    order = [m for m in hard if full[m]["exchange_of_X"] != "costs energy" and full[m]["S_host_eV"] > S_CUT]
    verdict = {"compounds_counted": list(full), "harder_with_lone_pair": hard, "order_kept_by_preference": order,
               "order_sentence_allowed": len(order) >= 3, "all_four_harder": len(hard) == 4,
               "report_at_once": [m for m, s in full.items() if s["D_eV"] <= 0]}
    keys = list(dict.fromkeys(k for r in runs for k in r))
    with open(OUT / "22_阳离子互换.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(runs)
    (OUT / "22_阳离子互换.json").write_text(json.dumps(
        {"thresholds": {"D_eV": D_CUT, "S_eV": S_CUT, "size_A": SIZE, "moved_A": MOVED}, "per_material": summ,
         "verdict": verdict, "runs": runs}, ensure_ascii=False, indent=1), encoding="utf-8")
    for r in runs:
        print(r["material"], r["run"], "S = %s eV" % r["S_eV"], "| usable" if r["usable"] else "| NOT USABLE",
              "| POTCAR_ok", r["POTCAR_ok"], "| max force", r["max_force_sp"], "| moved", r["A_on_B_moved_A"], r["on_A_moved_A"])
    for m, s in summ.items():
        print(m, json.dumps(s, ensure_ascii=False))
    print(json.dumps(verdict, ensure_ascii=False))


if __name__ == "__main__":
    main()
