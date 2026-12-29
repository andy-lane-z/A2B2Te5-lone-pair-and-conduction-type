#!/usr/bin/env python3
"""
SOC check of task L4-3: S_host, S_La and D = S_host - S_La from 13_…/18_阳离子互换/<m>/<run>/sp_soc/OUTCAR.gz
(inputs: make_cation_swap_soc.py).  Missing runs are skipped.  The rules were fixed before the runs were submitted
(task sheet, 2026-12-30); do not change them.

    python 14_论点证据链与本地补算清单_20261219/脚本/analyze_cation_swap_soc.py .
Writes 14_…/结果/24_阳离子互换_SOC.csv and .json.
"""
import csv
import gzip
import json
import re
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
INP = ROOT / "14_论点证据链与本地补算清单_20261219/输入_L4-3_SOC单点"
RES = ROOT / "13_孤对冻结畸变与轨道COHP_20261219/18_阳离子互换"
OUT = ROOT / "14_论点证据链与本地补算清单_20261219/结果"
STORED = {"Sn2Bi2Te5": 0.0967, "Pb2Bi2Te5": 0.1784}       # antisite pair in 03_缺陷形成能与PN型数据 (SOC, other mesh)
D_CUT, S_CUT = 0.10, 0.05


def positions(text):
    b = text.split("position of ions in fractional coordinates (direct lattice)")[1].splitlines()[1:82]
    return [[float(x) for x in l.split()] for l in b]


def read(p):
    t = gzip.open(p, "rt", errors="replace").read()
    g = lambda k: re.search(k + r"\s*=\s*(\S+)", t)[1]
    mag = re.findall(r"number of electron\s+\S+\s+magnetization[ \t]+(-?\d\S*)[ \t]+(-?\d\S*)[ \t]+(-?\d\S*)", t)
    return {"E_eV": float(re.findall(r"energy\(sigma->0\) =\s+(\S+)", t)[-1]), "SOC": g("LSORBIT").strip(".").upper().startswith("T"),
            "potcar": [x.split()[1] for x in re.findall(r"TITEL\s*=(.*)", t)], "NELECT": float(g("NELECT")),
            "ENCUT": float(g("ENCUT")), "IVDW": int(g("IVDW")), "NKPTS": int(g("NKPTS")),
            "electronic_convergence": "aborting loop because EDIFF is reached" in t,
            "max_moment": max(abs(float(x)) for x in mag[-1]) if mag else None, "pos": positions(t)}


def main():
    man = json.loads((INP / "manifest.json").read_text(encoding="utf-8"))["compounds"]
    rows, summ = [], {}
    for m, runs in man.items():
        E = {}
        for run, info in runs.items():
            p = RES / m / run / "sp_soc/OUTCAR.gz"
            if not p.exists():
                continue
            r = read(p)
            want = [[float(x) for x in l.split()[:3]] for l in (INP / m / run / "POSCAR").read_text().splitlines()[8:89]]
            same = max(abs((a - b + 0.5) % 1 - 0.5) for x, y in zip(want, r.pop("pos")) for a, b in zip(x, y)) < 1e-5
            r["usable"] = bool(r["SOC"] and r["potcar"] == info["potcar"] and r["NELECT"] == info["NELECT"] and same
                               and r["ENCUT"] == 370 and r["IVDW"] == 12 and r["NKPTS"] == 32 and r["electronic_convergence"]
                               and (r["max_moment"] is None or r["max_moment"] < 0.05))
            r["potcar"] = " ".join(r["potcar"])
            rows.append({"material": m, "run": run, "E_without_SOC_eV": info["E_without_SOC_eV"], "positions_ok": same, **r})
            if r["usable"]:
                E[run] = (r["E_eV"], info["E_without_SOC_eV"])
        s = {}
        for k, a, b in (("S_host", "swap_host", "bulk"), ("S_La", "swap_La", "La_B")):
            if a in E and b in E:
                s[k + "_SOC_eV"], s[k + "_no_SOC_eV"] = (round(E[a][i] - E[b][i], 4) for i in (0, 1))
        if len(s) == 4:
            s["D_SOC_eV"] = round(s["S_host_SOC_eV"] - s["S_La_SOC_eV"], 4)
            s["D_no_SOC_eV"] = round(s["S_host_no_SOC_eV"] - s["S_La_no_SOC_eV"], 4)
            s["kept"] = s["D_SOC_eV"] >= D_CUT
            s["exchange_with_La_costs_almost_nothing"] = s["S_La_SOC_eV"] <= S_CUT
            s["S_host_SOC_minus_stored_eV"] = round(s["S_host_SOC_eV"] - STORED[m], 4)
        summ[m] = s
    if not rows:
        print("no results under", RES)
        return
    verdict = {"complete": all("D_SOC_eV" in s for s in summ.values()), "kept": [m for m, s in summ.items() if s.get("kept")]}
    with open(OUT / "24_阳离子互换_SOC.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (OUT / "24_阳离子互换_SOC.json").write_text(json.dumps(
        {"thresholds": {"D_eV": D_CUT, "S_La_eV": S_CUT}, "per_material": summ, "verdict": verdict}, ensure_ascii=False, indent=1),
        encoding="utf-8")
    for r in rows:
        print(r["material"], r["run"], r["E_eV"], "usable" if r["usable"] else "NOT USABLE", {k: r[k] for k in
              ("SOC", "potcar", "NELECT", "NKPTS", "electronic_convergence", "positions_ok", "max_moment")})
    for m, s in summ.items():
        print(m, json.dumps(s, ensure_ascii=False))
    print(json.dumps(verdict, ensure_ascii=False))


if __name__ == "__main__":
    main()
