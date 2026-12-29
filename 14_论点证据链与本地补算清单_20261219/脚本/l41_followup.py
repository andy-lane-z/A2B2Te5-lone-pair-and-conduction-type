#!/usr/bin/env python3
"""L4-1 follow-up reading (2026-12-20).  Reads only the local results table
14_…/结果/11_缺陷位点因果检验_逐个计算.csv (not modified) and adds what the G1/G2/E1/E2
rules of the task sheet did not look at:

  1. The ELF 2x2 test: lone-pair lobe (dELF along c through the cation) for
       s2 cation on B   : host B, A_B
       s2 cation on A   : host A, B_A
       non-s2 on B      : Cd_B, In_B, Sr_B, La_B
       non-s2 on A      : Cd_A, In_A, Sr_A
     classed against the host-B value of the same compound:
       lobe >= 0.5 x host B; none if |ratio| <= 0.2; partial 0.2-0.5 with the host sign;
       "opposite sign" below -0.2 (not a lobe on the long-bond side).
  2. Off-centring versus size.  Size proxy = mean of the three short and three long
     cation-Te bonds after relaxation.  G2 in the task sheet compared A_B with Cd_B only;
     Cd and In come out smaller than the host cation, Sr and La larger or equal.
  3. Site preferences behind the mu-free combinations:
       P(X) = E(X on B) - E(X on A) for divalent X   (P(A) = E(A_B) - E(bulk))
       Q(Y) = E(Y on A) - E(Y on B) for trivalent Y  (Q(B) = E(B_A) - E(bulk))
     so ddE2+(X) = P(A) - P(X) and ddE3+(Y) = Q(B) - Q(Y).  The lowest-energy start is used.

Writes 14_…/结果/14_L4-1补充判读.csv and .json.
Usage: python 14_论点证据链与本地补算清单_20261219/脚本/l41_followup.py [repo_root]
"""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
RES = ROOT / "14_论点证据链与本地补算清单_20261219/结果"
S2 = {"Sn", "Pb", "Sb", "Bi"}
HOST = {"Sn2Sb2Te5": ("Sb", "Sn"), "Sn2Bi2Te5": ("Bi", "Sn"), "Pb2Sb2Te5": ("Sb", "Pb"), "Pb2Bi2Te5": ("Bi", "Pb")}
LOBE, NONE = 0.5, 0.2


def f(x):
    return float(x) if x not in ("", None) else None


def main():
    rows = list(csv.DictReader(open(RES / "11_缺陷位点因果检验_逐个计算.csv", encoding="utf-8-sig")))
    out, summ = [], {}
    for m in dict.fromkeys(r["material"] for r in rows):
        R = [r for r in rows if r["material"] == m]
        bulk = [r for r in R if r["run"] == "bulk"][0]
        Bel, Ael = HOST[m]
        E = {}
        for r in R:
            key = r["run"].split("@")[0]
            if f(r["E_eV"]) is not None and (key not in E or f(r["E_eV"]) < E[key][0]):
                E[key] = (f(r["E_eV"]), r)
        # ---- one entry per (cation, site), lowest-energy start
        ent = [dict(cation=Bel, site="B", kind="host", s2=True, delta_c=f(bulk["host_B_delta_c_A"]),
                    mean_bond=(f(bulk["host_B_short3_A"]) + f(bulk["host_B_long3_A"])) / 2,
                    dELF_t1=f(bulk["host_B_dELF_t1.0"]), dELF_t12=f(bulk["host_B_dELF_t1.2"])),
               dict(cation=Ael, site="A", kind="host", s2=True, delta_c=f(bulk["host_A_delta_c_A"]),
                    mean_bond=(f(bulk["host_A_short3_A"]) + f(bulk["host_A_long3_A"])) / 2,
                    dELF_t1=f(bulk["host_A_dELF_t1.0"]), dELF_t12=f(bulk["host_A_dELF_t1.2"]))]
        for key, (en, r) in sorted(E.items()):
            if key == "bulk":
                continue
            el = {"A_B": Ael, "B_A": Bel}.get(key, key.split("_")[0])
            ent.append(dict(cation=el, site=key.split("_")[1], kind=key, s2=el in S2, delta_c=f(r["delta_c_A"]),
                            mean_bond=(f(r["short3_A"]) + f(r["long3_A"])) / 2,
                            dELF_t1=f(r["dELF_t1.0"]), dELF_t12=f(r["dELF_t1.2"]), start=r["start"]))
        ref = ent[0]["dELF_t1"]
        for e in ent:
            ratio = e["dELF_t1"] / ref
            e["dELF_over_hostB"] = round(ratio, 3)
            e["lobe"] = ("lobe" if ratio >= LOBE else "none" if abs(ratio) <= NONE
                         else "partial" if ratio > 0 else "opposite sign")
            e["mean_bond_minus_hostB"] = round(e["mean_bond"] - ent[0]["mean_bond"], 4)
            out.append(dict(material=m, **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in e.items()}))
        # ---- 2x2 verdict
        cell = lambda s2, site: [e for e in ent if e["s2"] == s2 and e["site"] == site]
        s2B, s2A, nB, nA = cell(True, "B"), cell(True, "A"), cell(False, "B"), cell(False, "A")
        factorial = dict(
            s2_on_B=[(e["kind"], e["lobe"]) for e in s2B], s2_on_A=[(e["kind"], e["lobe"]) for e in s2A],
            non_s2_on_B=[(e["kind"], e["lobe"]) for e in nB], non_s2_on_A=[(e["kind"], e["lobe"]) for e in nA])
        clean = all(e["lobe"] == "lobe" for e in s2B) and all(e["lobe"] == "none" for e in s2A + nA) \
            and all(e["lobe"] != "lobe" for e in nB)
        # ---- energies
        Eb = E["bulk"][0]
        g = lambda k: E[k][0] if k in E else None
        P = {Ael: g("A_B") - Eb} if "A_B" in E else {}          # not run in the second batch of L4-1b
        for X in ("Cd", "Sr", "Ca"):
            if g(f"{X}_B") is not None and g(f"{X}_A") is not None:
                P[X] = g(f"{X}_B") - g(f"{X}_A")
        Q = {Bel: g("B_A") - Eb} if "B_A" in E else {}
        for Y in ("In", "La", "Y"):
            if g(f"{Y}_A") is not None and g(f"{Y}_B") is not None:
                Q[Y] = g(f"{Y}_A") - g(f"{Y}_B")
        # ---- size-matched off-centring (|mean bond - that of the s2 cation on B| <= 0.05 A)
        sm = {}
        for e in nB:
            for s in s2B:
                if abs(e["mean_bond"] - s["mean_bond"]) <= 0.05:
                    sm.setdefault(e["kind"], []).append(
                        dict(vs=s["kind"], d_bond=round(e["mean_bond"] - s["mean_bond"], 3),
                             delta_c_s2=s["delta_c"], delta_c_non_s2=e["delta_c"]))
        summ[m] = dict(
            expression_2x2=factorial, expression_needs_s2_and_B_site=bool(clean),
            offcentring_on_B=sorted(((e["kind"], e["cation"], round(e["delta_c"], 3), round(e["mean_bond"], 3))
                                     for e in s2B + nB), key=lambda t: t[3]),
            size_matched_pairs=sm,
            P_divalent_B_minus_A_eV={k: round(v, 4) for k, v in P.items()},
            Q_trivalent_A_minus_B_eV={k: round(v, 4) for k, v in Q.items()},
            ddE2plus_eV={k: round(P[Ael] - v, 4) for k, v in P.items() if k != Ael and Ael in P},
            ddE3plus_eV={k: round(Q[Bel] - v, 4) for k, v in Q.items() if k != Bel and Bel in Q})
    keys = list(dict.fromkeys(k for r in out for k in r))
    with open(RES / "14_L4-1补充判读.csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    (RES / "14_L4-1补充判读.json").write_text(json.dumps(
        dict(thresholds=dict(lobe=LOBE, none=NONE, size_match_A=0.05), per_material=summ), ensure_ascii=False, indent=1))
    for r in out:
        print(f"{r['material']} {r['kind']:<6} {r['cation']:<2} site {r['site']} s2={r['s2']!s:<5} "
              f"delta_c {r['delta_c']:+.3f}  mean bond {r['mean_bond']:.3f} ({r['mean_bond_minus_hostB']:+.3f})  "
              f"dELF {r['dELF_t1']:+.4f} ({r['dELF_over_hostB']:+.2f} of host B) -> {r['lobe']}")
    print(json.dumps(summ, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
