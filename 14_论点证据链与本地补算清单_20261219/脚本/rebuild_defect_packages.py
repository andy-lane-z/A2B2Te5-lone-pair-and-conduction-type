#!/usr/bin/env python3
"""Write corrected defect packages 03_缺陷形成能与PN型数据/<m>.zip from the archived ones.

The archived packages (归档_勿用/20261229_缺陷统计重复计数/数据包/) hold correct formation energies but a Fermi level,
carrier densities and conduction type from statistics that count one site in several charge states.  Here the Fermi
level of every chemical-potential vertex is solved again with exclusive site occupation (recheck_conduction_type.py),
and everything that depends on it is rewritten in the same file formats:
    计算结果/formation_energy_results.json, 全部顶点计算结果.json, 全部顶点缺陷排名.csv
Formation energies at E_F = VBM ("Ef0"), chemical potentials, structures and orbital weights are copied unchanged.
Left out: figures, the figure check and 材料结果说明.html, which show the old Fermi levels.

    python3 14_论点证据链与本地补算清单_20261219/脚本/rebuild_defect_packages.py
"""
import csv
import hashlib
import io
import json
import zipfile

import numpy as np

from recheck_conduction_type import ARCHIVE, KT, MATS, NCV, ROOT, fd_half, sites, solve

OUT = ROOT / "03_缺陷形成能与PN型数据"
P = "计算结果/"
NOTE = "费米能级、载流子浓度和导电类型于 2026-12-29 按位点互斥占据重算；形成能（Ef0）与化学势未改"
README = """本压缩包（2026-12-29 改正版）包含：
1. 结构_旧超胞参考：原始POSCAR（字节未改动），16份。
2. 计算结果：形成能JSON、各顶点结果、全部排名、结构核查、带边轨道权重及校验信息。
3. 图片：四材料带边轨道对照。

改了什么：旧版把每个电荷态的浓度分别封顶在位点密度，同一个位点会被重复计数，平衡费米能级、载流子浓度和导电类型因此
有误。本版按位点互斥占据（一个位点要么没有缺陷，要么处于一个电荷态）重新求解，脚本为
14_论点证据链与本地补算清单_20261219/脚本/rebuild_defect_packages.py。费米能级在 VBM 时的形成能（Ef0）和化学势没有改动。
旧版和旧图在 归档_勿用/20261229_缺陷统计重复计数/，不要引用。

重要：旧结构与形成能计算的超胞大小不匹配，只作同类结构参考。多数顶点的最低形成能为负，超出稀释极限，
导电类型只能定性使用，载流子浓度不要引用。v0、v1是化学势条件，不是结构编号。
"""


def qs(q):
    return "+%d" % q if q > 0 else str(q)


def vertex(d, v):
    """Fermi level, carriers and all defects (sorted by formation energy at that Fermi level) of one vertex."""
    mu, mu0 = v["mu"], d["vertex_summary"][0]["mu"]
    ef, n, p, _ = solve(d, mu, {})
    ef, V, seen, rows = round(float(ef), 5), d["volume_AA3"] * 1e-24, {}, []
    for i, x in d["defects"].items():
        k = seen.get(x["name"], 0)
        seen[x["name"]] = k + 1
        q = sorted(int(c) for c in x["Ef0"])
        e = np.array([x["Ef0"][qs(c)] - sum(a * (mu[s] - mu0[s]) for s, a in x["dn"].items()) + c * ef for c in q])
        dens, top = sites(x["name"], k) / V, max((-e / KT).max(), 0.0)
        w = np.exp(-e / KT - top)
        c = dens * w / (np.exp(-top) + w.sum())
        j = int(e.argmin())
        rows.append(dict(id=i, name=x["name"], q=q[j], Ef=float(e[j]), all={qs(a): round(float(b), 6) for a, b in zip(q, e)},
                         conc=float(c.sum()), q_avg=float((c * q).sum() / c.sum()) if c.sum() else 0.0,
                         ionized=float((c * np.abs(q)).sum()), full=bool(c.sum() >= 0.5 * dens)))
    n, p = (float(NCV * 0.2 ** 1.5 * fd_half(x)) for x in ((ef - d["E_gap"]) / KT, -ef / KT))
    return ef, n, p, sorted(rows, key=lambda r: r["Ef"])


def rebuild(m):
    z = zipfile.ZipFile(ARCHIVE / (m + ".zip"))
    d, old = (json.loads(z.read(P + f)) for f in ("formation_energy_results.json", "全部顶点计算结果.json"))
    rank, summary = [], []
    for v, o in zip(d["vertex_summary"], old, strict=True):
        ef, n, p, r = vertex(d, v)
        t = "p" if p > n else "n"
        top = sorted(r, key=lambda x: -x["conc"])[:6]
        v.update(E_F_eq=ef, carrier_type=t + " 型", n0_cm3=n, p0_cm3=p,
                 dominant_defect="%s(q=%s, E_f=%.3f eV)" % (r[0]["name"], qs(r[0]["q"]), r[0]["Ef"]),
                 top_concentration=[dict(defect=x["name"], conc="%.1e%s" % (x["conc"], "(稀释失效)" if x["full"] else ""),
                                         q_avg=round(x["q_avg"], 2), ionized_cm3=x["ionized"]) for x in top])
        low = [dict(defect_id=x["id"], name=x["name"], q_min=x["q"], formation_energy_eV=round(x["Ef"], 6),
                    all_charge_energies_eV=x["all"]) for x in r[:2]]
        rec = d["defects"][r[0]["id"]]
        same = r[0]["id"] == o["minimum_defect"]["defect_id"]
        o.update(E_F_eq_relative_VBM_eV=ef, minimum_defect=low[0], second_lowest=low[1],
                 minimum_defect_counts=rec["counts"], minimum_defect_natoms=sum(rec["counts"].values()),
                 gap_to_second_eV=round(r[1]["Ef"] - r[0]["Ef"], 6), carrier_type_model=t, n_cm3=n, p_cm3=p,
                 p_over_n=p / n, source_vertex_record=v, source_defect_record=rec)
        assert same, (m, v["vertex"], "lowest defect changed: old_reference_structures would not fit")
        o["warnings"] = [NOTE] + [w for w in o["warnings"] if "沿用已有模型" not in w]
        rank += [[m, v["vertex"], k + 1, x["id"], x["name"], x["q"], round(x["Ef"], 6), ef, n, p, json.dumps(v["mu"])]
                 for k, x in enumerate(r)]
        summary.append((m, v["vertex"], t, ef, r))
    v0 = d["vertex_summary"][0]
    d.update({k: v0[k] for k in ("E_F_eq", "dominant_defect", "carrier_type") if k in d})
    if "carrier_density_cm3" in d:
        d["carrier_density_cm3"] = {"n0": v0["n0_cm3"], "p0": v0["p0_cm3"]}
    d["statistics"] = NOTE
    new = {P + "formation_energy_results.json": json.dumps(d, ensure_ascii=False, indent=2).encode()}
    sha = hashlib.sha256(new[P + "formation_energy_results.json"]).hexdigest()
    for o in old:
        o["source_sha256"] = sha
    new[P + "全部顶点计算结果.json"] = json.dumps(old, ensure_ascii=False, indent=2).encode()
    f = io.StringIO()
    w = csv.writer(f)
    w.writerow("material,vertex,rank,defect_id,defect,q,Ef_eV,EF_eq_eV,n_cm3,p_cm3,mu".split(","))
    w.writerows(rank)
    new[P + "全部顶点缺陷排名.csv"] = f.getvalue().encode("utf-8-sig")
    new["文件说明.txt"] = README.encode()
    drop = ("材料结果说明.html", P + "形成能图核验.json", P + "数据校验.json")
    keep = {i: z.read(i) for i in z.namelist() if i not in drop and not (i.startswith("图片/") and "带边轨道" not in i)}
    keep.update(new)
    keep[P + "数据校验.json"] = json.dumps(
        {"sha256": {k: hashlib.sha256(b).hexdigest() for k, b in keep.items()}, "vertex_count": len(old), "note": NOTE},
        ensure_ascii=False, indent=2).encode()
    with zipfile.ZipFile(OUT / (m + ".zip"), "w", zipfile.ZIP_DEFLATED) as out:
        for k, b in keep.items():
            i = zipfile.ZipInfo(k, (2026, 12, 29, 0, 0, 0))
            i.compress_type = zipfile.ZIP_DEFLATED
            out.writestr(i, b)
    return summary


if __name__ == "__main__":
    for m in MATS:
        for m, v, t, ef, r in rebuild(m):
            don = max((x for x in r if x["q_avg"] > 0), key=lambda x: x["conc"] * x["q_avg"])
            acc = min((x for x in r if x["q_avg"] < 0), key=lambda x: x["conc"] * x["q_avg"])
            print("%s v%d  %s  E_F %+.3f  lowest %-6s %+.3f  main donor %-6s %.1e  main acceptor %-6s %.1e" % (
                m, v, t, ef, r[0]["name"], r[0]["Ef"], don["name"], don["conc"] * don["q_avg"], acc["name"], -acc["conc"] * acc["q_avg"]))
