#!/usr/bin/env python3
"""在仓库内重跑最终审查并刷新 SHA256 清单（2026-12-09 起）。

与 final_audit.py 的关系：直接调用 final_audit.run，检查项不变；只做三处适配——
  1. 跳过 audit_sharing（共享矩阵输入未变，其输出 共享与局域化审查.json 保留原值）；
  2. 文件清单只覆盖原交付范围（01–10 号目录 + 导航 README），不扫描 .git、
     A2B2Te5_SOC_dense、11_/12_/13_ 等由各自清单管理的目录；路径沿用原清单的反斜杠写法；
  3. 追加一项检查：报告第 4.1 节表 15/16（id=valley-table / valley-shift-table）逐格对
     13_功函数_slab输入/结果_20261208 的谷绝对位置.json 与 谷移动_对齐稳健性.csv。
另外生成 发布清单_20261209.json，覆盖 2026-10-18 清单之后新增或变更、不在 09 清单范围内的文件。
用法：python3 10_脚本/refresh_audit.py <仓库根>
"""
import ast
import csv
import hashlib
import html
import json
import sys
import types
from datetime import date
from pathlib import Path, PureWindowsPath

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path.insert(0, str(ROOT / "10_脚本"))
sys.modules["audit_sharing"] = types.SimpleNamespace(run=lambda D: None)
import final_audit  # noqa: E402
from bs4 import BeautifulSoup  # noqa: E402

AUDIT = ROOT / "09_审查"
SCOPE = ["01_报告", "02_图表", "03_缺陷形成能与PN型数据", "04_AMSET输运数据", "05_SOC_AMSET补算",
         "06_COGITO成键分析与COHP", "07_带边能窗", "08_介电复核", "09_审查", "10_脚本",
         "README_文档导航与数据溯源.md"]


def win(p):
    return str(PureWindowsPath(*p.relative_to(ROOT).parts))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def in_scope(p):
    rel = p.relative_to(ROOT).parts
    return bool(rel) and rel[0] in SCOPE and "__pycache__" not in rel


# 原清单在 Windows 上生成，记录里的 path 用反斜杠；在 POSIX 上读取时转换（不改数据文件）
import os
if os.sep == "/":
    _jl = json.loads
    def _norm(o):
        if isinstance(o, dict):
            return {k: (v.replace("\\", "/") if k == "path" and isinstance(v, str) else _norm(v)) for k, v in o.items()}
        if isinstance(o, list):
            return [_norm(x) for x in o]
        return o
    final_audit.json = types.SimpleNamespace(loads=lambda *a, **k: _norm(_jl(*a, **k)), dumps=json.dumps)

# ---- 1. 原审查（rglob 限定在原交付范围）
_orig_rglob = Path.rglob
def _scoped_rglob(self, pattern):
    for p in _orig_rglob(self, pattern):
        if self.resolve() != ROOT or in_scope(p):
            yield p
Path.rglob = _scoped_rglob
try:
    final_audit.run(ROOT)
finally:
    Path.rglob = _orig_rglob

# ---- 2. 追加：第 4.1 节两张表
res = ROOT / "13_功函数_slab输入/结果_20261208"
va = json.loads((res / "谷绝对位置.json").read_text(encoding="utf-8"))
rob = {r["direction"]: r for r in csv.DictReader(open(res / "谷移动_对齐稳健性.csv", encoding="utf-8"))}
soup = BeautifulSoup((ROOT / "01_报告/完整分析报告.html").read_text(encoding="utf-8"), "html.parser")
cells = lambda i: [[x.get_text(" ", strip=True) for x in r.find_all("td")] for r in soup.find(id=i).find_all("tr")[1:]]
f3 = lambda x: f"{x:.3f}".replace("-", "−")
f2 = lambda x: f"{x:.2f}".replace("-", "−")
sg = lambda x: f"{x:+.0f}".replace("-", "−")
name = {"Sn₂Sb₂Te₅": "Sn2Sb2Te5", "Pb₂Sb₂Te₅": "Pb2Sb2Te5", "Sn₂Bi₂Te₅": "Sn2Bi2Te5", "Pb₂Bi₂Te₅": "Pb2Bi2Te5"}
n = 0
for row in cells("valley-table"):
    v = va[name[row[0]]]; s = v["summary"]
    S = next(x for x in v["valleys"]["VB"] if x["type"] == "S")
    P = next(x for x in v["valleys"]["VB"] if x["type"] == "P")
    assert row[1] == f3(s["IP"]) and row[2] == f3(-s["CBM_abs"]), row
    assert row[3] == f"{(s['CBM_abs'] + s['IP']) * 1000:.0f}", row
    assert f3(P["E_abs_vac"]) in row[4] and f3(S["E_abs_vac"]) in row[5], row
    assert row[6] == sg(round(s["dE_SP"] * 1000)), row
    assert row[7].startswith(s["VBM_type"]), row
    n += 9
for row in cells("valley-shift-table"):
    r = rob[row[0]]
    assert row[1].split()[0] == f2(float(r["dP_vac"])) and row[2].split()[0] == f2(float(r["dS_vac"])), row
    assert row[4].startswith(r["主导谷_稳健"]), row
    n += 4
# 第 4.2 节表 17/18：由 workfunction_section 的数据重算后逐格比较
import workfunction_section as wfs
for row in cells("workfunction-table"):
    d = wfs.D[name[row[0]]]; ph = [v["phi"] for v in d["verts"]]
    assert row[1] == f3(d["IP"]) and row[2] == f3(d["EA"]), row
    assert row[4] == f"{f2(min(ph))} – {f2(max(ph))}", row
    assert row[5] == f3(d["IP_pbe"]) and row[6] == f3(d["phi_slab"]), row
    n += 6
for row in cells("workfunction-vertex-table"):
    v = next(x for x in wfs.D[name[row[0]]]["verts"] if f"v{x['v']}" == row[1])
    assert row[2] == v["t"] and row[4] == f3(v["phi"]), row
    assert abs(d_ip := wfs.D[name[row[0]]]["IP"] - v["ef"] - v["phi"]) < 1e-9
    n += 3
extra = dict(check="第4.1–4.2节表15–18对谷位置、对齐稳健性与功函数结果", passed=True, tables=4, cells=n)
fin = json.loads((AUDIT / "最终审查.json").read_text(encoding="utf-8"))
fin["checks"].append(extra)
fin["refreshed"] = dict(date=str(date.today()), script="10_脚本/refresh_audit.py",
                        note="final_audit.run 原检查全部重跑；audit_sharing 未重跑（输入未变）；新增第4.1–4.2节表格检查。")
(AUDIT / "最终审查.json").write_text(json.dumps(fin, ensure_ascii=False, indent=2), encoding="utf-8")
h = (AUDIT / "最终审查报告.html").read_text(encoding="utf-8")
row = "<tr><td>" + html.escape(extra["check"]) + "</td><td>" + html.escape(json.dumps({k: v for k, v in extra.items() if k != "check"}, ensure_ascii=False)) + "</td></tr>"
h = h.replace("</table>", row + "</table>", 1)
h = h.replace("<h2>数值链审查</h2>", f"<p>刷新：{date.today()}，由 10_脚本/refresh_audit.py 重跑（共享矩阵审查沿用原结果）。</p><h2>数值链审查</h2>", 1)
(AUDIT / "最终审查报告.html").write_text(h, encoding="utf-8")

# ---- 3. 09 清单（最后算，包含上面刚写的审查文件）
listing = [{"path": win(p), "bytes": p.stat().st_size, "sha256": sha(p)}
           for p in sorted(_orig_rglob(ROOT, "*"))
           if p.is_file() and in_scope(p) and p != AUDIT / "文件SHA256.json"]
(AUDIT / "文件SHA256.json").write_text(json.dumps(
    {"algorithm": "sha256", "excluded": ["09_审查/文件SHA256.json"], "scope": SCOPE,
     "generated": str(date.today()), "file_count": len(listing), "files": listing},
    ensure_ascii=False, indent=2))

# ---- 4. 新发布清单（10-18 清单之后新增/变更、09 清单范围外）
NEW = ["12_能带绘图_20261021", "13_功函数_slab输入", "README_文档导航与数据溯源.md"]
files = []
for top in NEW:
    P = ROOT / top
    for p in ([P] if P.is_file() else sorted(_orig_rglob(P, "*"))):
        if p.is_file() and "__pycache__" not in p.parts:
            files.append({"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size, "sha256": sha(p)})
links, broken = 0, []
for p in [ROOT / "README_文档导航与数据溯源.md"] + sorted(_orig_rglob(ROOT / "13_功函数_slab输入", "*.md")):
    import re
    for t in re.findall(r"\]\(([^)#]+)", p.read_text(encoding="utf-8")):
        if "://" in t:
            continue
        links += 1
        if not (p.parent / t).exists():
            broken.append([p.relative_to(ROOT).as_posix(), t])
syntax = {}
for p in sorted(_orig_rglob(ROOT / "13_功函数_slab输入/脚本", "*.py")) + [ROOT / "10_脚本/band_mainline_section.py", ROOT / "10_脚本/workfunction_section.py", ROOT / "10_脚本/refresh_audit.py"]:
    ast.parse(p.read_text(encoding="utf-8")); syntax[p.relative_to(ROOT).as_posix()] = "PASS"
manifest = {
    "date": str(date.today()),
    "supersedes_entries_in": "发布清单_20261018.json（其中 README_文档导航与数据溯源.md 的 SHA256 已过期，以本清单为准）",
    "included": NEW,
    "also_changed_but_listed_in": {"09_审查/文件SHA256.json": ["01_报告/完整分析报告.html（第4节新增4.1 价带谷主线与4.2 功函数，第7节改写）",
                                                         "02_图表/能带主线/", "10_脚本/band_mainline_section.py", "10_脚本/workfunction_section.py", "10_脚本/refresh_audit.py"]},
    "new_DFT_executed": True,
    "new_DFT_note": "13_功函数_slab输入：四材料 slab（PBE+SOC）与体相 PBE+SOC/HSE06+SOC 单点，在外部集群计算；仓库只收录输入、后处理结果与脚本，原始 LOCPOT/OUTCAR 不入库。",
    "verification": {"markdown_local_links_checked": links, "broken_links": broken,
                     "python_syntax": syntax, "final_audit": "09_审查/最终审查.json"},
    "files": files,
}
(ROOT / "发布清单_20261209.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"checks": len(fin["checks"]), "status": fin["status"], "inventory_09": len(listing) + 1,
                  "manifest_files": len(files), "broken_links": broken}, ensure_ascii=False))
