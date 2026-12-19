#!/usr/bin/env python3
"""生成精简交付包：报告 + 图 + 关键数据表 + 说明，三层以内、无过程文件。

  A2B2Te5_交付_<日期>/
    完整分析报告.html     报告单文件（图已内嵌；指向仓库内部文件的链接改为纯文字）
    说明.md
    图/                   每幅图一个文件：有 PDF 用 PDF（矢量），否则 SVG，否则 PNG
    数据/                 6 张 CSV
用法：python3 10_脚本/make_delivery.py <仓库根> <输出目录>
"""
import csv
import io
import json
import re
import shutil
import sys
import zipfile
from datetime import date
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
OUT = Path(sys.argv[2]).resolve() / f"A2B2Te5_交付_{date.today():%Y%m%d}"
if OUT.exists():
    shutil.rmtree(OUT)
(OUT / "图").mkdir(parents=True)
(OUT / "数据").mkdir()
M = ["Sn2Sb2Te5", "Pb2Sb2Te5", "Sn2Bi2Te5", "Pb2Bi2Te5"]

# ---- 报告：仓库内相对链接改为纯文字
s = (ROOT / "01_报告/完整分析报告.html").read_text(encoding="utf-8")
s = re.sub(r'<a href="(?:\.\./)[^"]*">(.*?)</a>', r"\1", s, flags=re.S)
(OUT / "完整分析报告.html").write_text(s, encoding="utf-8")

# ---- 图
fig = ROOT / "02_图表"
stems = {}
for p in sorted(fig.iterdir()):
    if p.is_file() and p.suffix in (".pdf", ".svg", ".png"):
        stems.setdefault(p.stem, []).append(p)
for stem, ps in stems.items():
    pick = sorted(ps, key=lambda p: [".pdf", ".svg", ".png"].index(p.suffix))[0]
    name = re.sub(r"^(\w+?2\w+?2Te5)_\1_", r"\1_", stem)  # 去掉重复的材料名前缀
    shutil.copy2(pick, OUT / "图" / (name + pick.suffix))
for p in sorted((fig / "能带主线").glob("*.svg")):
    shutil.copy2(p, OUT / "图" / p.name.replace("图_", ""))

# ---- 数据
res = ROOT / "13_功函数_slab输入/结果_20261208"
va = json.loads((res / "谷绝对位置.json").read_text(encoding="utf-8"))
rows = []
for m in M:
    sm = va[m]["summary"]; ip = sm["IP"]; ea = -sm["CBM_abs"]
    with zipfile.ZipFile(ROOT / "03_缺陷形成能与PN型数据" / f"{m}.zip") as z:
        rec = json.load(io.TextIOWrapper(z.open("计算结果/全部顶点计算结果.json"), encoding="utf-8"))
    for r in rec:
        rows.append({"材料": m, "化学势条件": f"v{r['vertex']}", "最低能缺陷": r["minimum_defect"]["name"],
                     "导电类型": r["carrier_type_model"], "E_F−E_VBM_eV": round(r["E_F_eq_relative_VBM_eV"], 4),
                     "空穴浓度_cm-3": f"{r['p_cm3']:.3e}", "电子浓度_cm-3": f"{r['n_cm3']:.3e}",
                     "电离能IP_eV": round(ip, 4), "电子亲和能EA_eV": round(ea, 4),
                     "功函数Φ_eV": round(ip - r["E_F_eq_relative_VBM_eV"], 4)})
def wcsv(name, rows):
    with open(OUT / "数据" / name, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
wcsv("缺陷_费米能级_功函数.csv", rows)
vrows = []
for m in M:
    sm = va[m]["summary"]
    vrows.append({"材料": m, "价带顶所在谷": sm["VBM_type"], "P谷_k": sm["P_k"], "P谷_eV": sm["P_abs"],
                  "S谷_k": sm["S_k"], "S谷_eV": sm["S_abs"], "S谷A位s占比_%": sm["S_As_pct"],
                  "ΔE_SP_meV": round(sm["dE_SP"] * 1000), "导带底_eV": sm["CBM_abs"],
                  "带隙_meV": round((sm["CBM_abs"] + sm["IP"]) * 1000)})
wcsv("价带谷位置.csv", vrows)
rob = list(csv.DictReader(open(res / "谷移动_对齐稳健性.csv", encoding="utf-8")))
wcsv("取代引起的谷移动.csv", [{"取代": r["direction"], "P谷移动_eV": r["dP_vac"], "S谷移动_eV": r["dS_vac"],
                               "P谷范围_eV": f"{min(float(r[k]) for k in r if k.startswith('dP_')):.3f}~{max(float(r[k]) for k in r if k.startswith('dP_')):.3f}",
                               "S谷范围_eV": f"{min(float(r[k]) for k in r if k.startswith('dS_')):.3f}~{max(float(r[k]) for k in r if k.startswith('dS_')):.3f}",
                               "下沉更多的谷": r["主导谷_稳健"]} for r in rob])
shutil.copy2(ROOT / "07_带边能窗/带边能窗统计.csv", OUT / "数据/带边能窗统计.csv")
shutil.copy2(ROOT / "04_AMSET输运数据/全量输运数据_含平均_两位小数.csv", OUT / "数据/AMSET输运_全量.csv")

# ---- 说明
figs = sorted(p.name for p in (OUT / "图").iterdir())
(OUT / "说明.md").write_text(f"""# A₂B₂Te₅ 孤对电子与导电类型：交付包（{date.today():%Y-%m-%d}）

直接打开 **完整分析报告.html**（单文件，图已内嵌，可离线查看）。

## 图（{len(figs)} 个）
论文用矢量图优先给 PDF，其次 SVG。价带谷能级、ΔE_SP、费米能级与功函数三张为报告第 4 节新图。

## 数据
| 文件 | 内容 |
|---|---|
| 价带谷位置.csv | 四材料 P 谷、S 谷、导带底相对真空的能量，ΔE_SP，价带顶所在谷 |
| 取代引起的谷移动.csv | Sn→Pb、Sb→Bi 时两类谷的移动量及换用不同能量参考的范围 |
| 缺陷_费米能级_功函数.csv | 各化学势条件的最低能缺陷、导电类型、费米能级、载流子浓度、电离能、电子亲和能、功函数 |
| 带边能窗统计.csv | 价带顶/导带底 1–100 meV 能窗内的轨道成分 |
| AMSET输运_全量.csv | 四材料不同浓度、温度下的电导率、Seebeck、迁移率 |

符号：IP 电离能，EA 电子亲和能，Φ 功函数，ΔE_SP = E(S 谷) − E(P 谷)。能量单位 eV，相对真空。

## 未包含
计算原始输出、脚本、审查记录与 SHA256 清单都在仓库分支 claude/tender-pasteur-4ga2t4 中；报告里指向这些文件的链接已改为纯文字。
""", encoding="utf-8")
print(OUT)
for p in sorted(OUT.rglob("*")):
    if p.is_file():
        print(f"{p.stat().st_size/1e6:7.2f} MB  {p.relative_to(OUT)}")
