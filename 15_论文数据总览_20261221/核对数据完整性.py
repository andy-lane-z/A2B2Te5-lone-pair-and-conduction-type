#!/usr/bin/env python3
"""Check the paper data index against the repository.

    python 15_论文数据总览_20261221/核对数据完整性.py            # check only
    python 15_论文数据总览_20261221/核对数据完整性.py --write-md # also regenerate 数据目录.md

Checks
  1. every path in 数据清单.csv exists in git (status 预留 may be missing: reported, not an error);
  2. every source / script path in 关键数值.csv exists;
  3. every tracked file is covered by at least one 数据清单 entry (nothing unindexed);
  4. keys in 关键数值.csv that name a 数据清单 entry point to a real entry.

Path syntax in the CSVs: several paths separated by " ; ".  <m> expands to the
four compounds.  A path ending in "/" is a folder; a path with * or ? is a glob
(fnmatch, * also crosses "/"); anything else is a file or a folder.
Needs only the Python standard library and git.  Exit code 1 on any error.
"""
import csv
import fnmatch
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MATS = ["Sn2Sb2Te5", "Sn2Bi2Te5", "Pb2Sb2Te5", "Pb2Bi2Te5"]
STATUS = {
    "主线": "主线一句话、段落或主图直接引用",
    "正文": "正文或 SI 可用，按“注意”列的限定写",
    "待定": "已有数据，数值等本地结果（L4-0 / L4-2 / L5）再定",
    "预留": "本地结果的落点，尚未入库",
    "原始": "原始数据、输入或溯源，不直接引用",
    "背景": "不在主线，作背景、SI 候选或旧报告",
    "停用": "已被取代或审计判为不可引用，不要引用",
}


def tracked():
    out = subprocess.run(
        ["git", "-c", "core.quotepath=off", "ls-files", "-z"],
        cwd=ROOT, check=True, capture_output=True).stdout
    return [p for p in out.decode("utf-8").split("\0") if p]


def expand(field):
    pats = []
    for p in (x.strip() for x in field.split(";")):
        if not p:
            continue
        pats.extend([p.replace("<m>", m) for m in MATS] if "<m>" in p else [p])
    return pats


def matches(pat, files):
    if any(c in pat for c in "*?["):
        return [f for f in files if fnmatch.fnmatchcase(f, pat)]
    if pat.endswith("/"):
        return [f for f in files if f.startswith(pat)]
    return [f for f in files if f == pat or f.startswith(pat + "/")]


def read(name):
    with open(HERE / name, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_md(rows):
    cats = []
    for r in rows:
        if r["类别"] not in cats:
            cats.append(r["类别"])
    L = ["# 数据目录（按论文用途分类）", "",
         "由 `核对数据完整性.py --write-md` 从 `数据清单.csv` 生成，**不要手改本文件**，改 CSV 后重新生成。",
         "文件都留在原位置（脚本、SHA256 清单和本地任务单都按原路径引用），这里只做索引。"
         "`<m>` 代表四个化合物 Sn2Sb2Te5 / Sn2Bi2Te5 / Pb2Sb2Te5 / Pb2Bi2Te5。", "",
         "状态：", ""]
    L += [f"- **{k}**：{v}" for k, v in STATUS.items()]
    slug = lambda c: re.sub(r"[^\w\- ]", "", c.lower()).replace(" ", "-")
    L += ["", "目录：" + " · ".join(f"[{c}](#{slug(c)})" for c in cats), ""]
    for c in cats:
        L += [f"## {c}", "", "| 编号 | 内容 | 路径 | 状态 | 用在 | 复现 | 注意 |", "|---|---|---|---|---|---|---|"]
        for r in rows:
            if r["类别"] != c:
                continue
            paths = "<br>".join(f"`{p.strip()}`" for p in r["路径"].split(";") if p.strip())
            rep = "<br>".join(f"`{p.strip()}`" for p in r["复现"].split(";") if p.strip())
            cells = [r["编号"], r["内容"], paths, r["状态"], r["用在"], rep, r["注意"]]
            L.append("| " + " | ".join(x.replace("|", "\\|").replace("\n", " ") for x in cells) + " |")
        L.append("")
    (HERE / "数据目录.md").write_text("\n".join(L), encoding="utf-8")


def main():
    files = tracked()
    rows = read("数据清单.csv")
    keys = read("关键数值.csv")
    errors, notes = [], []
    covered = set()
    ids = Counter(r["编号"] for r in rows)
    for k, n in ids.items():
        if n > 1:
            errors.append(f"数据清单编号重复：{k}")
    for r in rows:
        if r["状态"] not in STATUS:
            errors.append(f"{r['编号']}: 未知状态 {r['状态']!r}")
        for pat in expand(r["路径"]):
            hit = matches(pat, files)
            covered.update(hit)
            if not hit:
                if r["状态"] == "预留":
                    notes.append(f"{r['编号']}: 预留，尚未入库 → {pat}")
                else:
                    errors.append(f"{r['编号']}: 路径不存在 → {pat}")
        for pat in expand(r["复现"]):
            if not matches(pat, files):
                errors.append(f"{r['编号']}: 复现脚本不存在 → {pat}")
    for k in keys:
        for col in ("来源", "复现"):
            for pat in expand(k.get(col, "")):
                if not matches(pat, files):
                    errors.append(f"关键数值 {k['编号']}: {col} 不存在 → {pat}")
        for ref in (x.strip() for x in k.get("清单编号", "").split(";")):
            if ref and ref not in ids:
                errors.append(f"关键数值 {k['编号']}: 清单编号 {ref} 不在 数据清单.csv")
    unc = [f for f in files if f not in covered]
    by_dir = defaultdict(list)
    for f in unc:
        by_dir[f.split("/")[0]].append(f)

    print(f"仓库文件 {len(files)} 个；数据清单 {len(rows)} 条，覆盖 {len(covered)} 个；关键数值 {len(keys)} 条")
    print("状态：" + "，".join(f"{s} {n}" for s, n in Counter(r['状态'] for r in rows).items()))
    for n in notes:
        print("  " + n)
    if unc:
        errors.append(f"有 {len(unc)} 个文件没有被任何条目覆盖")
        for d, fs in sorted(by_dir.items()):
            print(f"  未覆盖 {d}: {len(fs)} 个，例如 {fs[0]}")
    for e in errors:
        print("错误：" + e)
    if "--write-md" in sys.argv:
        write_md(rows)
        print("已写 数据目录.md")
    print("通过" if not errors else f"未通过（{len(errors)} 项）")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
