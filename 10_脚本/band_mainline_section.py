#!/usr/bin/env python3
"""报告第 4 节“能带主线”：两类价带谷（S/P）的绝对位置与 ΔE_SP。

读取 13_功函数_slab输入/结果_20261208/ 的 谷绝对位置.json 与 谷移动_对齐稳健性.csv，
生成：
  02_图表/能带主线/图_价带谷能级.svg、图_ΔE_SP.svg
  02_图表/能带主线/能带主线_节选.html   （插入报告用的 HTML 片段：文字 + 两图 + 两表）
图为纯 SVG（无脚本，<title> 提供悬停数值），可离线、可打印。
用法：python3 10_脚本/band_mainline_section.py [仓库根]
"""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
RES = ROOT / "13_功函数_slab输入/结果_20261208"
OUT = ROOT / "02_图表/能带主线"
OUT.mkdir(parents=True, exist_ok=True)

INK, INK2, GRID = "#243747", "#61717e", "#d2dee5"
C_P, C_S = "#257de0", "#f47230"            # 已用 dataviz 校验：CVD ΔE 26.6，橙色对比度 < 3:1 → 全部直接标注 + 表格
NAMES = {"Sn2Sb2Te5": "Sn₂Sb₂Te₅", "Pb2Sb2Te5": "Pb₂Sb₂Te₅", "Sn2Bi2Te5": "Sn₂Bi₂Te₅", "Pb2Bi2Te5": "Pb₂Bi₂Te₅"}
KN = lambda k: k.replace("→", "–")

va = json.loads((RES / "谷绝对位置.json").read_text(encoding="utf-8"))
rob = list(csv.DictReader(open(RES / "谷移动_对齐稳健性.csv", encoding="utf-8")))


def mat(m):
    v = va[m]; s = v["summary"]; A, B = v["A"], v["B"]
    P = next(x for x in v["valleys"]["VB"] if x["type"] == "P")
    S = next(x for x in v["valleys"]["VB"] if x["type"] == "S")
    return dict(m=m, IP=s["IP"], CBM=s["CBM_abs"], Eg=s["CBM_abs"] + s["IP"], P=P["E_abs_vac"], S=S["E_abs_vac"],
                Pk=KN(P["k"]), Sk=KN(S["k"]), Pp=P["comp"][f"{A}-p"] + P["comp"][f"{B}-p"],
                As=S["comp"][f"{A}-s"], Tep=S["comp"]["Te-p"], dSP=round(s["dE_SP"] * 1000), top=s["VBM_type"],
                CB2=s["CB2_minus_CBM"] * 1000, A=A)


M = {m: mat(m) for m in ["Sn2Sb2Te5", "Pb2Sb2Te5", "Sn2Bi2Te5", "Pb2Bi2Te5"]}
f2 = lambda x: f"{x:.2f}".replace("-", "−")
f3 = lambda x: f"{x:.3f}".replace("-", "−")
sg = lambda x, n=0: (f"{x:+.{n}f}").replace("-", "−")


# ------------------------------------------------------------------ 图 A：价带谷能级
def fig_levels():
    W, H = 1000, 500
    x0, x1, yt, yb = 80, 980, 46, 410
    e_hi, e_lo = -4.35, -5.45
    Y = lambda e: yt + (e_hi - e) / (e_hi - e_lo) * (yb - yt)
    cols = {"Sn2Sb2Te5": 215, "Pb2Sb2Te5": 425, "Sn2Bi2Te5": 640, "Pb2Bi2Te5": 850}
    hw = 42
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" '
         f'aria-label="四材料价带 P 谷、S 谷与导带底相对真空的能级图" '
         f'style="width:100%;height:auto;font-family:\'Microsoft YaHei\',sans-serif;font-variant-numeric:tabular-nums">']
    # 网格与轴
    e = -4.4
    while e >= e_lo - 1e-9:
        y = Y(e)
        o.append(f'<line x1="{x0}" x2="{x1}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}" stroke-width="1"/>')
        o.append(f'<text x="{x0-8}" y="{y+4:.1f}" font-size="12" fill="{INK2}" text-anchor="end">{f2(e)}</text>')
        e -= 0.2
    o.append(f'<text x="18" y="{(yt+yb)/2:.0f}" font-size="13" fill="{INK2}" text-anchor="middle" '
             f'transform="rotate(-90 18 {(yt+yb)/2:.0f})">能量（相对真空，eV）</text>')
    # 组标签与分隔
    o.append(f'<line x1="532" x2="532" y1="{yt}" y2="{yb}" stroke="{GRID}" stroke-width="1" stroke-dasharray="3 4"/>')
    for lab, x in (("Sb 系", 320), ("Bi 系", 745)):
        o.append(f'<text x="{x}" y="24" font-size="14" font-weight="bold" fill="{INK}" text-anchor="middle">{lab}</text>')
    # Sn→Pb 连线
    for a, b in (("Sn2Sb2Te5", "Pb2Sb2Te5"), ("Sn2Bi2Te5", "Pb2Bi2Te5")):
        xa, xb = cols[a] + hw, cols[b] - hw
        for key, c, frac, dy in (("P", C_P, 0.6, -7), ("S", C_S, 0.6, 16)):
            ya, yb2 = Y(M[a][key]), Y(M[b][key])
            o.append(f'<line x1="{xa}" y1="{ya:.1f}" x2="{xb}" y2="{yb2:.1f}" stroke="{c}" stroke-width="1.5" stroke-dasharray="5 4" opacity="0.8"/>')
            xm, ym = xa + (xb - xa) * frac, ya + (yb2 - ya) * frac
            d = M[b][key] - M[a][key]
            o.append(f'<text x="{xm:.1f}" y="{ym+dy:.1f}" font-size="12" fill="{INK}" text-anchor="middle" '
                     f'paint-order="stroke" stroke="#fff" stroke-width="4">{key} {sg(d,2)}</text>')
    # 能级
    for m, x in cols.items():
        d = M[m]
        for key, c, lab, dash in (("CBM", INK2, "CBM", ' stroke-dasharray="6 4"'), ("P", C_P, "P 谷", ""), ("S", C_S, "S 谷", "")):
            y = Y(d[key])
            extra = {"P": f'P 谷 {d["Pk"]}，阳离子 p {d["Pp"]:.0f}%',
                     "S": f'S 谷 {d["Sk"]}，{d["A"]}-s {d["As"]:.0f}% / Te-p {d["Tep"]:.0f}%',
                     "CBM": "导带底 Γ"}[key]
            o.append(f'<g><title>{NAMES[m]}：{extra}，{f3(d[key])} eV</title>'
                     f'<line x1="{x-hw}" x2="{x+hw}" y1="{y:.1f}" y2="{y:.1f}" stroke="{c}" stroke-width="4" stroke-linecap="round"{dash}/>'
                     f'<rect x="{x-hw}" y="{y-8:.1f}" width="{2*hw}" height="16" fill="transparent"/></g>')
            star = " ★VBM" if (key == d["top"]) else ""
            if key == "CBM":
                o.append(f'<text x="{x+hw+6}" y="{y+4:.1f}" font-size="12" fill="{INK2}">{lab} {f2(d[key])}</text>')
            else:
                o.append(f'<text x="{x}" y="{y-8:.1f}" font-size="12" fill="{INK}" text-anchor="middle">{lab} {f2(d[key])}{star}</text>')
        o.append(f'<text x="{x}" y="{yb+24}" font-size="14" font-weight="bold" fill="{INK}" text-anchor="middle">{NAMES[m]}</text>')
        o.append(f'<text x="{x}" y="{yb+44}" font-size="12" fill="{INK}" text-anchor="middle">ΔE_SP = {sg(d["dSP"])} meV</text>')
        o.append(f'<text x="{x}" y="{yb+62}" font-size="12" fill="{INK2}" text-anchor="middle">IP {f2(d["IP"])} · E_g {d["Eg"]*1000:.0f} meV</text>')
    # 图例
    lx, ly = 690, H - 6
    o.append(f'<g font-size="12" fill="{INK2}">'
             f'<line x1="{x0}" x2="{x0+24}" y1="{ly-4}" y2="{ly-4}" stroke="{C_P}" stroke-width="4" stroke-linecap="round"/>'
             f'<text x="{x0+30}" y="{ly}">P 谷：Γ 附近阳离子 p 态</text>'
             f'<line x1="{x0+200}" x2="{x0+224}" y1="{ly-4}" y2="{ly-4}" stroke="{C_S}" stroke-width="4" stroke-linecap="round"/>'
             f'<text x="{x0+230}" y="{ly}">S 谷：A-s/Te-p 反键（孤对相关）</text>'
             f'<line x1="{x0+460}" x2="{x0+484}" y1="{ly-4}" y2="{ly-4}" stroke="{INK2}" stroke-width="4" stroke-dasharray="6 4"/>'
             f'<text x="{x0+490}" y="{ly}">导带底</text>'
             f'<text x="{x0+560}" y="{ly}">虚线：Sn→Pb 的移动（eV）　★：价带顶所在谷</text></g>')
    o.append("</svg>")
    return "\n".join(o)


# ------------------------------------------------------------------ 图 B：ΔE_SP 斜率图
def fig_dsp():
    W, H = 640, 400
    x0, x1, yt, yb = 90, 470, 30, 340
    v_hi, v_lo = 150, -420
    Y = lambda v: yt + (v_hi - v) / (v_hi - v_lo) * (yb - yt)
    xs, xb = 170, 400
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" '
         f'aria-label="ΔE_SP 随 A 位和 B 位取代的变化" '
         f'style="width:100%;max-width:{W}px;height:auto;display:block;margin:auto;font-family:\'Microsoft YaHei\',sans-serif;font-variant-numeric:tabular-nums">']
    o.append(f'<rect x="{x0}" y="{yt}" width="{x1-x0}" height="{Y(0)-yt:.1f}" fill="{C_S}" opacity="0.10"/>')
    o.append(f'<rect x="{x0}" y="{Y(0):.1f}" width="{x1-x0}" height="{yb-Y(0):.1f}" fill="{C_P}" opacity="0.08"/>')
    o.append(f'<text x="{x0+8}" y="{yt+18}" font-size="12" fill="{INK}">价带顶在 S 谷（多重谷）</text>')
    o.append(f'<text x="{x0+8}" y="{yb-8}" font-size="12" fill="{INK}">价带顶在 P 谷（Γ 附近）</text>')
    for v in (100, 0, -100, -200, -300, -400):
        y = Y(v)
        o.append(f'<line x1="{x0}" x2="{x1}" y1="{y:.1f}" y2="{y:.1f}" stroke="{INK if v == 0 else GRID}" stroke-width="{1.5 if v == 0 else 1}"/>')
        o.append(f'<text x="{x0-8}" y="{y+4:.1f}" font-size="12" fill="{INK2}" text-anchor="end">{sg(v) if v else "0"}</text>')
    o.append(f'<text x="22" y="{(yt+yb)/2:.0f}" font-size="13" fill="{INK2}" text-anchor="middle" '
             f'transform="rotate(-90 22 {(yt+yb)/2:.0f})">ΔE_SP = E(S 谷) − E(P 谷)（meV）</text>')
    for x, lab in ((xs, "B = Sb"), (xb, "B = Bi")):
        o.append(f'<text x="{x}" y="{yb+22}" font-size="13" font-weight="bold" fill="{INK}" text-anchor="middle">{lab}</text>')
    series = (("Sn", "Sn2Sb2Te5", "Sn2Bi2Te5", "", "circle"), ("Pb", "Pb2Sb2Te5", "Pb2Bi2Te5", ' stroke-dasharray="6 4"', "square"))
    for A, a, b, dash, mk in series:
        ya, yb2 = Y(M[a]["dSP"]), Y(M[b]["dSP"])
        o.append(f'<line x1="{xs}" y1="{ya:.1f}" x2="{xb}" y2="{yb2:.1f}" stroke="{INK}" stroke-width="2"{dash}/>')
        d = M[b]["dSP"] - M[a]["dSP"]
        t = 0.42 if A == "Sn" else 0.62
        o.append(f'<text x="{xs+(xb-xs)*t:.1f}" y="{ya+(yb2-ya)*t + (-10 if A == "Sn" else 20):.1f}" font-size="12" fill="{INK}" text-anchor="middle" '
                 f'paint-order="stroke" stroke="#fff" stroke-width="4">Sb→Bi {sg(d)}</text>')
        for x, m, y in ((xs, a, ya), (xb, b, yb2)):
            tip = f'<title>{NAMES[m]}：ΔE_SP = {sg(M[m]["dSP"])} meV</title>'
            if mk == "circle":
                o.append(f'<g>{tip}<circle cx="{x}" cy="{y:.1f}" r="6" fill="{INK}" stroke="#fff" stroke-width="2"/></g>')
            else:
                o.append(f'<g>{tip}<rect x="{x-6}" y="{y-6:.1f}" width="12" height="12" fill="#fff" stroke="{INK}" stroke-width="2"/></g>')
            anchor, dx = ("end", -12) if x == xs else ("start", 12)
            o.append(f'<text x="{x+dx}" y="{y+4:.1f}" font-size="12" fill="{INK}" text-anchor="{anchor}">{sg(M[m]["dSP"])}</text>')
        o.append(f'<text x="{xb+60}" y="{yb2+4:.1f}" font-size="13" font-weight="bold" fill="{INK}">A = {A}</text>')
    # Sn→Pb 竖向括注
    for x, a, b, side in ((xs, "Sn2Sb2Te5", "Pb2Sb2Te5", 1), (xb, "Sn2Bi2Te5", "Pb2Bi2Te5", 1)):
        bx = x + side * (24 if x == xs else 52)
        ya, yb2 = Y(M[a]["dSP"]), Y(M[b]["dSP"])
        o.append(f'<path d="M{bx-side*4},{ya:.1f} H{bx} V{yb2:.1f} H{bx-side*4}" fill="none" stroke="{INK2}" stroke-width="1.2"/>')
        o.append(f'<text x="{bx+side*6}" y="{(ya+yb2)/2+4:.1f}" font-size="12" fill="{INK2}" text-anchor="{"end" if side<0 else "start"}">'
                 f'Sn→Pb {sg(M[b]["dSP"]-M[a]["dSP"])}</text>')
    o.append(f'<g font-size="12" fill="{INK2}"><circle cx="{x0+6}" cy="{H-14}" r="5" fill="{INK}"/>'
             f'<text x="{x0+16}" y="{H-10}">A = Sn（实线）</text>'
             f'<rect x="{x0+130}" y="{H-19}" width="10" height="10" fill="#fff" stroke="{INK}" stroke-width="2"/>'
             f'<text x="{x0+146}" y="{H-10}">A = Pb（虚线）</text></g>')
    o.append("</svg>")
    return "\n".join(o)


# ------------------------------------------------------------------ 表与文字
def tables():
    rows = []
    for m in ["Sn2Sb2Te5", "Pb2Sb2Te5", "Sn2Bi2Te5", "Pb2Bi2Te5"]:
        d = M[m]
        top = f'<b>{"S" if d["top"]=="S" else "P"} 谷</b>'
        rows.append(f'<tr><td>{NAMES[m]}</td><td>{f3(d["IP"])}</td><td>{f3(-d["CBM"])}</td><td>{d["Eg"]*1000:.0f}</td>'
                    f'<td>{d["Pk"]}；{f3(d["P"])}；{d["Pp"]:.0f}%</td>'
                    f'<td>{d["Sk"]}；{f3(d["S"])}；{d["As"]:.0f}%</td>'
                    f'<td><b>{sg(d["dSP"])}</b></td><td>{top}</td><td>{d["CB2"]:.0f}</td></tr>')
    t1 = ('<div class="scroll"><table id="valley-table"><caption>表 15　四材料价带谷与带边（HSE+SOC；真空对齐，slab_2NL）</caption>'
          '<thead><tr><th>材料</th><th>IP / eV</th><th>EA / eV</th><th>E_g / meV</th>'
          '<th>P 谷：k；E / eV；阳离子 p</th><th>S 谷：k；E / eV；A-s</th><th>ΔE_SP / meV</th><th>价带顶</th><th>导带第二谷 − CBM / meV</th></tr></thead><tbody>'
          + "".join(rows) + '</tbody></table></div>')
    r2 = []
    for r in rob:
        P = [float(r[k]) for k in ("dP_vac", "dP_core_外层Te", "dP_core_全Te均")]
        S = [float(r[k]) for k in ("dS_vac", "dS_core_外层Te", "dS_core_全Te均")]
        a, b = r["direction"].split("（")[0], r["direction"]
        lab = {"Sn→Pb（Sb 系）": ("Sn2Sb2Te5", "Pb2Sb2Te5"), "Sn→Pb（Bi 系）": ("Sn2Bi2Te5", "Pb2Bi2Te5"),
               "Sb→Bi（Sn 系）": ("Sn2Sb2Te5", "Sn2Bi2Te5"), "Sb→Bi（Pb 系）": ("Pb2Sb2Te5", "Pb2Bi2Te5")}[b]
        dd = M[lab[1]]["dSP"] - M[lab[0]]["dSP"]
        main = "S 谷" if r["主导谷_稳健"] == "S" else "P 谷"
        r2.append(f'<tr><td>{b}</td><td>{f2(P[0])}<br><span class="subtitle">{f2(min(P))} ~ {f2(max(P))}</span></td>'
                  f'<td>{f2(S[0])}<br><span class="subtitle">{f2(min(S))} ~ {f2(max(S))}</span></td>'
                  f'<td><b>{sg(dd)}</b></td><td>{main}</td></tr>')
    t2 = ('<div class="scroll"><table id="valley-shift-table"><caption>表 16　取代引起的价带谷移动（eV，相对真空；上行为真空对齐，下行为真空/Te 芯区两种对齐的范围）</caption>'
          '<thead><tr><th>取代</th><th>P 谷移动</th><th>S 谷移动</th><th>ΔE_SP 变化 / meV</th><th>下沉更多的谷</th></tr></thead><tbody>'
          + "".join(r2) + '</tbody></table></div>')
    return t1, t2


def section():
    a, b = fig_levels(), fig_dsp()
    (OUT / "图_价带谷能级.svg").write_text(a, encoding="utf-8")
    (OUT / "图_ΔE_SP.svg").write_text(b, encoding="utf-8")
    t1, t2 = tables()
    return f'''<h3>4.1 主线：两类价带谷的竞争</h3>
<p class="lead">近价带顶有两类谷：<b style="color:{C_P}">P 谷</b>在 Γ 及 Γ–A 线上，以阳离子 p 为主（29–66%），是 Γ 处轨道顺序反转后进入价带的态；<b style="color:#c4521b">S 谷</b>偏离 Γ（A–L、Γ–M 线），含 A 位 s 10–25% 与 Te-p 55–76%，即 A 位 ns 与 Te 5p 的反键态（孤对相关）。用一个与能量零点无关的量概括二者的竞争：<b>ΔE_SP = E(S 谷) − E(P 谷)</b>。两种取代都使两类谷相对真空下沉，但主要作用在不同的谷上，因此把 ΔE_SP 推向相反方向：<b>A 位 Sn→Pb 主要拉低 S 谷，ΔE_SP 减小 174–299 meV；B 位 Sb→Bi 主要拉低 P 谷，ΔE_SP 增大 136–261 meV</b>。只有 Sn₂Bi₂Te₅ 越过零点（+78 meV），价带顶从 Γ 移到 A–L 线上的多重 S 谷。</p>
<figure>{a}<figcaption>图 12　四材料价带 P 谷（蓝）、S 谷（橙）与导带底（灰虚线）相对真空的位置（HSE+SOC 路径能带，经 slab_2NL 真空对齐）。虚线连接同一 B 位下 Sn→Pb 的同类谷，数字为移动量；★ 标出价带顶所在谷。悬停能级可看 k 点与轨道成分。各谷取自高对称路径的局部极值，绝对位置随对齐参考（真空或 Te 芯区势）变化 ≤ 0.1 eV，见表 16。数据：13_功函数_slab输入/结果_20261208/谷绝对位置.csv。</figcaption></figure>
<figure>{b}<figcaption>图 13　ΔE_SP 随 A、B 位取代的变化。橙色区域表示价带顶落在 S 谷，蓝色区域表示落在 P 谷。两条线的竖直间距是 Sn→Pb 的效应（−174、−299 meV），斜率是 Sb→Bi 的效应（+261、+136 meV）。ΔE_SP 只用同一能带内的能量差，不依赖任何对齐，是本节最稳健的数字。</figcaption></figure>
{t1}
<p>读表 15：Sn→Pb 时 S 谷中的 A-s 份额约减半（23–25% → 10–12%），与 Pb 6s 惰性电子对更稳定、A-s/Te-p 反键作用减弱的图像一致；Sb 系的 P 谷阳离子 p 份额从 66% 降到 29%，Pb₂Sb₂Te₅ 的 Γ 点价带与导带成分几乎相同、带隙最小（65 meV），最接近反转临界。导带底四材料都在 Γ，第二导带谷高出 97–279 meV，所以多谷收敛只出现在 p 型一侧。</p>
{t2}
<p>读表 16：三种对齐参考（真空、外层 Te 芯区势、全 Te 平均芯区势）下，两类谷都下沉，下沉更多的谷也都相同；变化的只是绝对移动量（≤ 0.1 eV）。因此正文给 0.1 eV 精度的移动量（约 0.2 / 0.4 eV），给 meV 精度的只用 ΔE_SP。</p>
<p class="note"><b>边界。</b>谷取自高对称路径，不是全布里渊区极值，ΔE_SP 需在三维均匀网格上复核（Sn₂Bi₂Te₅ 尤其需要）。轨道份额是原子球内的相对份额，不是孤对电子数；把 S 谷称为“孤对相关”还需第 3 节 ELF/COHP 中 A-s/Te-p 反键证据的支持。Γ 处“反转”依据轨道成分判断，未计算宇称或 Z₂。真空对齐数据与方法见 <a href="../13_功函数_slab输入/结果_20261208/README.md">功函数结果说明</a>。4.2 节给出带边与费米能级的绝对位置和功函数；4.3–4.5 的能窗统计与 fatband 是这条主线的支撑材料。</p>
'''


if __name__ == "__main__":
    html = section()
    (OUT / "能带主线_节选.html").write_text(html, encoding="utf-8")
    print("ok", len(html))
