#!/usr/bin/env python3
"""报告第 4.2 节“带边绝对位置与功函数”：图 14 + 表 17/18 的 SVG 与 HTML 片段。

数据：13_功函数_slab输入/结果_20261208/{谷绝对位置.json, 功函数结果.json}
      03_缺陷形成能与PN型数据/<材料>.zip → 计算结果/全部顶点计算结果.json（平衡费米能级，相对 VBM）
Φ = IP − (E_F − E_VBM)，IP 为 HSE+SOC 体相 + slab_2NL 真空对齐（Pb2Bi2Te5 用路径 VBM 修正值）。
输出：02_图表/能带主线/图_费米能级与功函数.svg、功函数_节选.html
用法：python3 10_脚本/workfunction_section.py [仓库根]
"""
import io
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
RES = ROOT / "13_功函数_slab输入/结果_20261208"
OUT = ROOT / "02_图表/能带主线"
OUT.mkdir(parents=True, exist_ok=True)
INK, INK2, GRID, VB_FILL = "#243747", "#61717e", "#d2dee5", "#e4ebf0"
NAMES = {"Sn2Sb2Te5": "Sn₂Sb₂Te₅", "Pb2Sb2Te5": "Pb₂Sb₂Te₅", "Sn2Bi2Te5": "Sn₂Bi₂Te₅", "Pb2Bi2Te5": "Pb₂Bi₂Te₅"}
ORDER = ["Sn2Sb2Te5", "Pb2Sb2Te5", "Sn2Bi2Te5", "Pb2Bi2Te5"]
f2 = lambda x: f"{x:.2f}".replace("-", "−")
f3 = lambda x: f"{x:.3f}".replace("-", "−")
sg3 = lambda x: f"{x:+.3f}".replace("-", "−")

va = json.loads((RES / "谷绝对位置.json").read_text(encoding="utf-8"))
wf = json.loads((RES / "功函数结果.json").read_text(encoding="utf-8"))
D = {}
for m in ORDER:
    s = va[m]["summary"]
    with zipfile.ZipFile(ROOT / "03_缺陷形成能与PN型数据" / f"{m}.zip") as z:
        rec = json.load(io.TextIOWrapper(z.open("计算结果/全部顶点计算结果.json"), encoding="utf-8"))
    IP = s["IP"]
    verts = [dict(v=r["vertex"], ef=r["E_F_eq_relative_VBM_eV"], t=r["carrier_type_model"],
                  p=r["p_cm3"], n=r["n_cm3"], phi=IP - r["E_F_eq_relative_VBM_eV"]) for r in rec]
    sl = wf[m]["slabs"]
    D[m] = dict(IP=IP, EA=-s["CBM_abs"], Eg=s["CBM_abs"] + IP, verts=verts,
                IP_pbe=wf[m]["IP_EA"]["slab_2NL|PBE_SOC"]["IP"], phi_slab=sl["slab_2NL"]["Phi_slab_direct"],
                dV2=sl["slab_2NL"]["dV"], dV3=sl.get("slab_3NL", {}).get("dV"),
                vac_ptp=sl["slab_2NL"]["V_vac_peak_to_peak"])


def figure():
    W, H = 1000, 470
    x0, x1, yt, yb = 80, 980, 30, 390
    e_hi, e_lo = -4.35, -5.60
    Y = lambda e: yt + (e_hi - e) / (e_hi - e_lo) * (yb - yt)
    cols = dict(zip(ORDER, (200, 420, 640, 860)))
    hw = 85
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" '
         f'aria-label="四材料带边与各化学势条件下平衡费米能级相对真空的位置" '
         f'style="width:100%;height:auto;font-family:\'Microsoft YaHei\',sans-serif;font-variant-numeric:tabular-nums">']
    e = -4.4
    while e >= e_lo - 1e-9:
        y = Y(e)
        o.append(f'<line x1="{x0}" x2="{x1}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}"/>')
        o.append(f'<text x="{x0-8}" y="{y+4:.1f}" font-size="12" fill="{INK2}" text-anchor="end">{f2(e)}</text>')
        e -= 0.2
    o.append(f'<text x="18" y="{(yt+yb)/2:.0f}" font-size="13" fill="{INK2}" text-anchor="middle" '
             f'transform="rotate(-90 18 {(yt+yb)/2:.0f})">能量（相对真空，eV）</text>')
    for m, x in cols.items():
        d = D[m]
        yv, yc = Y(-d["IP"]), Y(-d["EA"])
        o.append(f'<rect x="{x-hw}" y="{yv:.1f}" width="{2*hw}" height="{yb-yv:.1f}" fill="{VB_FILL}"/>')
        o.append(f'<text x="{x+hw-6}" y="{yb-8}" font-size="11" fill="{INK2}" text-anchor="end">价带</text>')
        o.append(f'<g><title>{NAMES[m]}：VBM {f3(-d["IP"])} eV（IP {f3(d["IP"])}）</title>'
                 f'<line x1="{x-hw}" x2="{x+hw}" y1="{yv:.1f}" y2="{yv:.1f}" stroke="{INK}" stroke-width="3"/></g>')
        o.append(f'<g><title>{NAMES[m]}：CBM {f3(-d["EA"])} eV（EA {f3(d["EA"])}）</title>'
                 f'<line x1="{x-hw}" x2="{x+hw}" y1="{yc:.1f}" y2="{yc:.1f}" stroke="{INK2}" stroke-width="3" stroke-dasharray="6 4"/></g>')
        o.append(f'<text x="{x+hw+4}" y="{yc+4:.1f}" font-size="11" fill="{INK2}">CBM</text>')
        o.append(f'<text x="{x+hw+4}" y="{yv+4:.1f}" font-size="11" fill="{INK}">VBM</text>')
        vs = d["verts"]; nv = len(vs)
        for i, v in enumerate(vs):
            xm = x - hw + (i + 0.5) * (2 * hw) / nv
            y = Y(-v["phi"])
            tip = (f'<title>{NAMES[m]} v{v["v"]}（{v["t"]} 型）：E_F − E_VBM = {sg3(v["ef"])} eV，'
                   f'Φ = {f3(v["phi"])} eV</title>')
            if v["t"] == "p":
                mk = f'<circle cx="{xm:.1f}" cy="{y:.1f}" r="5.5" fill="{INK}" stroke="#fff" stroke-width="2"/>'
            else:
                mk = (f'<path d="M{xm:.1f},{y-7:.1f} L{xm+7:.1f},{y:.1f} L{xm:.1f},{y+7:.1f} L{xm-7:.1f},{y:.1f} Z" '
                      f'fill="#fff" stroke="{INK}" stroke-width="2"/>')
            o.append(f'<g>{tip}{mk}<rect x="{xm-12:.1f}" y="{y-12:.1f}" width="24" height="24" fill="transparent"/></g>')
            ly = y + 19 if v["t"] == "p" else y - 12
            o.append(f'<text x="{xm:.1f}" y="{ly:.1f}" font-size="11" fill="{INK}" text-anchor="middle">v{v["v"]}</text>')
        lo, hi = min(v["phi"] for v in vs), max(v["phi"] for v in vs)
        o.append(f'<text x="{x}" y="{yb+22}" font-size="14" font-weight="bold" fill="{INK}" text-anchor="middle">{NAMES[m]}</text>')
        o.append(f'<text x="{x}" y="{yb+41}" font-size="12" fill="{INK}" text-anchor="middle">功函数 {f2(lo)}–{f2(hi)} eV</text>')
        o.append(f'<text x="{x}" y="{yb+59}" font-size="12" fill="{INK2}" text-anchor="middle">IP {f2(d["IP"])} · EA {f2(d["EA"])}</text>')
    ly = H - 4
    o.append(f'<g font-size="12" fill="{INK2}">'
             f'<line x1="{x0}" x2="{x0+24}" y1="{ly-4}" y2="{ly-4}" stroke="{INK}" stroke-width="3"/><text x="{x0+30}" y="{ly}">VBM（下方灰底为价带）</text>'
             f'<line x1="{x0+190}" x2="{x0+214}" y1="{ly-4}" y2="{ly-4}" stroke="{INK2}" stroke-width="3" stroke-dasharray="6 4"/><text x="{x0+220}" y="{ly}">CBM</text>'
             f'<circle cx="{x0+275}" cy="{ly-4}" r="5" fill="{INK}"/><text x="{x0+285}" y="{ly}">平衡费米能级（p 型）</text>'
             f'<path d="M{x0+430},{ly-10} L{x0+436},{ly-4} L{x0+430},{ly+2} L{x0+424},{ly-4} Z" fill="#fff" stroke="{INK}" stroke-width="2"/>'
             f'<text x="{x0+442}" y="{ly}">（n 型）　vN：化学势条件；功函数 Φ = 真空能级 − E_F</text></g>')
    o.append("</svg>")
    return "\n".join(o)


def tables():
    r1 = []
    for m in ORDER:
        d = D[m]; ph = [v["phi"] for v in d["verts"]]
        r1.append(f'<tr><td>{NAMES[m]}</td><td>{f3(d["IP"])}</td><td>{f3(d["EA"])}</td><td>{d["Eg"]*1000:.0f}</td>'
                  f'<td><b>{f2(min(ph))} – {f2(max(ph))}</b></td></tr>')
    t1 = ('<div class="scroll"><table id="workfunction-table"><caption>表 17　电离能、电子亲和能与功函数（eV）</caption>'
          '<thead><tr><th>材料</th><th>电离能 IP</th><th>电子亲和能 EA</th><th>带隙 / meV</th><th>功函数 Φ（随化学势条件）</th></tr></thead><tbody>'
          + "".join(r1) + "</tbody></table></div>")
    r2 = []
    for m in ORDER:
        for v in D[m]["verts"]:
            r2.append(f'<tr><td>{NAMES[m]}</td><td>v{v["v"]}</td><td>{v["t"]}</td><td>{sg3(v["ef"])}</td><td>{f3(v["phi"])}</td></tr>')
    t2 = ('<details><summary>展开：各化学势条件下的费米能级与功函数</summary><div class="scroll"><table id="workfunction-vertex-table">'
          '<caption>表 18　各化学势条件的功函数（Φ = IP − (E_F − E_VBM)）</caption>'
          '<thead><tr><th>材料</th><th>条件</th><th>导电类型</th><th>E_F − E_VBM / eV</th><th>功函数 Φ / eV</th></tr></thead><tbody>'
          + "".join(r2) + "</tbody></table></div></details>")
    return t1, t2


def section():
    svg = figure()
    (OUT / "图_费米能级与功函数.svg").write_text(svg, encoding="utf-8")
    t1, t2 = tables()
    return f'''<h3>4.2 电离能、电子亲和能与功函数</h3>
<p>三个量都以真空能级为零点：<b>电离能 IP</b> 是价带顶到真空的距离，<b>电子亲和能 EA</b> 是导带底到真空的距离，<b>功函数 Φ</b> 是费米能级到真空的距离，Φ = IP − (E_F − E_VBM)。真空能级由 (0001) 解理面 slab 计算得到，带边用 HSE+SOC，费米能级取第 5 节各化学势条件下的平衡值。</p>
<figure>{svg}<figcaption>图 14　带边（实线价带顶、虚线导带底）与各化学势条件下的费米能级（圆点 p 型、菱形 n 型）。点到真空零点的距离就是功函数。</figcaption></figure>
{t1}
<p><b>结论：</b>电离能按 Sn₂Sb₂Te₅ &lt; Pb₂Sb₂Te₅ &lt; Sn₂Bi₂Te₅ &lt; Pb₂Bi₂Te₅ 递增（4.60 → 5.16 eV），Sn→Pb 和 Sb→Bi 都使价带顶下沉。大多数条件下费米能级在价带内（简并 p 型），所以功函数比电离能大；只有 Pb₂Bi₂Te₅ 的 n 型条件（v3）功函数小于电离能。和实验（UPS、KPFM）比较时优先用电离能，它与掺杂无关。</p>
{t2}
<p class="note">只算了 (0001) 解理面，表面未弛豫；实际表面有吸附或氧化时数值可能差零点几 eV。部分条件的费米能级来自原近似缺陷模型且深入价带 0.3–0.5 eV，这些功函数应看作上限。计算细节与收敛检验见 <a href="../13_功函数_slab输入/结果_20261208/README.md">功函数结果说明</a>。</p>
'''


if __name__ == "__main__":
    html = section()
    (OUT / "功函数_节选.html").write_text(html, encoding="utf-8")
    print("ok", len(html))
