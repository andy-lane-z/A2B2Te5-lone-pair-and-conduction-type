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
        o.append(f'<text x="{x}" y="{yb+41}" font-size="12" fill="{INK}" text-anchor="middle">Φ = {f2(lo)}–{f2(hi)} eV</text>')
        o.append(f'<text x="{x}" y="{yb+59}" font-size="12" fill="{INK2}" text-anchor="middle">IP {f2(d["IP"])} · EA {f2(d["EA"])}</text>')
    ly = H - 4
    o.append(f'<g font-size="12" fill="{INK2}">'
             f'<line x1="{x0}" x2="{x0+24}" y1="{ly-4}" y2="{ly-4}" stroke="{INK}" stroke-width="3"/><text x="{x0+30}" y="{ly}">VBM（下方灰底为价带）</text>'
             f'<line x1="{x0+190}" x2="{x0+214}" y1="{ly-4}" y2="{ly-4}" stroke="{INK2}" stroke-width="3" stroke-dasharray="6 4"/><text x="{x0+220}" y="{ly}">CBM</text>'
             f'<circle cx="{x0+275}" cy="{ly-4}" r="5" fill="{INK}"/><text x="{x0+285}" y="{ly}">平衡费米能级（p 型）</text>'
             f'<path d="M{x0+430},{ly-10} L{x0+436},{ly-4} L{x0+430},{ly+2} L{x0+424},{ly-4} Z" fill="#fff" stroke="{INK}" stroke-width="2"/>'
             f'<text x="{x0+442}" y="{ly}">（n 型）　vN：化学势顶点；Φ = 真空能级 − E_F</text></g>')
    o.append("</svg>")
    return "\n".join(o)


def tables():
    r1 = []
    for m in ORDER:
        d = D[m]; vs = d["verts"]
        lo, hi = min(v["phi"] for v in vs), max(v["phi"] for v in vs)
        conv = "—（未算 3NL）" if d["dV3"] is None else f"{abs(d['dV2'] - d['dV3']) * 1000:.1f}"
        r1.append(f'<tr><td>{NAMES[m]}</td><td><b>{f3(d["IP"])}</b></td><td><b>{f3(d["EA"])}</b></td><td>{d["Eg"]*1000:.0f}</td>'
                  f'<td><b>{f2(lo)} – {f2(hi)}</b></td><td>{f3(d["IP_pbe"])}</td><td>{f3(d["phi_slab"])}</td>'
                  f'<td>{conv}</td><td>{d["vac_ptp"]*1000:.1f}</td></tr>')
    t1 = ('<div class="scroll"><table id="workfunction-table"><caption>表 17　电离能、电子亲和能与功函数（eV；(0001) 范德华解理面，HSE+SOC 体相 + slab_2NL 真空对齐）</caption>'
          '<thead><tr><th>材料</th><th>IP</th><th>EA</th><th>E_g / meV</th><th>Φ（各化学势顶点）</th>'
          '<th>IP（PBE+SOC）</th><th>Φ_slab（本征 PBE slab）</th><th>ΔV 2NL−3NL / meV</th><th>真空平台起伏 / meV</th></tr></thead><tbody>'
          + "".join(r1) + "</tbody></table></div>")
    r2 = []
    for m in ORDER:
        for v in D[m]["verts"]:
            r2.append(f'<tr><td>{NAMES[m]}</td><td>v{v["v"]}</td><td>{v["t"]}</td><td>{sg3(v["ef"])}</td><td><b>{f3(v["phi"])}</b></td>'
                      f'<td>{v["p"]:.2e}</td><td>{v["n"]:.2e}</td></tr>')
    t2 = ('<div class="scroll"><table id="workfunction-vertex-table"><caption>表 18　各化学势顶点的平衡费米能级与功函数（Φ = IP − (E_F − E_VBM)）</caption>'
          '<thead><tr><th>材料</th><th>顶点</th><th>模型判型</th><th>E_F − E_VBM / eV</th><th>Φ / eV</th><th>p / cm⁻³</th><th>n / cm⁻³</th></tr></thead><tbody>'
          + "".join(r2) + "</tbody></table></div>")
    return t1, t2


def section():
    svg = figure()
    (OUT / "图_费米能级与功函数.svg").write_text(svg, encoding="utf-8")
    t1, t2 = tables()
    ip = {m: D[m]["IP"] for m in ORDER}
    return f'''<h3>4.2 带边绝对位置与功函数</h3>
<p>体相周期计算的本征值以晶胞平均静电势为零点，不能直接给出功函数。为此对四材料补算了 (0001) 范德华解理面 slab：沿 c 轴堆叠 2 个九原子层（18 原子，上下均为完整 Te 面、反演对称、无净偶极），加 20 Å 真空，PBE+SOC 单点并输出静电势（LVHAR）。由 slab 得到真空能级与 slab 中部宏观平均势之差 ΔV，再与体相 HSE06+SOC 单点中价带顶相对平均势的位置组合：<b>IP = ΔV − (E_VBM − V̄)<sub>体相</sub></b>，<b>EA = IP − E_g</b>。功函数取决于费米能级位置：<b>Φ = IP − (E_F − E_VBM)</b>，E_F 取第 5 节各化学势顶点的平衡费米能级。</p>
<figure>{svg}<figcaption>图 14　四材料带边（实线 VBM、虚线 CBM）与各化学势顶点平衡费米能级（圆点 p 型，菱形 n 型）相对真空的位置；点到真空零点的距离就是功函数。大部分顶点的 E_F 落在价带内（简并 p 型），功函数因此大于电离能；Pb₂Bi₂Te₅ 的 v3 落在导带内（n 型），功函数最小。悬停可看每个点的 E_F − E_VBM 与 Φ。数据：13_功函数_slab输入/结果_20261208/、03_缺陷形成能与PN型数据/。</figcaption></figure>
{t1}
<p>读表 17：电离能按 Sn₂Sb₂Te₅（{f2(ip["Sn2Sb2Te5"])}）&lt; Pb₂Sb₂Te₅（{f2(ip["Pb2Sb2Te5"])}）&lt; Sn₂Bi₂Te₅（{f2(ip["Sn2Bi2Te5"])}）&lt; Pb₂Bi₂Te₅（{f2(ip["Pb2Bi2Te5"])} eV）递增，即 Sn→Pb 与 Sb→Bi 都使价带顶相对真空下沉，与 4.1 节的谷移动一致。HSE 对 IP 的修正在 Sb 系只有 +0.03–0.04 eV，在 Bi 系达 +0.17–0.22 eV，因为 Bi 系 PBE 与 HSE 的价带顶不是同一个谷，所以 Bi 系必须用 HSE 值。2NL 与 3NL 的 ΔV 相差 ≤ 13 meV，真空平台起伏 ≤ 2 meV，slab 厚度和真空层都已收敛。Φ_slab 是本征 slab 的直接值（E_F 在带隙内由展宽决定），只作对照，不代表掺杂样品。</p>
{t2}
<p>读表 18：在原缺陷模型给出的化学势范围内，Φ 跨 4.76–5.48 eV。同一材料内 Φ 的变化（最多 0.43 eV）主要来自费米能级随化学势的移动，材料之间的差别则主要来自电离能。实验上 UPS 测的是表面的功函数和电离能，KPFM 测的是相对功函数；与本表比较时应以 IP（与掺杂无关）为主，Φ 只在已知载流子浓度时才可比。</p>
<p class="note"><b>边界。</b>只计算了 (0001) 范德华解理面，冻结体相几何、未做表面弛豫；其他晶面或有吸附、氧化的实际表面，功函数可能相差零点几 eV。真空对齐包含表面偶极，体相 Te 芯区静电势对齐给出的电离能变化与之相差 ≤ 0.09 eV（13_功函数_slab输入/结果_20261208/README.md 第 6 节）。E_F 来自第 5 节的原近似缺陷模型，部分顶点落在 VBM 以下 0.3–0.5 eV，尚待 DOS 与电荷中性复核，这些顶点的 Φ 应视为上限估计。Pb₂Bi₂Te₅ 的 IP 已按路径能带价带顶修正（−6.5 meV）。</p>
'''


if __name__ == "__main__":
    html = section()
    (OUT / "功函数_节选.html").write_text(html, encoding="utf-8")
    print("ok", len(html))
