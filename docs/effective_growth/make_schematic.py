# Schematic of the effective growth f for docs/effective_growth/effective_growth.md.
# Writes fig_schematic.svg; render to PNG with:
#   Rscript -e 'library(magick); image_write(image_convert(image_read("docs/effective_growth/fig_schematic.svg", density = 192), "png"), "docs/effective_growth/fig_schematic.png", format = "png")'
# Usage (from the repo root): python3 docs/effective_growth/make_schematic.py
W, H = 1600, 670
INK, INK2, LINE = "#191919", "#666666", "#b3b3b3"
STYLE = {"lab": ("#e9f2fc", "#257de0"), "field": ("#fdeee6", "#f47230"), "none": ("#f2f2f2", "#9c9c9c")}
FONT = 'font-family="Helvetica, Arial, sans-serif"'
I = lambda s: f'<tspan font-style="italic">{s}</tspan>'
SUB = lambda s: f'<tspan baseline-shift="sub" font-size="68%">{s}</tspan>'
SUP = lambda s: f'<tspan baseline-shift="super" font-size="68%">{s}</tspan>'
out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
def text(x, y, s, size=14, fill=INK, anchor="start", weight="normal"):
    out.append(f'<text x="{x}" y="{y}" {FONT} font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}">{s}</text>')

# top: f and what r is
text(40, 44, "How the effective growth <tspan font-style=\"italic\">f</tspan> is built", 22, weight="bold")
text(40, 100, f'{I("f")} = e{SUP(I("r d") + SUB(I("m")))} / (1 − {I("σ")})', 28)
text(330, 92, f'{I("d")}{SUB(I("m"))}: days in the month', 15, INK2)
text(330, 112, f'{I("f")}: expected adults (both sexes) at the next monthly census per mated female, before density dependence', 15, INK2)
text(40, 160, f'where {I("r")}, the growth rate per day, solves the Euler–Lotka equation over her batches {I("k")} = 0, 1, 2, …', 16, INK2)

# equation row: (label, style, x, width, card index); free text pieces in between
EQ_Y, TILE_H = 250, 50
tiles = [
    (f'(1 − {I("σ")})', "none", 150, 104, 0),
    (f'{I("s")}{SUB(I("J"))}', "none", 268, 62, 1),
    (f'{I("p")}{SUB(I("LA"))}({I("T")})', "lab", 344, 112, 2),
    (f'{I("b")}({I("T")})', "lab", 470, 78, 3),
    (f'{I("S")}{SUP(I("k") + "+1")}', "field", 562, 80, 4),
    (f'{I("ω")}{SUB("lab")}({I("a")}{SUB("1")} + {I("kτ")}; {I("T")})', "lab", 656, 206, 5),
    (f'{I("D")}{SUB(I("E"))}({I("T")})', "lab", 972, 100, 6),
    (f'{I("D")}{SUB(I("J"))}({I("T")})', "lab", 1110, 100, 6),
    (f'{I("a")}{SUB("1")}({I("T")})', "lab", 1248, 82, 7),
    (f'{I("τ")}({I("T")})', "lab", 1388, 70, 7),
]
text(40, EQ_Y + 9, "1 =", 26)
text(92, EQ_Y + 9, "Σ", 30); text(112, EQ_Y + 20, I("k"), 16)
text(876, EQ_Y + 9, f'exp[−{I("r")} (', 26)
text(1080, EQ_Y + 9, "+", 26); text(1218, EQ_Y + 9, "+", 26); text(1338, EQ_Y + 9, f'+ {I("k")}', 26); text(1466, EQ_Y + 9, ")]", 26)
for lab, st, x, w, _ in tiles:
    fill, stroke = STYLE[st]
    out.append(f'<rect x="{x}" y="{EQ_Y - TILE_H/2}" width="{w}" height="{TILE_H}" rx="9" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
    text(x + w / 2, EQ_Y + 9, lab, 24, anchor="middle")

# brackets naming each part of the equation
def bracket(x0, x1, label):
    y = EQ_Y - TILE_H / 2 - 12
    out.append(f'<path d="M{x0} {y + 6} V{y} H{x1} V{y + 6}" fill="none" stroke="{INK2}" stroke-width="1.2"/>')
    text((x0 + x1) / 2, y - 7, label, 14, INK2, "middle")
bracket(150, 456, "egg → adult daughter")
bracket(470, 548, "eggs per batch")
bracket(562, 862, f'survival to her {I("k")}-th batch')
bracket(876, 1490, f'her age at the {I("k")}-th batch, counted from the egg')

# cards
CARD_Y, CARD_W, CARD_H, GAP, X0 = 360, 180, 196, 12, 40
cards = [
    ("none", f'{I("σ")} = 0.5', ["Share of offspring", "that are male"], "Fixed", ["equal sex ratio"]),
    ("none", f'{I("s")}{SUB(I("J"))}', ["Juvenile field survival", "factor, incl. egg hatch"], "Inferred", ["from detection data,", "prior on (0, 1]"]),
    ("lab", f'{I("p")}{SUB(I("LA"))}({I("T")})', ["Survival from first", "instar to adult"], "Paaijmans et al. 2013", ["larvae reared at", "16–36 °C"]),
    ("lab", f'{I("b")}({I("T")})', ["Mean eggs per batch", "of females that lay"], "Miazgowicz et al. 2020", ["390 single females,", "16–36 °C"]),
    ("field", f'{I("S")} = 0.31', ["Survival per", "egg-laying cycle"], "Reisen et al. 1986", ["age-graded wild", "females, Punjab"]),
    ("lab", f'{I("ω")}{SUB("lab")}({I("a")}; {I("T")})', ["Background survival", "by age"], "Miazgowicz et al. 2020", ["same females", f'as {I("b")}']),
    ("lab", f'{I("D")}{SUB(I("J"))}, {I("D")}{SUB(I("E"))} = 0.19 {I("D")}{SUB(I("J"))}', ["Days from first instar", "to adult; egg stage"], ["Paaijmans et al. 2013;", "Abbasi et al. 2023"], [f'same larvae as {I("p")}{SUB(I("LA"))};', "egg degree-days"]),
    ("lab", f'{I("a")}{SUB("1")}({I("T")}), {I("τ")}({I("T")})', ["Age at first batch;", "days between batches"], ["Mahmood &amp; Reisen", "1981"], ["insectary, 18–28 °C"]),
]
cx = [X0 + i * (CARD_W + GAP) + CARD_W / 2 for i in range(len(cards))]
for lab, st, x, w, ci in tiles:   # connectors, drawn first so cards sit on top
    out.append(f'<path d="M{x + w/2} {EQ_Y + TILE_H/2} L{cx[ci]} {CARD_Y}" stroke="{LINE}" stroke-width="1.4" fill="none"/>')
for i, (st, sym, meaning, src, detail) in enumerate(cards):
    fill, stroke = STYLE[st]; x = X0 + i * (CARD_W + GAP)
    out.append(f'<rect x="{x}" y="{CARD_Y}" width="{CARD_W}" height="{CARD_H}" rx="10" fill="#ffffff" stroke="{stroke}" stroke-width="2"/>')
    out.append(f'<path d="M{x} {CARD_Y + 10} a10 10 0 0 1 10 -10 h{CARD_W - 20} a10 10 0 0 1 10 10 v36 h-{CARD_W} z" fill="{fill}" stroke="none"/>')
    out.append(f'<line x1="{x}" y1="{CARD_Y + 46}" x2="{x + CARD_W}" y2="{CARD_Y + 46}" stroke="{stroke}" stroke-width="1"/>')
    text(x + CARD_W / 2, CARD_Y + 31, sym, 20, anchor="middle")
    y = CARD_Y + 72
    for ln in meaning: text(x + 12, y, ln, 14); y += 19
    y += 12
    for ln in ([src] if isinstance(src, str) else src): text(x + 12, y, ln, 14.5, weight="bold"); y += 19
    for ln in detail: text(x + 12, y, ln, 13.5, INK2); y += 18

# legend
LY = 622
items = [("lab", "Lab study"), ("field", "Field study"), ("none", "Not measured: fixed or inferred")]
x = 40
for st, lab in items:
    fill, stroke = STYLE[st]
    out.append(f'<rect x="{x}" y="{LY - 14}" width="26" height="18" rx="4" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
    text(x + 36, LY, lab, 15); x += 36 + len(lab) * 8.2 + 34
text(x + 10, LY, f'({I("T")}): depends on the month\'s mean air temperature', 15, INK2)
out.append("</svg>")
open("docs/effective_growth/fig_schematic.svg", "w").write("\n".join(out))
