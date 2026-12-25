"""Write the MinTx README workflow as an editable SVG to standard output."""

import sys

INK, TEXT, LINK = "#112f43", "#304e60", "#527081"
TEAL, SEA, BLUE, GOLD = "#006960", "#319c96", "#3467b2", "#e69937"
PALE = "#b4cbcf"
# Each block represents a graph vertex, in the same order as the three routes.
PATHS = [[TEAL] * 3 + branch + [SEA] * 3 for branch in ([BLUE] * 3, [], [GOLD] * 2)]


def emit(line):
    sys.stdout.buffer.write((line + "\n").encode("utf-8"))


def path(d, colour, width):
    emit(f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}"/>')


def bar(x, y, w, h, colour):
    emit(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="2" fill="{colour}"/>')


def label(y, words, size=16, bold=False, x=0):
    style = f'font-weight="700" fill="{INK}"' if bold else f'fill="{TEXT}"'
    emit(f'<text x="{x}" y="{y}" font-size="{size}" {style}>{words}</text>')


def track(x, y, colours, step, height):
    for i, colour in enumerate(colours):
        bar(x + i * step, y - height / 2, step - 1.5, height, colour)


def reads():
    # Repeated x positions mark the same syncmer on overlapping reads.
    for row, (start, end, colour, sites) in enumerate([
        (-78, 7, BLUE, [-69, -46, -23, 0]),
        (-100, -12, TEAL, [-92, -69, -46, -23]),
        (-32, 57, BLUE, [-23, 0, 23, 46]),
        (18, 100, SEA, [23, 46, 69, 92]),
        (-55, 54, TEAL, [-46, 46]),
        (-88, -8, TEAL, [-69, -46, -16]),
        (-26, 76, GOLD, [-16, 16, 46, 69]),
    ]):
        y = 81 + row * 12
        path(f"M{start} {y} H{end}", colour, 8)
        for x in sites:
            emit(f'<circle cx="{x}" cy="{y}" r="2" fill="white"/>')


def graph():
    path("M-124 117 H70", TEAL, 4)
    path("M70 117 H124", SEA, 4)
    path("M-70 117 C-45 117 -55 83 -28 83 H28 C55 83 45 117 70 117", BLUE, 4)
    path("M-70 117 C-45 117 -55 151 -20 151 H20 C55 151 45 117 70 117", GOLD, 4)
    for y, xs, colour in [
        (117, (-124, -97, -70), TEAL), (117, (70, 97, 124), SEA),
        (83, (-28, 0, 28), BLUE), (151, (-20, 20), GOLD),
    ]:
        for x in xs:
            emit(f'<circle cx="{x}" cy="{y}" r="8.5" fill="{colour}" stroke="white" stroke-width="2"/>')


def catalogue():
    for i, route in enumerate(PATHS):
        track(-103, 87 + 30 * i, route, 23, 15)


def selection():
    path("M-62 240 H-70 V270 H-62 M-62 284 H-70 V302 H-62", LINK, 2)
    track(-55, 243, PATHS[0], 12, 8)
    track(-55, 299, [BLUE] * 4 + [TEAL] * 3, 12, 8)
    for y, n in [(255, 6), (267, 8), (287, 5)]:
        track(-55, y, [PALE] * n, 12, 6)
    for y in (243, 299):
        path(f"M60 {y} l4 4 8 -9", TEAL, 3)


def markers():
    path("M-42 240 V302 M23 240 V302", PALE, 1.5)
    for y, x, end in [(247, -72, 72), (261, -60, 55), (275, -72, 64), (297, -72, 72)]:
        bar(x, y - 3, end - x, 6, TEAL if y == 297 else SEA)
        for centre in (-42, 23):
            bar(centre - 12, y - 5, 24, 10, GOLD)


def alignment():
    for i, (query, protein) in enumerate(zip("MAKLVTGD ", " AKLITGDP")):
        emit(f'<g transform="translate({(i - 4) * 19} 0)">')
        if query == protein:
            path("M0 265 V278", SEA, 2.5)
        elif query.strip() and protein.strip():
            bar(-9, 241, 18, 22, "#fce5c1")
            bar(-9, 281, 18, 22, "#fce5c1")
        if query.strip():
            label(258, query, 17, True)
        if protein.strip():
            label(298, protein, 17, True)
        emit("</g>")


def abundance():
    path("M12 240 V304", LINK, 2)
    for i, offsets in enumerate([(0, 11, 23, 35), (7,), (6, 23)]):
        y = 254 + i * 22
        track(-75, y, PATHS[i], 8, 5)
        for j, offset in enumerate(offsets):
            bar(-75 + offset, y - 9 - j % 2 * 5, 26, 4, LINK)
        bar(13, y - 11, 16 * len(offsets), 12, BLUE)


def draw():
    emit("""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 430"
  role="img" aria-labelledby="title desc" font-family="Arial, Liberation Sans, Helvetica, sans-serif"
  text-anchor="middle" stroke-linecap="round" stroke-linejoin="round">
<!-- Regenerate with python3 scripts/draw_workflow.py > docs/assets/workflow.svg -->
<title id="title">MinTx de novo transcriptome assembly and optional analyses</title>
<desc id="desc">Horizontal arrows follow overlapping RNA-seq reads through assembly to the full transcript FASTA catalogue.
White dots on reads and nodes in the graph represent closed syncmers. Edges join consecutive syncmers in a read.
The three transcript tracks follow the upper, direct and lower routes, with one block per node.
Downward arrows show independent options for the catalogue. Brackets group transcripts and ticks mark representatives.
Gold spans mark conserved lineage markers in the full set and its representatives. MinTx estimates completeness
without producing official BUSCO scores. In the Swiss-Prot alignment, lines join identical amino acids and shading
marks a substitution. Short reads above each transcript and bars beside it illustrate abundance estimation
against the full catalogue.</desc>
<rect width="900" height="430" fill="white"/>""")
    for x, title, subtitle, diagram in [
        (140, "RNA-seq reads", "SRA or local files", reads),
        (450, "De novo assembly", "Closed syncmer graph", graph),
        (760, "Transcript FASTA", "Full catalogue", catalogue),
    ]:
        emit(f'<g transform="translate({x} 0)">')
        label(32, title, 22, True)
        label(56, subtitle, 17)
        diagram()
        emit("</g>")
    for x in (264, 598):
        path(f"M{x} 117 h38 m-10 -8 10 8 -10 8", INK, 3)

    label(190, "Optional analyses", 18, True, x=450)
    path("M760 167 V201 M122 222 V211 Q122 201 132 201 H768 Q778 201 778 211 V222", LINK, 2)
    path("M344 201 V222 M560 201 V222", LINK, 2)
    for x, title, diagram, lines in [
        (122, "Representative selection", selection,
         ["Choose one transcript", "per inferred", "isoform group"]),
        (344, "Completeness", markers,
         ["Check the full catalogue", "and representatives for", "conserved lineage markers"]),
        (560, "Swiss-Prot annotation", alignment,
         ["Use DIAMOND to match", "translated transcripts", "to Swiss-Prot proteins"]),
        (778, "Quantification", abundance,
         ["Map reads to the full", "catalogue to estimate", "fragment counts and TPM"]),
    ]:
        emit(f'<g transform="translate({x} 0)">')
        path("M-6 216 L0 222 6 216", LINK, 2)
        diagram()
        label(336, title, 17.5, True)
        for i, words in enumerate(lines):
            label(362 + 21 * i, words)
        emit("</g>")
    emit("</svg>")


if __name__ == "__main__":
    draw()
