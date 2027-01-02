"""Write the editable English MinTx overview as UTF-8 SVG on stdout.

Run with Python 3. No images, font files or third-party packages are needed.
"""

import sys
from html import escape

INK, TEXT, LINK = "#112f43", "#304e60", "#527081"
TEAL, SEA, BLUE, GOLD = "#006960", "#319c96", "#3467b2", "#e69937"
PALE = "#b4cbcf"
COLUMNS = (112, 337, 563, 788)
# Keep the same nodes, in traversal order, in every view of a path.
START = [(-80, 139), (-60, 139), (-40, 139)]
END = [(40, 139), (60, 139), (80, 139)]
BLUE_NODES = [(-20, 116), (0, 116), (20, 116)]
GOLD_NODES = [(-10, 162), (10, 162)]
BRANCHES = [(BLUE, BLUE_NODES), (GOLD, GOLD_NODES)]
PATHS = [
    [TEAL] * len(START) + [colour] * len(nodes) + [SEA] * len(END)
    for colour, nodes in BRANCHES
]


def emit(line):
    sys.stdout.buffer.write((line + "\n").encode("utf-8"))


def label(x, y, words, size=16, colour=TEXT):
    emit(f'<text x="{x}" y="{y}" font-size="{size}" fill="{colour}">{escape(words)}</text>')


def path(d, colour=LINK, width=2, dashed=False):
    dash = ' stroke-dasharray="5 5"' if dashed else ""
    emit(f'<path d="{d}" stroke="{colour}" stroke-width="{width}"{dash} fill="none"/>')


def dot(x, y, r, colour):
    emit(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{colour}"/>')


def bar(x, y, w, h, colour):
    emit(f'<rect x="{x}" y="{y-h/2}" width="{w}" height="{h}" rx="1.5" fill="{colour}"/>')


def track(x, y, colours, step, height):
    for i, colour in enumerate(colours):
        bar(x + i * step, y, step - 1.5, height, colour)


def vertical_arrow(x, start, end, dashed=False):
    offset = -6 if end > start else 6
    path(f"M{x} {start} V{end}", dashed=dashed)
    path(f"M{x-5} {end+offset} L{x} {end} l5 {offset}")


def read(x, y, n, colour, step=20):
    bar(x - 7, y, (n - 1) * step + 14, 10, colour)
    for i in range(n):
        dot(x + i * step, y, 2.3, "white")


def pair(y):
    # The left mate reaches the fork. The right anchors the blue branch.
    left, right = START, BLUE_NODES[1:]
    path(f"M{left[-1][0]} {y} H{right[0][0]}", LINK, 1.5)
    for colour, nodes in [(TEAL, left), (BLUE, right)]:
        start, end = nodes[0][0] - 7, nodes[-1][0] + 7
        bar(start, y, end - start, 10, colour)
        for x, _ in nodes:
            dot(x, y, 2.3, "white")


def reads():
    label(0, 53, "Download by accession")
    label(0, 74, "ENA, DDBJ or NCBI SRA")
    vertical_arrow(0, 83, 98)
    # Raw reads are horizontal and independently positioned.
    for x, y, width in [
        (-86, 119, 36),
        (-72, 149, 40),
        (-38, 135, 36),
        (-22, 162, 36),
        (-10, 112, 34),
        (23, 149, 38),
        (46, 126, 40),
    ]:
        bar(x, y, width, 9, TEAL)
    label(0, 193, "or use local reads")


def preprocess():
    label(0, 53, "Clip adapters, polyG")
    label(0, 74, "and low-quality tails")
    for x, name, base, colour in [(-54, "Before", "T", "#fce5c1"), (54, "After", "A", "#d6e5f6")]:
        label(x, 97, name, 15)
        for y, offset, letter, fill in [
            (113, -8, "A", "white"),
            (135, 0, base, colour),
            (157, 8, "A", "white"),
        ]:
            bar(x - 34 + offset, y, 68, 10, TEAL)
            bar(x - 9, y, 18, 20, fill)
            label(x, y + 6, letter, 16, INK)
    bar(-26, 113, 13, 10, GOLD)
    path("M-11 135 H11 M5 130 L11 135 L5 140")
    label(0, 193, "19-mer-based correction")


def graph():
    label(0, 53, "Sparse closed syncmer")
    label(0, 74, "graph with automatic k")
    pair(94)
    for x, y in START + BLUE_NODES[1:]:
        path(f"M{x} 101 V{y-8}", PALE, 1.5)
    for colour, nodes in BRANCHES:
        route = [START[-1], *nodes, END[0]]
        path("M" + " L".join(f"{x} {y}" for x, y in route), colour, 3)
    path("M-80 139 H-40 M40 139 H80", LINK, 3)
    for colour, nodes in [(TEAL, START), *BRANCHES, (SEA, END)]:
        for x, y in nodes:
            dot(x, y, 6.5, colour)
    label(0, 193, "Pair supports blue path")


def catalogue():
    label(0, 53, "Full transcript catalog")
    for i, colours in enumerate(PATHS):
        y = 116 + i * 44
        label(-68, y + 5, f">tx{i+1}", 16, INK)
        track(-42, y, colours, 14, 13)
    label(0, 193, "One record per path")


def selection():
    for y in (307, 349):
        path(f"M-73 {y-8} h-7 v30 h7", LINK, 1.7)
        path(f"M61 {y} l5 5 10 -12", TEAL, 3)
    track(-65, 307, PATHS[0], 13, 10)
    track(-65, 322, PATHS[1], 13, 7)
    track(-65, 349, [BLUE] * 3 + [SEA] * 4, 13, 10)
    track(-65, 364, [BLUE] * 3 + [SEA] * 2, 13, 7)
    label(0, 400, "One transcript per")
    label(0, 421, "inferred isoform group")


def abundance():
    path("M16 296 V370", LINK, 1.5)
    for i, (y, offsets) in enumerate([(324, [0, 12, 25, 37]), (364, [8, 26])]):
        track(-82, y, PATHS[i], 10, 8)
        for j, x in enumerate(offsets):
            bar(-82 + x, y - 10 - (j % 3) * 7, 32, 4, LINK)
        bar(18, y - 8, 16 * len(offsets), 14, BRANCHES[i][0])
    label(0, 392, "Map short reads for")
    label(0, 413, "counts and TPM per")
    label(0, 434, "transcript and group")


def markers():
    single, duplicated, fragmented, missing = 300, 323, 346, 369
    emit('<g text-anchor="end">')
    label(-6, single + 5, "Single-copy")
    label(-6, duplicated + 5, "Duplicated")
    label(-6, fragmented + 5, "Fragmented")
    label(-6, missing + 5, "Missing")
    emit("</g>")

    # Each row represents a different marker with the same expected span.
    emit(f'<g stroke="{TEAL}" stroke-width="1.5">')
    for y in (single, duplicated - 6, duplicated + 6):
        bar(8, y, 84, 7, TEAL)
    for y in (fragmented, missing):
        bar(8, y, 84, 7, "white")
    bar(8, fragmented, 36, 7, TEAL)
    emit("</g>")
    label(0, 400, "BUSCO-like score")
    label(0, 420, "% complete lineage markers", 15)


def protein_search():
    label(-77, 304, "tx1", 16, INK)
    track(-56, 299, PATHS[0], 16, 10)

    # Stagger each strand's three starts in the direction of translation.
    for sign, y, start, end, direction in [("+", 321, -56, 86, 1), ("−", 351, 86, -56, -1)]:
        label(-77, y + 5, sign, 16, INK)
        wing = end - direction * 5
        for frame in range(3):
            x = start + direction * frame * 8
            row = y + (frame - 1) * 9
            path(f"M{x} {row} H{end} M{wing} {row-3} L{end} {row} L{wing} {row+3}", LINK, 1.7)

    # Link a local match in the bottom reverse frame to the protein.
    label(-53, 382, "Swiss-Prot")
    bar(-5, 377, 91, 7, PALE)
    left, right = 14, 54
    for x in (left, right):
        path(f"M{x} 360 V377", PALE, 1.5)
    for y in (360, 377):
        bar(left, y, right - left, 8, GOLD)
    label(0, 400, "Six-frame search")
    label(0, 420, "Hit ID, E-value, bit score")


def draw():
    emit("""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 489"
  role="img" aria-labelledby="title desc" font-family="Arial, Liberation Sans, Helvetica, sans-serif"
  font-weight="400" text-anchor="middle" stroke-linecap="round" stroke-linejoin="round">
<!-- Regenerate with python3 scripts/draw_workflow.py > docs/assets/workflow.svg -->
<title id="title">MinTx short-read assembly and transcript analysis</title>
<desc id="desc">MinTx downloads a public run by accession from ENA, DDBJ or NCBI SRA, or reads local files.
The scattered teal bars represent individual unaligned raw reads.
Automatic trimming clips adapters and terminal polyG. With usable scores it also clips low-quality tails.
Three read contexts are shown together for illustration. MinTx clips the gold tail from the top read.
With read correction enabled, assembly uses 19-mer counts. It does not align reads to take a vote.
Here it may replace T with A in the middle read because only A restores overlapping 19-mers
seen at least twice in the input. The other two A bases stay unchanged.
White dots on the read pair above the assembly graph mark closed syncmers.
These sites form a sparse de novo graph with automatic k selection.
A paired fragment links the fork to the blue branch. The blue and gold routes give two transcript FASTA records.
Solid arrows lead to default analyses. Ticks show one representative per inferred group.
Short reads mapped to the full catalog give counts and TPM for transcripts and groups.
Dashed arrows show optional analyses and on-demand reference downloads.
Each row shows a different lineage marker. Teal fills the expected span once for Single-copy and twice
in stacked hits for Duplicated. Fragmented shows a partial hit. The empty outline means Missing.
The BUSCO-like score is the percentage of lineage markers with a complete hit. Single-copy and duplicated
markers each count once. Complete hits on multiple transcripts alone cannot establish genomic duplication.
MinTx translates tx1 in three frames per strand. Staggered arrows point right on the plus strand and left
on the minus strand. Gold segments linked by guides show a local match between the bottom reverse frame
and a Swiss-Prot protein. Results include the hit ID, E-value and bit score.</desc>
<rect width="900" height="489" fill="white"/>""")
    steps = [
        ("RNA-seq reads", reads),
        ("Read preprocessing", preprocess),
        ("De novo assembly", graph),
        ("Transcript FASTA", catalogue),
    ]
    for x, (title, diagram) in zip(COLUMNS, steps):
        emit(f'<g transform="translate({x} 0)">')
        label(0, 26, title, 19, INK)
        diagram()
        emit("</g>")
    for x in (225, 450, 675):
        path(f"M{x-13} 132 h26 m-8 -7 8 7 -8 7", INK, 2.5)

    path("M788 205 V215 H112")
    label(225, 244, "Default analyses", 17, TEAL)
    label(675, 244, "Optional analyses", 17, TEAL)
    analyses = [
        ("Representatives", selection, False),
        ("Quantification", abundance, False),
        ("Marker completeness", markers, True),
        ("Protein annotation", protein_search, True),
    ]
    for x, (title, diagram, optional) in zip(COLUMNS, analyses):
        vertical_arrow(x, 215, 252, dashed=optional)
        emit(f'<g transform="translate({x} 0)">')
        label(0, 278, title, 19, INK)
        diagram()
        emit("</g>")

    # Reference resources are independent of graph construction.
    path("M563 451 H788", dashed=True)
    for x in COLUMNS[2:]:
        vertical_arrow(x, 451, 432, dashed=True)
    label(675, 477, "Download reference databases on demand", 16, INK)
    read(37, 463, 2, TEAL)
    label(140, 468, "Closed syncmers", 16)
    path("M237 463 H265", LINK, 1.5)
    bar(224, 463, 19, 9, TEAL)
    bar(258, 463, 19, 9, BLUE)
    label(357, 468, "Paired reads", 16)
    emit("</svg>")


if __name__ == "__main__":
    draw()
