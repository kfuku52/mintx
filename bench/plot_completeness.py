"""Compare MinTx and official BUSCO completeness per run.

Read matched marker counts from a TSV. Write PNG, PDF and SVG figures and
report the mean paired difference and mean absolute error per lineage in
percentage points. Each run has equal weight within its panel.
"""

import argparse
import csv
from collections import Counter
from io import StringIO
from pathlib import Path
from statistics import mean
from typing import NamedTuple

LINEAGES = {
    "eukaryota_odb12.2": ("Eukaryota", 125),
    "bacteria_odb12": ("Bacteria", 116),
}
COHORTS = {
    "phase1": ("Phase 1", "o", "#006DA8"),
    "hold": ("Hold", "D", "#C54C08"),
    "animals": ("Animals", "^", "#007A61"),
}
TOOLS = ("mintx", "busco")
REQUIRED = {"run", "species", "cohort", "lineage", "n", "fasta_sha256"} | {
    f"{tool}_{key}" for tool in TOOLS for key in "CSDFM"
}
INK, MUTED, RULE = "#162D40", "#445B6B", "#728593"


class Run(NamedTuple):
    run: str
    species: str
    cohort: str
    n: int
    mintx: int
    busco: int

    @property
    def xy(self):
        return 100 * self.busco / self.n, 100 * self.mintx / self.n


def read_runs(path):
    """Validate matched rows and keep every run in its own lineage panel."""
    groups = {key: [] for key in LINEAGES}
    runs, hashes = set(), set()
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        header = reader.fieldnames or []
        for key in sorted(REQUIRED):
            if header.count(key) != 1:
                raise ValueError(f"expected one {key} column")
        for row in reader:
            where = f"line {reader.line_num}"
            for key in REQUIRED:
                row[key] = (row[key] or "").strip()
                if not row[key]:
                    raise ValueError(f"{where} missing {key}")
            run, digest = row["run"], row["fasta_sha256"].lower()
            if run in runs or digest in hashes:
                raise ValueError(f"{where} duplicate run or FASTA hash")
            runs.add(run)
            hashes.add(digest)
            lineage = row["lineage"]
            if lineage not in LINEAGES or row["cohort"] not in COHORTS:
                raise ValueError(f"{where} unknown lineage or cohort")
            n = LINEAGES[lineage][1]
            if row["n"] != str(n):
                raise ValueError(f"{where} expected n = {n} for {lineage}")
            complete = []
            for tool in TOOLS:
                values = [row[f"{tool}_{key}"] for key in "CSDFM"]
                if not all(value.isdecimal() for value in values):
                    raise ValueError(
                        f"{where} expected nonnegative integer {tool} counts"
                    )
                c, s, d, f, m = map(int, values)
                if c != s + d or c + f + m != n:
                    raise ValueError(f"{where} inconsistent {tool} counts")
                complete.append(c)
            groups[lineage].append(
                Run(run, row["species"], row["cohort"], n, *complete)
            )
    if not runs:
        raise ValueError("no matched runs")
    return groups


def metrics(runs):
    """Signed MinTx minus BUSCO mean and MAE in points within one lineage."""
    deltas = [r.mintx - r.busco for r in runs]
    return 100 * mean(deltas) / runs[0].n, 100 * mean(map(abs, deltas)) / runs[0].n


def labels(runs):
    names = [r.species.split()[0] for r in runs]
    for name, run in zip(names, runs):
        peers = [r.run for r, genus in zip(runs, names) if genus == name]
        if len(peers) > 1:
            length = 4
            while len({peer[-length:] for peer in peers}) < len(peers):
                length += 1
            name += " " + run.run[-length:]
        yield name


def draw_runs(ax, runs):
    """Place symbols and labels at 72 dpi, where one display unit is a point."""
    label_style = {"fontsize": 9, "fontstyle": "italic", "ha": "center", "va": "center"}
    # Nest coincident symbols without moving the measured coordinates.
    remaining = Counter(r.xy for r in runs)
    annotations = []
    for r, name in zip(runs, labels(runs)):
        _, marker, color = COHORTS[r.cohort]
        remaining[r.xy] -= 1
        size = 8 + 3 * min(remaining[r.xy], 2)
        ax.plot(
            *r.xy, marker=marker, color=color, ms=size, mec="white", mew=0.9, zorder=3
        )
        text = ax.text(
            0, 0, name, bbox={"color": "white", "pad": 0.7}, zorder=4, **label_style
        )
        x, y = ax.transData.transform(r.xy)
        annotations.append((x, y, size * 0.75, text))

    # A greedy placement can box in later labels. Try each starting point
    # before spreading labels farther out and allowing tight routes.
    for start in range(len(annotations)):
        order = annotations[start:] + annotations[:start]
        leaders = _place_labels(ax, order, spread=False)
        if leaders is not None:
            break
    else:
        leaders = _place_labels(ax, annotations, spread=True)
    for px, py, dx, dy in leaders:
        line = ax.transData.inverted().transform([(px, py), (px + dx, py + dy)])
        ax.plot(*line.T, color=RULE, linewidth=0.65, zorder=2)


def _place_labels(ax, annotations, spread):
    """Place labels in display coordinates, returning the leaders if all fit."""
    import numpy as np

    margin_x, margin_y = 3, 2

    def segment_distance(px, py, dx, dy, x, y):
        # Clamp the projection to the segment. Candidates shorter than one
        # point, including zero-length ones, are inside the source marker.
        u, v = x - px, y - py
        t = np.clip((u * dx + v * dy) / np.maximum(dx * dx + dy * dy, 1), 0, 1)
        return np.hypot(u - t * dx, v - t * dy)

    def straddles(px, py, dx, dy, x, y, ex, ey):
        # The second segment has endpoints on opposite sides of the first line.
        side = (x - px) * dy - (y - py) * dx
        return side * (side + ex * dy - ey * dx) < 0

    def crosses(px, py, dx, dy, x, y, w, h):
        # Leave one point around the patch for its border and the leader stroke.
        w, h = w - margin_x + 1, h - margin_y + 1
        # A segment and label must overlap on both axes and the segment normal.
        u, v = x - px, y - py
        return (
            (abs(u - dx / 2) < w + abs(dx) / 2)
            & (abs(v - dy / 2) < h + abs(dy) / 2)
            & (abs(u * dy - v * dx) < w * abs(dy) + h * abs(dx))
        )

    renderer = ax.figure.canvas.get_renderer()
    points = np.array([(x, y) for x, y, _, _ in annotations])
    occupied = [(x, y, r, r) for x, y, r, _ in annotations]
    x0, y0, x1, y1 = ax.bbox.extents
    leaders = []
    for px, py, _, text in annotations:
        text.update_bbox_position_size(renderer)
        box = text.get_bbox_patch().get_window_extent()
        w, h = box.width / 2 + margin_x, box.height / 2 + margin_y
        x, y = np.meshgrid(
            np.arange(x0 + w + 2, x1 - w, 3), np.arange(y0 + h + 2, y1 - h, 3)
        )
        # Aim at the middle of a label's side when possible. In a crowded
        # layout use the nearest edge to leave room for other leaders.
        nearby = np.count_nonzero(np.hypot(*(points - [px, py]).T) < max(18, w))
        dx = np.clip(px, x - w, x + w) - px
        dy = np.clip(py, y - h, y + h) - py
        if not spread:
            dy = np.where(dx == 0, dy, y - py)
        candidate = px, py, dx, dy
        gap = np.hypot(dx, dy)
        draw_leader = (gap > 9) | (nearby > 1)
        # Prefer short sideways leaders without forcing wide labels far away.
        target = min(6 * nearby, 40 if spread else 18)
        cost = abs(gap - target) + 0.1 * np.hypot(x - px, y - py)
        if nearby > 1:
            cost += (nearby - 1 if spread else 1) * np.maximum(0, target - abs(dx))
        cost += 9 * (abs(x - x0 - y + y0) < w + h)
        # Exclude overlaps and blocked leaders. Prefer the label's own point.
        penalty = np.zeros_like(gap)
        for j, (ox, oy, ow, oh) in enumerate(occupied):
            u, v = abs(x - ox) - w, abs(y - oy) - h
            cost[(u < ow) & (v < oh)] = np.inf
            if j < len(points):
                distance = np.hypot(np.maximum(u, 0), np.maximum(v, 0))
                cost += np.maximum(gap - distance, 0)
                # A leader cannot clear a marker by more than its start does.
                if (ox, oy) != (px, py):
                    radius = min(ow, np.hypot(ox - px, oy - py))
                    clearance = segment_distance(*candidate, ox, oy)
                    penalty += 5 * np.maximum(0, radius - clearance)
            else:
                cost[crosses(*candidate, ox, oy, ow, oh)] = np.inf
        # Also avoid covering an earlier leader with a new label.
        for leader in leaders:
            cost[crosses(*leader, x, y, w, h)] = np.inf
            # For disjoint segments the closest pair includes an endpoint.
            # Starts are already protected by the marker checks above.
            lx, ly, ex, ey = leader
            separation = np.minimum(
                segment_distance(*candidate, lx + ex, ly + ey),
                segment_distance(*leader, px + dx, py + dy),
            )
            crossing = straddles(*candidate, *leader) & straddles(*leader, *candidate)
            separation[crossing] = 0
            penalty += np.maximum(0, 4.5 - separation)
        if spread:
            # In dense clusters keep the label constraints, but allow the
            # least costly conflict, weighting markers above line spacing.
            cost += 20 * draw_leader * penalty
        else:
            cost[draw_leader & (penalty > 0)] = np.inf
        if not np.isfinite(cost).any():
            if not spread:
                return None
            raise ValueError(f"no room for label {text.get_text()}")
        i = cost.argmin()
        cx, cy = x.flat[i], y.flat[i]
        occupied.append((cx, cy, w, h))
        if draw_leader.flat[i]:
            leaders.append((px, py, dx.flat[i], dy.flat[i]))
    # Commit positions only once every label fits.
    for (_, _, _, text), (x, y, _, _) in zip(annotations, occupied[len(points) :]):
        text.set_position(ax.transData.inverted().transform((x, y)))
    return leaders


def panel(ax, lineage, runs):
    from matplotlib.ticker import MaxNLocator

    name, n = LINEAGES[lineage]
    ax.set_title(name, loc="left", fontsize=14, weight="bold", pad=32)
    count = "1 run" if len(runs) == 1 else f"{len(runs)} runs"
    ax.set_title(
        f"{count}  ·  {n} markers", loc="right", fontsize=10, color=MUTED, pad=32
    )
    values = [value for r in runs for value in r.xy] or [0, 100]
    low, high = min(values), max(values)
    pad = max(4, (high - low) * 0.12)
    margin = min(5, 0.06 * (high - low + 2 * pad))
    limits = max(-margin, low - pad), min(100 + margin, high + pad)
    ticks = MaxNLocator(nbins=6, integer=True, steps=[1, 2, 2.5, 5, 10]).tick_values(
        *limits
    )
    ticks = [t for t in ticks if 0 <= t <= 100]
    ax.set(
        xticks=ticks,
        yticks=ticks,
        xlim=limits,
        ylim=limits,
        aspect="equal",
        xlabel="Official BUSCO complete (%)",
    )
    ax.tick_params(length=0, pad=6, colors=MUTED)
    ax.spines[:].set_visible(False)
    ax.grid(color="#DFE6EB", linewidth=0.65)
    ax.plot(limits, limits, "--", linewidth=1.2, color=RULE)
    if not runs:
        return
    signed, mae = metrics(runs)
    ax.text(
        0,
        1.035,
        f"Mean (MinTx − BUSCO)  {signed:+.2f} pp",
        transform=ax.transAxes,
        color=MUTED,
    )
    ax.text(
        1, 1.035, f"MAE  {mae:.2f} pp", ha="right", transform=ax.transAxes, color=MUTED
    )
    draw_runs(ax, runs)


def render(groups, prefix):
    import matplotlib as mpl
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    with mpl.rc_context(
        {
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "mintx-completeness",
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.labelpad": 9,
        }
    ):
        fig = Figure(figsize=(10.5, 6.5), dpi=72)
        FigureCanvasAgg(fig)
        fig.text(0.075, 0.93, "Marker completeness by run", fontsize=18, weight="bold")
        represented = {r.cohort for runs in groups.values() for r in runs}
        keys = [
            Line2D([], [], marker=m, color=c, ls="", ms=7, label=name)
            for cohort, (name, m, c) in COHORTS.items()
            if cohort in represented
        ]
        keys.append(
            Line2D([], [], color=RULE, linestyle="--", lw=1.2, label="Equal scores")
        )
        fig.legend(
            handles=keys,
            ncol=len(keys),
            loc="center right",
            bbox_to_anchor=(0.97, 0.944),
            frameon=False,
            borderaxespad=0,
            handletextpad=0.5,
            columnspacing=1.5,
        )
        width, height = fig.get_size_inches() * fig.dpi
        side = height - 150
        for i, lineage in enumerate(LINEAGES):
            left = 57 + (side + 41) * i
            ax = fig.add_axes([left / width, 57 / height, side / width, side / height])
            if i == 0:
                ax.set_ylabel("MinTx complete (%)")
            panel(ax, lineage, groups[lineage])
        for extension in ("png", "pdf"):
            fig.savefig(f"{prefix}.{extension}", dpi=300)
        # Matplotlib leaves trailing spaces on lines of SVG path coordinates.
        svg = StringIO()
        fig.savefig(svg, format="svg", metadata={"Date": None})
        Path(f"{prefix}.svg").write_text(
            "".join(line.rstrip() + "\n" for line in svg.getvalue().splitlines()),
            encoding="utf-8",
        )
        return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Matched TSV")
    parser.add_argument("--out", type=Path, required=True, help="Output file prefix")
    args = parser.parse_args()
    try:
        groups = read_runs(args.input)
        render(groups, args.out)
    except (OSError, ValueError, ImportError, csv.Error) as error:
        parser.error(str(error))
    print("lineage\truns\tmarkers\tmean_mintx_minus_busco_pp\tmae_pp")
    for lineage, runs in groups.items():
        if runs:
            signed, mae = metrics(runs)
            print(f"{lineage}\t{len(runs)}\t{runs[0].n}\t{signed:+.4f}\t{mae:.4f}")


if __name__ == "__main__":
    main()
