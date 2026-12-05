"""Render three figures from the temporal food-web pilot's RDS results.

Run from any directory with Python, Matplotlib, Rscript and the R package jsonlite:
    python3 stability-pilot/plot-temporal-food-web.py
"""
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "peld-matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


PILOT = Path(__file__).resolve().parent
EXTRACT = r"""
x <- readRDS(commandArgs(trailingOnly = TRUE)[1])
long <- x$results$long_partial$documented
short_five <- x$results$short_matched_four$documented$link_turnover
short_six <- x$results$short_matched_five$documented$link_turnover
stopifnot(identical(short_five[, 1:2], short_six[, 1:2]))
coverage <- long$group_coverage
blocks <- lapply(which(coverage$catalogued > 0), function(i) {
  d <- long$block_turnover[[i]]$sorensen
  list(resource = coverage$resource_group[i], consumer = coverage$consumer_group[i],
       links = coverage$catalogued[i], sampled = coverage$annual_pairs[i],
       turnover = unname(d[is.finite(d)]))
})
crab <- "crustaceos::Callinectes sapidus"
prey_ids <- which(long$edges$to == crab & long$edges$resource_group == "macrofauna_bentonica")
prey <- long$states[, prey_ids, drop = FALSE]
detections <- data.frame(
  month = rownames(prey), setNames(as.data.frame(prey), long$edges$resource[prey_ids]),
  check.names = FALSE
)
rownames(detections) <- NULL
data <- list(blocks = blocks, contrasts = data.frame(
  first = short_five$first, second = short_five$second,
  without = short_five$sorensen, with = short_six$sorensen),
  traits = long$benthic_traits[[crab]], detections = detections)
cat(jsonlite::toJSON(data, auto_unbox = TRUE, na = "null", digits = 12))
"""
# Rscript supplies each following argument to the R code after -e.
data = json.loads(subprocess.check_output(
    ["Rscript", "--vanilla", "-e", EXTRACT, str(PILOT / "temporal-food-web-results.rds")],
    text=True,
))

INK = "#20313D"
MUTED = "#49616E"
GRID = "#DCE6E9"
TEAL = "#007A78"
ORANGE = "#B64418"
FAINT = "#B5C4CB"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.edgecolor": FAINT,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "axes.axisbelow": True,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})
GROUPS = {
    "macrofauna_bentonica": "Benthos",
    "peixes": "Fish",
    "crustaceos": "Crustaceans",
    "aves": "Birds",
}

def heading(fig, title, subtitle):
    fig.text(0.055, 0.96, title, size=21, weight="bold", va="top")
    fig.text(0.055, 0.906, subtitle, size=11.5, color=MUTED, va="top")


def save(fig, filename, note):
    fig.text(0.055, 0.04, note, color=MUTED, size=10, va="bottom", linespacing=1.5)
    fig.savefig(PILOT / filename, dpi=185)
    plt.close(fig)


def block_label(block):
    return f"{GROUPS[block['resource']]} → {GROUPS[block['consumer']]}"


def draw_blocks():
    order = [
        "Benthos → Crustaceans", "Benthos → Fish",
        "Fish → Crustaceans", "Crustaceans → Crustaceans",
        "Fish → Birds", "Crustaceans → Birds",
    ]
    blocks = {block_label(block): block for block in data["blocks"]}
    fig, ax = plt.subplots(figsize=(11.2, 6.7))
    heading(fig, "Potential feeding-link turnover by group",
            "Patos Lagoon, 2000–2016 · Same calendar month in successive years")
    fig.subplots_adjust(left=0.25, right=0.75, top=0.79, bottom=0.19)
    for y, name in enumerate(order):
        block = blocks[name]
        values = np.atleast_1d(block["turnover"])
        counts = Counter(values)
        ax.axhline(y, color=GRID, lw=0.7)
        ax.scatter(list(counts), [y] * len(counts),
                   s=[12 + 4.5 * n for n in counts.values()], c=TEAL,
                   alpha=0.75, edgecolors="white", linewidths=0.7, clip_on=False, zorder=3)
        if len(values):
            median = np.median(values)
            ax.vlines(median, y - 0.30, y + 0.30, color=ORANGE, lw=2.2, zorder=4)
        ax.text(1.075, y, f"{len(values)} / {block['sampled']}", ha="left", va="center",
                transform=ax.get_yaxis_transform(), color=MUTED)
        ax.text(1.42, y, str(block["links"]), ha="right", va="center",
                transform=ax.get_yaxis_transform(), color=MUTED)
    ax.text(1.075, 1.03, "Pairs used /\nsampled", transform=ax.transAxes,
            va="bottom", size=10, weight="bold")
    ax.text(1.42, 1.03, "Catalogued\nlinks", transform=ax.transAxes,
            va="bottom", ha="right", size=10, weight="bold")
    ax.set(yticks=range(len(order)), yticklabels=order, ylim=(len(order) - 0.45, -0.55),
           xlim=(-0.055, 1.055), xticks=np.linspace(0, 1, 6),
           xlabel="Sørensen turnover · 0 = identical, 1 = complete turnover")
    ax.tick_params(axis="y", length=0, pad=12)
    ax.grid(axis="x", color=GRID, lw=0.8)
    save(fig, "food-web-turnover-by-group.png",
         "Dot area increases with the number of comparisons. Orange marks the median.\n"
         "Informative pairs have ≥1 potential link on either date. Some bird and fish diet records pool estuary and coastal sites.")


def draw_zooplankton():
    pairs = [p for p in data["contrasts"] if p["without"] is not None and p["with"] is not None]
    changed = [p for p in pairs if abs(p["with"] - p["without"]) > 1e-10]
    counts = Counter((p["without"], p["with"]) for p in pairs)
    fig, (ax, detail) = plt.subplots(1, 2, figsize=(11.2, 6.2), gridspec_kw={"width_ratios": [1.12, 1]})
    heading(fig, "Adding the documented zooplankton link",
            f"Matched 2009–2013 calendar · {len(pairs) - len(changed)} of {len(pairs)} annual comparisons were identical")
    fig.subplots_adjust(left=0.12, right=0.96, top=0.79, bottom=0.21, wspace=0.70)
    ax.plot([0, 1], [0, 1], color=FAINT, lw=1.1, linestyle="--")
    for (without, with_zoo), count in counts.items():
        equal = abs(without - with_zoo) <= 1e-10
        ax.scatter(without, with_zoo, s=22 + 15 * count, color=TEAL if equal else ORANGE,
                   alpha=0.8, edgecolors="white", linewidths=0.7, zorder=3)
    ax.set(xlim=(-0.045, 1.045), ylim=(-0.045, 1.045), aspect="equal",
           xticks=np.linspace(0, 1, 6), yticks=np.linspace(0, 1, 6),
           xlabel="Sørensen turnover without zooplankton", ylabel="Turnover with zooplankton")
    ax.grid(color=GRID, lw=0.8)
    ax.set_title("All matched comparisons", loc="left", weight="bold", pad=10)

    for y, pair in enumerate(changed):
        old, new = pair["without"], pair["with"]
        detail.plot([old, new], [y, y], color=FAINT, lw=2)
        detail.scatter([old, new], [y, y], color=[TEAL, ORANGE], s=57, zorder=3)
        for value in (old, new):
            detail.text(value, y - 0.16, f"{value:.2f}", ha="center", va="bottom", size=10)
    dates = [f"{p['first']} → {p['second']}" for p in changed]
    upper = min(1.0, max(0.3, max((p["with"] for p in changed), default=0) + 0.1))
    detail.set(xlim=(-0.04, upper + 0.02), ylim=(len(changed) - 0.45, -0.60),
               xticks=np.arange(0, upper + 1e-10, 0.1), yticks=range(len(dates)), yticklabels=dates,
               xlabel="Sørensen turnover")
    detail.tick_params(axis="y", length=0, pad=8)
    detail.grid(axis="x", color=GRID, lw=0.8)
    detail.set_title("Comparisons that changed", loc="left", weight="bold", pad=10)
    detail.scatter([], [], color=TEAL, s=38, label="Without")
    detail.scatter([], [], color=ORANGE, s=38, label="With")
    detail.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False)
    save(fig, "food-web-zooplankton-contrast.png",
         "Both panels use the same calendar. The added potential link is Ceratoneis closterium → Acartia tonsa.\n"
         "Dot area in the left panel increases with the number of comparisons.")


def month_date(month):
    return np.datetime64(month + "-01")


def draw_traits():
    traits = data["traits"]
    monthly = [r for r in traits["monthly"] if r["fdis"] is not None]
    annual = [r for r in traits["annual"] if r["centroid_shift"] is not None]
    species = [s for s in data["detections"][0] if s != "month"]
    assert len(species) == traits["documented_benthic_prey"]
    detections = {row["month"]: row for row in data["detections"]}
    fig, (prey, spread, shift) = plt.subplots(
        3, 1, sharex=True, figsize=(11.2, 8.15), gridspec_kw={"height_ratios": [1.65, 1, 1]},
    )
    heading(fig, "Blue crab’s potential benthic prey through time",
            f"Callinectes sapidus · {len(monthly)} months with functional dispersion and {len(annual)} annual trait comparisons")
    fig.subplots_adjust(left=0.245, right=0.95, top=0.81, bottom=0.165, hspace=0.57)
    for y, name in enumerate(species):
        dates = [month_date(r["month"]) for r in monthly]
        states = [detections[r["month"]][name] for r in monthly]
        prey.scatter(dates, [y] * len(dates), s=23, marker="s",
                     c=[TEAL if v else GRID for v in states],
                     edgecolors=[TEAL if v else FAINT for v in states], linewidths=0.45, zorder=3)
    prey.set(yticks=range(len(species)), yticklabels=species,
             ylim=(len(species) - 0.55, -0.55))
    for label in prey.get_yticklabels():
        label.set_fontstyle("italic")
    prey.tick_params(axis="y", length=0, pad=10)
    prey.set_title("Monthly availability of the four documented prey", loc="left", weight="bold", pad=10)
    prey.legend(handles=[
        Line2D([], [], linestyle="none", marker="s", color=TEAL, label="Detected"),
        Line2D([], [], linestyle="none", marker="s", markerfacecolor=GRID,
               markeredgecolor=FAINT, label="Sampled, undetected"),
    ], loc="upper right", bbox_to_anchor=(1, 1.37), frameon=False, ncol=2, fontsize=9.5)

    spread.scatter([month_date(r["month"]) for r in monthly], [r["fdis"] for r in monthly],
                   color=TEAL, edgecolors="white", linewidths=0.5, s=36, zorder=3)
    spread.set(ylim=(0, 0.6), yticks=[0, 0.2, 0.4, 0.6], ylabel="FDis")
    spread.set_title("Trait dispersion within each month", loc="left", weight="bold", pad=8)
    shift.scatter([month_date(r["second"]) for r in annual], [r["centroid_shift"] for r in annual],
                  color=ORANGE, edgecolors="white", linewidths=0.5, s=36, zorder=3)
    shift.set(ylim=(-0.022, 0.39), yticks=[0, 0.1, 0.2, 0.3],
              ylabel="Distance", xlabel="Calendar year · annual shifts are plotted at the second date")
    shift.set_title("Year-to-year shift in mean prey traits", loc="left", weight="bold", pad=8)
    shift.xaxis.set_major_locator(mdates.YearLocator(base=2))
    shift.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    shift.set_xlim(np.datetime64("1999-11-01"), np.datetime64("2016-09-01"))
    for ax in (prey, spread, shift):
        ax.grid(axis="x", color=GRID, lw=0.7)
    for ax in (spread, shift):
        ax.grid(axis="y", color=GRID, lw=0.7)
    save(fig, "food-web-blue-crab-traits.png",
         "Blank months lack qualifying comparisons. Traits describe body shape, mobility and living habit.\n"
         "FDis measures spread in trait space. Centroid distance measures change in the average trait profile.")


draw_blocks()
draw_zooplankton()
draw_traits()
