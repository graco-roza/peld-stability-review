"""Generate coverage figures from aggregate audit tables."""
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "peld-matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path("research-development")
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)
GROUPS = ["Phytoplankton", "Zooplankton", "Ichthyoplankton", "Benthos", "Fish", "Crustaceans", "Birds"]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.titlesize": 12})

def read(name, **kwargs):
    return pd.read_csv(TABLES / f"{name}.csv", **kwargs)

def save(fig, name):
    fig.savefig(FIGURES / f"{name}.png", dpi=205, bbox_inches="tight", facecolor="white", pad_inches=0.16)
    plt.close(fig)

cal = read("biological-month-index")
physical = read("physical-month-support")
climate = read("climate-month-index")
months = pd.period_range("1993-01", "2026-03", freq="M")
row_names = GROUPS + ["ANA basin precipitation", "NOAA ONI", "Porto Rei salinity",
                      "Porto Rei water temperature", "Phytoplankton chemistry"]
steps = np.zeros((len(row_names), len(months)))

def indexes(mask):
    return months.get_indexer(pd.PeriodIndex(mask, freq="M"))

for i, group in enumerate(GROUPS):
    subset = cal[cal.group.eq(group)]
    for period, fill in [("focal", 1), ("zooplankton restricted record", 2)]:
        steps[i, indexes(subset.loc[subset.period.eq(period), "month"])] = fill
for name, col in [("ANA basin precipitation", "precipitation"), ("NOAA ONI", "ONI")]:
    steps[row_names.index(name), indexes(climate.loc[climate[col], "month"])] = 3
for key in ["Porto Rei salinity", "Porto Rei water temperature"]:
    d = physical[physical.series.eq(key)]
    steps[row_names.index(key), indexes(d.loc[d.observed.ge(20), "month"])] = 3
d = physical[physical.series.isin(["Ammonium", "Nitrite+Nitrate", "Phosphate", "Silicate", "Chlorophyll a"])]
observed = d.groupby("month")["observed"].min()
steps[row_names.index("Phytoplankton chemistry"), indexes(observed[observed.gt(0)].index)] = 3
times = [mdates.date2num(months[0].start_time), mdates.date2num((months[-1] + 1).start_time)]
colours = ["#eff1f3", "#28668d", "#d4a25a", "#497a68"]
fig, ax = plt.subplots(figsize=(11.1, 4.5))
ax.imshow(steps, aspect="auto", interpolation="nearest", cmap=ListedColormap(colours),
          norm=BoundaryNorm(np.arange(-0.5, 4.5), 4), extent=[*times, len(row_names) - 0.5, -0.5])
ax.axhline(6.5, lw=2, color="white")
ax.xaxis.set_major_locator(mdates.YearLocator(5))
ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
ax.set(yticks=np.arange(len(row_names)), yticklabels=row_names, xlabel="Year",
       title="Biological and environmental observation calendars")
ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(colours,
    ["Unavailable", "Biological month", "Restricted zooplankton record", "Environmental coverage"])],
    ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.19), frameon=False, fontsize=9)
save(fig, "coverage-calendar")

matrix = read("overlap-screened-focal-months", index_col=0).loc[GROUPS, GROUPS]
public = read("public-overlap-location-screen")
mapped = public[public.group_1.isin(GROUPS) & public.group_2.isin(GROUPS)]
labels = ["Phyto.", "Zoo.", "Ichthyo.", "Benthos", "Fish", "Crust.", "Birds"]
same_day = pd.DataFrame(np.nan, index=GROUPS, columns=GROUPS)
for rec in mapped.itertuples():
    same_day.loc[rec.group_1, rec.group_2] = rec.days_with_stations_within_100m
    same_day.loc[rec.group_2, rec.group_1] = rec.days_with_stations_within_100m
fig, axes = plt.subplots(1, 2, figsize=(10.7, 4.6), layout="constrained")
for ax, data, title in zip(axes, [matrix, same_day],
                           ["A   Shared months in the project", "B   Published same-day matches within 100 m"]):
    values = data.to_numpy(dtype=float)
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#ebedef")
    im = ax.imshow(values, cmap=cmap, vmin=0)
    vmax = np.nanmax(values)
    for i, j in np.ndindex(values.shape):
        value = values[i, j]
        ax.text(j, i, "—" if np.isnan(value) else format(value, ".0f"), ha="center",
                va="center", color="white" if value > vmax * .58 else "#182532", fontsize=9)
    ax.set(xticks=range(7), xticklabels=labels, yticks=range(7), yticklabels=labels, title=title)
    ax.tick_params(length=0)
    ax.tick_params(axis="x", labelrotation=38)
    for spine in ax.spines.values():
        spine.set_visible(False)
save(fig, "overlap-matrices")

traits = read("trait-coverage")
domains = ["feeding", "trophic_position", "habitat", "salinity_tolerance", "mobility",
           "body_size", "generation_time", "reproduction"]
short = ["Feeding", "Trophic\nposition", "Habitat", "Salinity\ntolerance", "Mobility",
         "Body size", "Generation\ntime", "Reproduction"]
def pivot(col):
    return traits.pivot(index="group", columns="domain", values=col).loc[GROUPS, domains].to_numpy()
counts, totals = pivot("any_annotation"), pivot("detected_species")
fig, ax = plt.subplots(figsize=(10.1, 4.25), layout="constrained")
ax.imshow(counts / totals, cmap="Greens", vmin=0, vmax=1, aspect="auto")
for i, j in np.ndindex(counts.shape):
    ax.text(j, i, f"{counts[i,j]}/{totals[i,j]}", ha="center", va="center",
            color="white" if counts[i,j]/totals[i,j] > 0.65 else "#182532", fontsize=9)
ax.set(xticks=range(len(short)), xticklabels=short, yticks=range(7), yticklabels=GROUPS,
       title="Trait fields populated in the harmonized occurrence workbook")
ax.tick_params(length=0)
for spine in ax.spines.values():
    spine.set_visible(False)
save(fig, "trait-coverage")
