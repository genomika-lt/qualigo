# pylint: disable=undefined-variable
"""
photolitho_plots.py

Figures for the photolithography module (picked up by MultiQC as
`*_mqc.png` custom-content images):

  *_pl_spatial_mqc.png    tile maps on the physical array (reads, perfect
                          reads, deletion / substitution / insertion rate,
                          deletion z-score vs. the array mean)
  *_pl_cycles_mqc.png     per-cycle error rates (spikes marked), deletion
                          rate per quadrant and zone, spatial dispersion per
                          cycle, residual maps of the most spatially
                          localised cycles
  *_pl_light_mqc.png      stray light / depletion curves, 3'-neighbour
                          matrix, nucleotide bias, purine crowding, error vs.
                          synthesis index
"""

import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.stderr = open(snakemake.log[0], "w")

I = snakemake.input
O = snakemake.output
sample = snakemake.params.samples
tile_px = int(snakemake.params.tile_px)
_chip = str(pd.read_csv(I.design_qc)["chip"].iloc[0])  # "<width>x<height>"
chip_w, chip_h = (int(v) for v in _chip.lower().split("x"))
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10})


def strip_sample(label):
    """Drop the leading '<sample> ' of a series / row label."""
    label = str(label)
    return label[len(sample) + 1:] if label.startswith(sample + " ") else label


def grid(tiles, col):
    nr = int(np.ceil(chip_h / tile_px))
    nc = int(np.ceil(chip_w / tile_px))
    g = np.full((nr, nc), np.nan)
    t = tiles[(tiles.tile_r < nr) & (tiles.tile_c < nc)]
    g[t.tile_r.values, t.tile_c.values] = t[col].values
    return g


def show(ax, g, title, cmap="viridis", center=None, pct=(2, 98)):
    v = g[~np.isnan(g)]
    if v.size == 0:
        ax.set_axis_off()
        return
    if center is not None:
        lim = np.nanpercentile(np.abs(v - center), pct[1]) or 1
        vmin, vmax = center - lim, center + lim
    else:
        vmin, vmax = np.nanpercentile(v, pct)
    im = ax.imshow(g, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest",
                   extent=(0, chip_w, chip_h, 0))
    ax.set_title(title)
    ax.set_xlabel("pixel column")
    ax.set_ylabel("pixel row")
    plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)


# ------------------------------------------------------------------ spatial
tiles = pd.read_csv(I.tiles)
fig, axs = plt.subplots(2, 3, figsize=(18, 7.2), constrained_layout=True)
show(axs[0, 0], grid(tiles, "reads"), "reads per tile", "magma")
show(axs[0, 1], grid(tiles, "perfect_frac"), "perfect-read fraction", "viridis")
show(axs[0, 2], grid(tiles, "del_z"), "deletion z-score vs array mean", "RdBu_r",
     center=0)
show(axs[1, 0], grid(tiles, "del_rate"), "deletion rate", "inferno")
show(axs[1, 1], grid(tiles, "mism_rate"), "substitution rate", "inferno")
show(axs[1, 2], grid(tiles, "ins_rate"), "insertion rate", "inferno")
fig.suptitle(f"{sample}: spatial error maps ({tile_px}px tiles)", fontweight="bold")
fig.savefig(O.spatial, dpi=110)
plt.close(fig)

# ------------------------------------------------------------------- cycles
cyc = pd.read_csv(I.cycles)
# hide cycles used by very few oligos (rates from a handful of bases)
_rate_cols = [c for c in cyc.columns if c.endswith("_rate") or c.startswith("del_rate_")]
cyc.loc[cyc["low_coverage"], _rate_cols] = np.nan
CR = np.load(I.cycle_region)
resid = CR["residual"]
region_px = int(CR["region_px"])
nrc = int(CR["n_region_cols"])
fig = plt.figure(figsize=(18, 10), constrained_layout=True)
gs = fig.add_gridspec(3, 3)
ax = fig.add_subplot(gs[0, :])
for col, lab in (("del_rate", "deletion"), ("mism_rate", "substitution"),
                 ("stray_ins_rate", "stray-light insertion")):
    ax.plot(cyc.cycle, cyc[col], lw=1, label=lab)
sp = cyc[cyc.del_spike]
ax.scatter(sp.cycle, sp.del_rate, color="red", zorder=3, s=18, label="deletion spike")
loc = cyc[cyc.spatially_localised]
ax.scatter(loc.cycle, loc.del_rate, facecolor="none", edgecolor="black", s=60,
           zorder=4, label="spatially localised")
ax.set_xlabel("synthesis cycle")
ax.set_ylabel("rate")
ax.set_title("error rate per synthesis cycle")
ax.legend(ncol=5, fontsize=8)

ax = fig.add_subplot(gs[1, 0])
for q in ("TL", "TR", "BL", "BR"):
    ax.plot(cyc.cycle, cyc[f"del_rate_{q}"], lw=0.8, label=q)
ax.set_title("deletion rate per cycle by quadrant")
ax.set_xlabel("synthesis cycle")
ax.legend(fontsize=8)
ax = fig.add_subplot(gs[1, 1])
for z in ("corner", "edge", "inner_border", "middle"):
    ax.plot(cyc.cycle, cyc[f"del_rate_{z}"], lw=0.8, label=z)
ax.set_title("deletion rate per cycle by zone")
ax.set_xlabel("synthesis cycle")
ax.legend(fontsize=8)
ax = fig.add_subplot(gs[1, 2])
ax.plot(cyc.cycle, cyc.spatial_dispersion, lw=1, color="0.3")
ax.scatter(loc.cycle, loc.spatial_dispersion, color="red", s=18, zorder=3)
ax.axhline(1, ls="--", color="0.6", lw=0.8)
ax.set_title("cycle x region dispersion (1 = no spatial structure)")
ax.set_xlabel("synthesis cycle")

top = cyc.sort_values("spatial_dispersion", ascending=False).head(3)
cyc_index = {c: i for i, c in enumerate(CR["cycles"])}
for k, (_, row) in enumerate(top.iterrows()):
    ax = fig.add_subplot(gs[2, k])
    r = resid[cyc_index[row.cycle]]
    nrr = int(np.ceil(len(r) / nrc))
    g = np.full(nrr * nrc, np.nan)
    g[: len(r)] = r
    g = g.reshape(nrr, nrc)
    lim = max(3.0, np.nanpercentile(np.abs(g), 99) if np.isfinite(g).any() else 3.0)
    im = ax.imshow(g, cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest",
                   extent=(0, nrc * region_px, nrr * region_px, 0))
    ax.set_xlim(0, chip_w)
    ax.set_ylim(chip_h, 0)
    ax.set_title(f"cycle {int(row.cycle)} ({row.base}) deletion residuals, "
                 f"dispersion {row.spatial_dispersion:.1f}")
    plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
fig.suptitle(f"{sample}: synthesis cycles x space", fontweight="bold")
fig.savefig(O.cycles, dpi=110)
plt.close(fig)

# -------------------------------------------------------- light / coupling
light = pd.read_csv(I.light)
base = pd.read_csv(I.base_bias)
nm = pd.read_csv(I.neighbour_matrix, index_col=0)
pur = pd.read_csv(I.purine_context, index_col=0)
si = pd.read_csv(I.synth_index, index_col=0)
fig, axs = plt.subplots(2, 3, figsize=(18, 8), constrained_layout=True)
x = np.arange(len(light))
for ax, col, raw, title, colr in (
    (axs[0, 0], "stray_obs_exp", "stray_ins_rate",
     "stray light: insertions while feature OFF", "C0"),
    (axs[0, 1], "depletion_obs_exp", "depletion_del_rate",
     "local depletion: deletions while feature ON", "C3"),
):
    ax.plot(x, light[col], marker="o", color=colr, label="observed / expected")
    ax.axhline(1, ls="--", color="0.6", lw=0.8)
    ax.set_xticks(x, light.neighbour_exposure_bin)
    ax.set_title(title)
    ax.set_xlabel("fraction of neighbouring feature pixels ON in that cycle")
    ax.set_ylabel("O/E (adjusted for cycle + tile)")
    ax2 = ax.twinx()
    ax2.plot(x, light[raw], ls=":", color="0.4", label="raw rate")
    ax2.set_ylabel("raw rate", color="0.4")
    ax.legend(loc="upper left", fontsize=8)
ax = axs[0, 2]
im = ax.imshow(nm.values, cmap="viridis")
ax.set_xticks(range(4), nm.columns)
ax.set_yticks(range(4), [strip_sample(i) for i in nm.index])
for a in range(4):
    for b in range(4):
        ax.text(b, a, f"{nm.values[a, b]:.4f}", ha="center", va="center",
                color="white", fontsize=8)
ax.set_title("3'-neighbour bias: deletion rate")
plt.colorbar(im, ax=ax, fraction=0.04)
ax = axs[1, 0]
ax.bar(base.base, base.del_rate, label="deletion")
ax.bar(base.base, base.mism_rate, bottom=base.del_rate, label="substitution")
ax.set_title("nucleotide inclusion bias")
ax.legend(fontsize=8)
ax = axs[1, 1]
ax.plot(pur.columns.astype(int), pur.values[0], marker="o")
ax.set_title("steric crowding: deletion vs purines in previous 4 bases")
ax.set_xlabel("purines among previous 4 synthesised bases")
ax = axs[1, 2]
for i, lab in enumerate(si.index):
    ax.plot(si.columns.astype(int), si.values[i], lw=1, label=strip_sample(lab))
ax.set_title("distance from the array: error vs synthesis index")
ax.set_xlabel("synthesis index (1 = first coupled reference base, 3' end)")
ax.legend(fontsize=8)
fig.suptitle(f"{sample}: stray light, depletion and coupling bias", fontweight="bold")
fig.savefig(O.light, dpi=110)
plt.close(fig)
