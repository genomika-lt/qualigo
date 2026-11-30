# pylint: disable=undefined-variable
"""
photolitho_analysis.py

Spatial and synthesis-cycle error analyses for photolithographic (maskless,
DMD) oligo arrays. Combines the design map (photolitho_design.py) with the
per-sample error counts (photolitho_counts.py).

Every error is attributed to the physical feature (x, y) that synthesised the
oligo and to the synthesis cycle in which the affected base was coupled:

  deletion / substitution of reference base p  -> cycle_of[o, p]
  insertion of base b in the gap before base g -> the non-exposed cycles
      between the couplings of bases g and g-1 whose flow base is b
      (a "stray-light" insertion); insertions of a base that was not flowed
      in that window cannot come from a single mis-exposure ("unexplained")

1. Spatial error patterns
   zones (corner / outer edge / inner quadrant border / middle) and quadrants
   vs. the array middle, error vs. distance from the array edge, tile maps,
   spatial autocorrelation (Moran's I, permutation p-value), hot tiles.
2. Cycles x space
   per-cycle error rates and spikes (robust z), per-cycle rates by quadrant
   and zone, and a cycle x region interaction model: expected events
   E = n * rate_cycle * rate_region / rate_all; Pearson residuals flag
   cycles whose errors are spatially localised (dispersion) and the
   (cycle, region) hotspots driving them.
3. Light / chemistry (qc-oligos panel logic)
   stray light: insertion rate vs. fraction of neighbouring mirrors that
   were ON while the feature was OFF; local depletion: deletion rate vs.
   neighbour exposure while the feature was ON; nucleotide inclusion bias,
   3'-neighbour bias (previous synthesised base x incoming base), steric
   purine crowding, error vs. synthesis index (distance from the glass), and
   optional QC-panel category summaries.
"""

import math
import sys

import numpy as np
import pandas as pd
import pysam

sys.stderr = open(snakemake.log[0], "w")


def log(msg):
    print(msg, file=sys.stderr, flush=True)


P = snakemake.params
sample = P.samples
min_reads = int(P.min_reads)
region_px = int(P.region_px)
spike_z = float(P.spike_z)
hotspot_z = float(P.hotspot_z)
n_perm = int(P.permutations)
out = snakemake.output
rng = np.random.default_rng(1)

# ------------------------------------------------------------------- inputs
ol = pd.read_csv(snakemake.input.oligos, sep="\t", keep_default_na=False,
                 na_values=[""],
                 dtype={"ref_id": str, "SEQ_ID": str, "category": str,
                        "subcategory": str, "spatial_rule": str})
for c in ("category", "subcategory", "spatial_rule"):
    ol[c] = ol[c].fillna("")
D = np.load(snakemake.input.cycles)
C = np.load(snakemake.input.counts)
assert (D["ref_id"] == C["ref_id"]).all(), "design / counts oligo order differs"

cycle_of = D["cycle_of"].astype(np.int32)
n_cyc = int(D["n_cycles"])
exposed = np.unpackbits(D["exposed"], axis=1, count=n_cyc).astype(bool)
nbr = D["nbr"]
cycles = D["cycles"]
flow = D["flow"].astype(str)
cov, mism, dele, ins = C["cov"], C["mism"], C["dele"], C["ins"]
n_reads, n_perfect = C["n_reads"], C["n_perfect"]
n_ol, L = cov.shape
lens = ol["ref_len"].values.astype(int)

fa = pysam.FastaFile(snakemake.input.ref)
S = np.zeros((n_ol, L), dtype=np.int8) - 1  # base codes A0 C1 G2 T3
lut = np.full(256, -1, dtype=np.int8)
for i, b in enumerate(b"ACGT"):
    lut[b] = i
for o, r in enumerate(D["ref_id"].astype(str)):
    s = np.frombuffer(fa.fetch(r).upper().encode(), np.uint8)
    S[o, : len(s)] = lut[s]
fa.close()

valid = (cycle_of >= 0) & (S >= 0)  # reference bases with a known cycle
ins_tot = ins.sum(2)  # (o, gap)
# internal gaps only (1..len-1 of each oligo; the ends are clip-prone)
_g = np.arange(L + 1)[None, :]
ins_tot_int = np.where((_g >= 1) & (_g < ol["ref_len"].values[:, None]), ins_tot, 0)
ins_int = ins_tot_int.sum(1)
del _g


def rate(num, den):
    num = np.asarray(num, dtype=float)
    den = np.asarray(den, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, num / den, np.nan)


def two_prop_p(x1, n1, x2, n2):
    """Two-sided pooled two-proportion z-test."""
    if min(n1, n2) <= 0:
        return float("nan")
    p = (x1 + x2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    if se == 0:
        return float("nan")
    z = (x1 / n1 - x2 / n2) / se
    return math.erfc(abs(z) / math.sqrt(2))


def robust_z(x):
    x = np.asarray(x, dtype=float)
    if np.isnan(x).all():
        return np.zeros_like(x)
    med = np.nanmedian(x)
    mad = 1.4826 * np.nanmedian(np.abs(x - med))
    if not mad or np.isnan(mad):
        return np.zeros_like(x)
    return (x - med) / mad


def linegraph(index, xs, ys, path, digits=6):
    """MultiQC custom-content linegraph CSV: one row per series."""
    if isinstance(index, str):
        index, ys = [index], [ys]
    index = [str(i).replace(",", ";") for i in index]  # MultiQC splits naively
    pd.DataFrame(
        np.round(np.asarray(ys, dtype=float), digits), index=index, columns=list(xs)
    ).to_csv(path)


# ------------------------------------------------------------ per-oligo table
bases = cov.sum(1).astype(np.int64)
ol["n_reads"] = n_reads
ol["n_perfect"] = n_perfect
ol["bases"] = bases
ol["deletions"] = dele.sum(1)
ol["mismatches"] = mism.sum(1)
ol["insertions"] = ins_int
ok = n_reads >= min_reads
ol["perfect_frac"] = np.where(ok, rate(n_perfect, n_reads), np.nan)
ol["del_rate"] = np.where(ok, rate(ol["deletions"], bases), np.nan)
ol["mism_rate"] = np.where(ok, rate(ol["mismatches"], bases), np.nan)
ol["ins_rate"] = np.where(ok, rate(ins_int, bases), np.nan)
ol.to_csv(out.oligos, index=False, compression="gzip", float_format="%.6g")

def pooled(df):
    """Pooled error rates of a group of oligos (events / covered bases)."""
    b = df["bases"].sum()
    return pd.Series(
        {
            "n_oligos": len(df),
            "n_detected": int((df["n_reads"] > 0).sum()),
            "reads": int(df["n_reads"].sum()),
            "bases": int(b),
            "perfect_frac": rate(df["n_perfect"].sum(), df["n_reads"].sum()),
            "del_rate": rate(df["deletions"].sum(), b),
            "mism_rate": rate(df["mismatches"].sum(), b),
            "ins_rate": rate(df["insertions"].sum(), b),
            "deletions": int(df["deletions"].sum()),
            "mismatches": int(df["mismatches"].sum()),
            "insertions": int(df["insertions"].sum()),
        }
    )


overall = pooled(ol)

# ================================================================ 1. SPATIAL
rows = []
mid = ol[ol["zone"] == "middle"]
mid_p = pooled(mid)
for kind, col in (("zone", "zone"), ("quadrant", "quadrant")):
    for key, g in ol.groupby(col, sort=True):
        r = pooled(g)
        r["group_type"], r["group"] = kind, key
        for m, rc in (("deletions", "del"), ("mismatches", "mism"), ("insertions", "ins")):
            r[f"{rc}_vs_middle"] = rate(r[f"{rc}_rate"], mid_p[f"{rc}_rate"])
            r[f"{rc}_p_vs_middle"] = (
                float("nan") if (kind == "zone" and key == "middle")
                else two_prop_p(r[m], r["bases"], mid_p[m], mid_p["bases"])
            )
        rows.append(r)
zones = pd.DataFrame(rows)
zones.insert(0, "sample", sample)
zones.insert(0, "id", [f"{sample} {t}: {g}" for t, g in zip(zones.group_type, zones.group)])
lead = ["id", "sample", "group_type", "group"]
zones = zones[lead + [c for c in zones.columns if c not in lead]]
zones.to_csv(out.zones, index=False, float_format="%.6g")


def zratio(group, m="del"):
    v = zones.loc[(zones.group_type == "zone") & (zones.group == group), f"{m}_vs_middle"]
    return float(v.iloc[0]) if len(v) else float("nan")


# error vs distance from the outer array edge
edges = np.array([0, 6, 12, 18, 24, 30, 45, 60, 90, 120, 180, 240, 360, 1e9])
ebin = np.digitize(ol["dist_outer_edge"].values, edges) - 1
labels = [f"{int(edges[i])}" for i in range(len(edges) - 1)]
eb = ol.assign(ebin=ebin).groupby("ebin")
ed = pd.DataFrame({k: pooled(g) for k, g in eb}).T
ed.index = [labels[i] for i in ed.index]
linegraph(
    [f"{sample} deletion", f"{sample} substitution", f"{sample} insertion"],
    ed.index,
    [ed["del_rate"], ed["mism_rate"], ed["ins_rate"]],
    out.edge_profile,
)

# tile maps
tiles = ol.groupby(["tile_r", "tile_c"]).apply(pooled, include_groups=False).reset_index()
tiles["del_z"] = (tiles["deletions"] - tiles["bases"] * overall["del_rate"]) / np.sqrt(
    np.maximum(tiles["bases"] * overall["del_rate"], 1e-12)
)
tiles["ins_z"] = (tiles["insertions"] - tiles["bases"] * overall["ins_rate"]) / np.sqrt(
    np.maximum(tiles["bases"] * overall["ins_rate"], 1e-12)
)
tiles.insert(0, "sample", sample)
tiles.to_csv(out.tiles, index=False, compression="gzip", float_format="%.6g")


def morans_i(tr, tc, val, nperm):
    """Moran's I on a tile grid (rook adjacency) with a permutation p-value."""
    keep = ~np.isnan(val)
    tr, tc, val = tr[keep], tc[keep], val[keep]
    n = len(val)
    if n < 10:
        return float("nan"), float("nan")
    pos = {(a, b): i for i, (a, b) in enumerate(zip(tr, tc))}
    ii, jj = [], []
    for i, (a, b) in enumerate(zip(tr, tc)):
        for da, db in ((1, 0), (0, 1)):
            j = pos.get((a + da, b + db))
            if j is not None:
                ii += [i, j]
                jj += [j, i]
    if not ii:
        return float("nan"), float("nan")
    ii, jj = np.array(ii), np.array(jj)
    W = len(ii)

    def stat(x):
        z = x - x.mean()
        den = (z ** 2).sum()
        return (n / W) * (z[ii] * z[jj]).sum() / den if den > 0 else float("nan")

    obs = stat(val)
    perm = np.array([stat(rng.permutation(val)) for _ in range(nperm)])
    p = (1 + np.sum(perm >= obs)) / (nperm + 1)
    return float(obs), float(p)


tile_ok = tiles["bases"] >= max(1, tiles["bases"].median() * 0.25)
mi = {}
for m in ("del_rate", "mism_rate", "ins_rate", "perfect_frac"):
    v = np.where(tile_ok, tiles[m].values.astype(float), np.nan)
    mi[m] = morans_i(tiles["tile_r"].values, tiles["tile_c"].values, v, n_perm)
log(f"Moran's I: {mi}")

# ========================================================= 2. CYCLES x SPACE
# Homopolymers: within a run of identical bases the aligner places a deletion
# arbitrarily (left-aligned), although each base of the run was coupled in its
# own cycle. Deletions are therefore shared equally across the run.
run_start = np.ones((n_ol, L), dtype=bool)
run_start[:, 1:] = S[:, 1:] != S[:, :-1]
rid = np.cumsum(run_start.ravel(), dtype=np.int64) - 1
dele_hp = (
    np.bincount(rid, weights=dele.ravel().astype(float))
    / np.bincount(rid)
)[rid].reshape(n_ol, L)
del rid, run_start

oi, pi = np.nonzero(valid)
oi = oi.astype(np.int32)
pi = pi.astype(np.int32)
ci = cycle_of[oi, pi]
w_cov = cov[oi, pi].astype(float)
w_del = dele_hp[oi, pi]
w_mis = mism[oi, pi].astype(float)

ntc = int(ol["tile_c"].max()) + 1
tile_id = (ol["tile_r"].values * ntc + ol["tile_c"].values).astype(np.int64)
n_tile = int(tile_id.max()) + 1


def by_cycle(w, key=ci, n=n_cyc):
    return np.bincount(key, weights=w, minlength=n)


def additive_rate(r_a, r_b, r_all):
    """Expected rate under an additive model: baseline of a + excess of b."""
    return np.maximum(np.nan_to_num(r_a, nan=r_all) + np.nan_to_num(r_b, nan=r_all)
                      - r_all, 1e-9)


cyc_bases = by_cycle(w_cov)
cyc_del = by_cycle(w_del)
cyc_mis = by_cycle(w_mis)
del_all = w_del.sum() / max(w_cov.sum(), 1)
r_tile_del = rate(np.bincount(tile_id[oi], weights=w_del, minlength=n_tile),
                  np.bincount(tile_id[oi], weights=w_cov, minlength=n_tile))

# --- stray-light insertion attribution (non-exposed cycles between couplings)
# For oligo o, a cycle c lies in gap g = len - k, where k = number of the
# oligo's reference bases coupled at cycles <= c (synthesis runs 3'->5').
# An insertion of base b next to a run of b is placed arbitrarily by the
# aligner among the gaps flanking / inside that run, so insertions of b are
# pooled over those equivalent gaps ("b-groups") before being split evenly
# between the non-exposed b-cycles of the group.
refexp = np.zeros((n_ol, n_cyc), dtype=bool)
refexp[oi, ci] = True
flow_code = np.array([("ACGT".index(f) if f in "ACGT" else -1) for f in flow])
gapcov = np.minimum(cov[:, :-1], cov[:, 1:])  # reads spanning gap g (g=1..L-1)

Spad = np.full((n_ol, L + 2), -1, dtype=np.int8)
Spad[:, 1: L + 1] = S  # Spad[:, j + 1] = base j; gap j sits between j-1 and j
gstart = np.zeros((4, n_ol, L + 1), dtype=np.int16)  # first gap of the b-group
insG = np.zeros((n_ol, L + 1, 4), dtype=np.float32)  # pooled at group start
jj = np.arange(L + 1)
for b in range(4):
    # inserting b on either side of a b base gives the same sequence, so gaps
    # j-1 and j are equivalent exactly when base j-1 is b (one run = one group)
    new = np.ones((n_ol, L + 1), dtype=bool)
    new[:, 1:] = Spad[:, 1: L + 1] != b
    gs = np.maximum.accumulate(np.where(new, jj[None, :], 0), axis=1)
    gstart[b] = gs
    key = (np.arange(n_ol, dtype=np.int64)[:, None] * (L + 1) + gs).ravel()
    insG[:, :, b] = np.bincount(
        key, weights=ins[:, :, b].ravel(), minlength=n_ol * (L + 1)
    ).reshape(n_ol, L + 1)
del Spad


def nbin(v):
    f = v.astype(float) / 255.0
    return np.where(f <= 0, 0, np.minimum(np.ceil(f * 10).astype(int), 10))


NB = 11  # neighbour-exposure bins: 0, (0,.1], ..., (.9,1]
CH = 20000


def stray_chunks():
    """Yield (oligo, cycle, events, opportunities, chunk-expected-explained)."""
    for s0 in range(0, n_ol, CH):
        s1 = min(n_ol, s0 + CH)
        re_ = refexp[s0:s1]
        k = np.cumsum(re_, axis=1)  # ref bases coupled at cycles <= c
        g = lens[s0:s1, None] - k  # gap index of cycle c
        cand = (~re_) & (g >= 1) & (g <= lens[s0:s1, None] - 1) & (flow_code[None, :] >= 0)
        co, cc = np.nonzero(cand)
        if co.size == 0:
            continue
        gg = g[co, cc]
        bb = flow_code[cc]
        oo = co + s0
        gsb = gstart[bb, oo, gg].astype(np.int64)
        key = (co.astype(np.int64) * (L + 1) + gsb) * 4 + bb
        _, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
        ev = insG[oo, gsb, bb] / cnt[inv]
        opp = gapcov[oo, gg - 1].astype(float)
        # random-base expectation: for each internal gap, the share of the 4
        # bases that would have a non-exposed cycle of that base in its group
        has = np.zeros((s1 - s0, L + 1, 4), dtype=bool)
        has[co, gsb, bb] = True
        hasC = np.stack(
            [np.take_along_axis(has[:, :, b], gstart[b, s0:s1].astype(np.int64), 1)
             for b in range(4)], axis=2)
        exp_num = (hasC.mean(2) * ins_tot_int[s0:s1]).sum()
        yield oo, cc, ev, opp, exp_num


# pass 1: per-cycle and per-tile stray rates (for the adjusted model)
st_events = np.zeros(n_cyc)
st_opp = np.zeros(n_cyc)
st_t_ev = np.zeros(n_tile)
st_t_opp = np.zeros(n_tile)
explained = expected_explained_num = 0.0
for oo, cc, ev, opp, exp_num in stray_chunks():
    st_events += np.bincount(cc, weights=ev, minlength=n_cyc)
    st_opp += np.bincount(cc, weights=opp, minlength=n_cyc)
    st_t_ev += np.bincount(tile_id[oo], weights=ev, minlength=n_tile)
    st_t_opp += np.bincount(tile_id[oo], weights=opp, minlength=n_tile)
    explained += ev.sum()
    expected_explained_num += exp_num
st_all = st_events.sum() / max(st_opp.sum(), 1)
r_tile_st = rate(st_t_ev, st_t_opp)
r_cyc_st = rate(st_events, st_opp)

# pass 2: stray insertions vs neighbour exposure, raw and adjusted for
# cycle + tile (observed / expected), so the curve is not confounded by
# where on the array or when in the run a feature is OFF
st_bin_ev = np.zeros(NB)
st_bin_opp = np.zeros(NB)
st_bin_exp = np.zeros(NB)
for oo, cc, ev, opp, _ in stray_chunks():
    bn = nbin(nbr[oo, cc])
    st_bin_ev += np.bincount(bn, weights=ev, minlength=NB)
    st_bin_opp += np.bincount(bn, weights=opp, minlength=NB)
    e = opp * additive_rate(r_tile_st[tile_id[oo]], r_cyc_st[cc], st_all)
    st_bin_exp += np.bincount(bn, weights=e, minlength=NB)

# depletion: deletions while the feature is ON vs neighbours ON, adjusted the
# same way (edge features have fewer neighbours *and* more deletions)
b_on = nbin(nbr[oi, ci])
dep_bin_del = np.bincount(b_on, weights=w_del, minlength=NB)
dep_bin_cov = np.bincount(b_on, weights=w_cov, minlength=NB)
e_del = w_cov * additive_rate(r_tile_del[tile_id[oi]], rate(cyc_del, cyc_bases)[ci],
                              del_all)
dep_bin_exp = np.bincount(b_on, weights=e_del, minlength=NB)
del e_del

int_ins_total = float(ins_int.sum())
explained_frac = rate(explained, int_ins_total)
# share expected if inserted bases were independent of the flow (random base)
expected_frac = rate(expected_explained_num, int_ins_total)

bin_x = ["0"] + [f"{i / 10:.1f}" for i in range(1, 11)]
st_rate = rate(st_bin_ev, st_bin_opp)
dep_rate = rate(dep_bin_del, dep_bin_cov)
st_oe = rate(st_bin_ev, st_bin_exp)
dep_oe = rate(dep_bin_del, dep_bin_exp)


def wslope(x, y, w):
    m = ~np.isnan(y) & (w > 0)
    if m.sum() < 3:
        return float("nan")
    x, y, w = x[m], y[m], w[m]
    xm = np.average(x, weights=w)
    ym = np.average(y, weights=w)
    den = np.sum(w * (x - xm) ** 2)
    return float(np.sum(w * (x - xm) * (y - ym)) / den) if den > 0 else float("nan")


xmid = np.array([0.0] + [(i - 0.5) / 10 for i in range(1, 11)])
# slopes of observed/expected per unit neighbour exposure (0 = no effect)
stray_slope = wslope(xmid, st_oe, st_bin_exp)
dep_slope = wslope(xmid, dep_oe, dep_bin_exp)
pd.DataFrame(
    {
        "sample": sample,
        "neighbour_exposure_bin": bin_x,
        "stray_opportunities": st_bin_opp.round(1),
        "stray_insertions": st_bin_ev.round(2),
        "stray_ins_rate": st_rate,
        "stray_expected": st_bin_exp.round(2),
        "stray_obs_exp": st_oe,
        "coupled_bases": dep_bin_cov.round(0).astype(np.int64),
        "deletions": dep_bin_del.round(1),
        "depletion_del_rate": dep_rate,
        "depletion_expected": dep_bin_exp.round(1),
        "depletion_obs_exp": dep_oe,
    }
).to_csv(out.light, index=False, float_format="%.6g")
linegraph(
    [f"{sample} stray-light insertion O/E (feature OFF)",
     f"{sample} deletion O/E (feature ON; depletion)"],
    bin_x, [st_oe, dep_oe], out.light_curve, digits=4,
)

# --- per-cycle table and spikes
cyc_del_rate = rate(cyc_del, cyc_bases)
cyc_mis_rate = rate(cyc_mis, cyc_bases)
cyc_st_rate = rate(st_events, st_opp)
dz = robust_z(cyc_del_rate)


def pois_sf(k, lam):
    """P(X >= k) for X ~ Poisson(lam); exact for small lam, normal otherwise."""
    k = int(round(k))
    if k <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    if lam > 1000:
        return 0.5 * math.erfc((k - 0.5 - lam) / math.sqrt(lam) / math.sqrt(2))
    i = np.arange(k)
    logt = -lam + i * math.log(lam) - np.array([math.lgamma(x + 1) for x in i])
    return float(max(1.0 - np.exp(logt).sum(), 0.0))


# a spike must also be significant given the cycle's coverage (late cycles used
# by few oligos have noisy rates): exact Poisson tail vs. the median cycle rate
_med = np.nanmedian(cyc_del_rate)
del_pp = np.array([pois_sf(k, n * _med) for k, n in zip(cyc_del, cyc_bases)])
del_spike = (dz > spike_z) & (del_pp < 0.5 * math.erfc(spike_z / math.sqrt(2)))
mz = robust_z(cyc_mis_rate)
sz = robust_z(cyc_st_rate)

# --- cycle x region interaction. Two "no interaction" models are fitted per
# cycle: additive (region baseline + uniform cycle excess, e.g. a failed
# coupling step) and multiplicative (cycle scales every region alike, e.g.
# alignment-end effects). A cycle is spatially localised only if neither
# explains it, i.e. its excess errors are confined to part of the array.
reg_r = (ol["row"].values // region_px).astype(int)
reg_c = (ol["col"].values // region_px).astype(int)
nrc = reg_c.max() + 1
reg = reg_r * nrc + reg_c
n_reg = int(reg.max()) + 1
ck = ci.astype(np.int64) * n_reg + reg[oi]
cr_b = np.bincount(ck, weights=w_cov, minlength=n_cyc * n_reg).reshape(n_cyc, n_reg)
cr_d = np.bincount(ck, weights=w_del, minlength=n_cyc * n_reg).reshape(n_cyc, n_reg)
r_all = cr_d.sum() / max(cr_b.sum(), 1)
r_cyc = rate(cr_d.sum(1), cr_b.sum(1))
r_reg = rate(cr_d.sum(0), cr_b.sum(0))
min_E = 1.0


def interaction(E):
    with np.errstate(divide="ignore", invalid="ignore"):
        res = np.where(E > 0, (cr_d - E) / np.sqrt(E), np.nan)
    ok_ = E >= min_E
    dsp = np.array([
        np.nansum(res[c, ok_[c]] ** 2) / max(ok_[c].sum() - 1, 1)
        if ok_[c].sum() > 1 else np.nan
        for c in range(n_cyc)
    ])
    return res, ok_, dsp


E_add = cr_b * additive_rate(r_reg[None, :], r_cyc[:, None], r_all)
E_mul = cr_b * np.nan_to_num(r_reg)[None, :] * np.nan_to_num(r_cyc)[:, None] / r_all
res_add, use_add, disp_add = interaction(E_add)
res_mul, use_mul, disp_mul = interaction(E_mul)
pick_mul = np.nan_to_num(disp_mul, nan=np.inf) < np.nan_to_num(disp_add, nan=np.inf)
disp = np.where(pick_mul, disp_mul, disp_add)
# a cycle without deletions has nothing to localise
disp[cr_d.sum(1) == 0] = np.nan
resid = np.where(pick_mul[:, None], res_mul, res_add)
E = np.where(pick_mul[:, None], E_mul, E_add)
use = np.where(pick_mul[:, None], use_mul, use_add)
del res_add, res_mul, E_add, E_mul
disp_z = robust_z(disp)
spatial_cycle = (disp_z > spike_z) & (disp > 1.5)

# per-cycle rates by quadrant and zone
quad = ol["quadrant"].values[oi]
zone = ol["zone"].values[oi]
q_series, z_series = {}, {}
for q in ("TL", "TR", "BL", "BR"):
    m = quad == q
    q_series[q] = rate(by_cycle(w_del[m], ci[m]), by_cycle(w_cov[m], ci[m]))
for zn in ("corner", "edge", "inner_border", "middle"):
    m = zone == zn
    z_series[zn] = rate(by_cycle(w_del[m], ci[m]), by_cycle(w_cov[m], ci[m]))
with np.errstate(invalid="ignore", divide="ignore"):
    _qs = np.vstack(list(q_series.values()))
    _qmax = np.where(np.isnan(_qs).all(0), np.nan, np.nanmax(np.nan_to_num(_qs, nan=-np.inf), 0))
    q_ratio = _qmax / np.where(cyc_del_rate > 0, cyc_del_rate, np.nan)

low_cov = cyc_bases < max(100.0, 0.01 * np.median(cyc_bases[cyc_bases > 0]))
cyc_tab = pd.DataFrame(
    {
        "sample": sample,
        "cycle": cycles,
        "base": flow,
        "frac_features_exposed": exposed.mean(0).round(4),
        "coupled_bases": cyc_bases.astype(np.int64),
        "low_coverage": low_cov,
        "del_rate": cyc_del_rate,
        "mism_rate": cyc_mis_rate,
        "stray_opportunities": st_opp.round(1),
        "stray_ins_rate": cyc_st_rate,
        "del_z": dz,
        "mism_z": mz,
        "stray_z": sz,
        "del_poisson_p": del_pp,
        "del_spike": del_spike,
        "spatial_dispersion": disp,
        "dispersion_additive": disp_add,
        "dispersion_multiplicative": disp_mul,
        "spatial_dispersion_z": disp_z,
        "spatially_localised": spatial_cycle,
        **{f"del_rate_{q}": v for q, v in q_series.items()},
        **{f"del_rate_{z}": v for z, v in z_series.items()},
        "max_quadrant_vs_all": q_ratio,
    }
)
cyc_tab.to_csv(out.cycles, index=False, float_format="%.6g")

# plotted series hide cycles used by very few oligos (their rates are noise)
cx = [str(c) for c in cycles]


def hide(v):
    return np.where(low_cov, np.nan, v)


linegraph(
    [f"{sample} deletion", f"{sample} substitution", f"{sample} stray-light insertion"],
    cx, [hide(cyc_del_rate), hide(cyc_mis_rate), hide(cyc_st_rate)], out.cycle_rates,
)
linegraph([f"{sample} {q}" for q in q_series], cx,
          [hide(v) for v in q_series.values()], out.cycle_quadrant)
linegraph([f"{sample} {z}" for z in z_series], cx,
          [hide(v) for v in z_series.values()], out.cycle_zone)
linegraph(sample, cx, disp, out.cycle_dispersion, digits=4)

# hotspots: (cycle, region) cells with large positive residuals
hs = []
cc_, rr_ = np.nonzero(use & (resid > hotspot_z))
for c, r in zip(cc_, rr_):
    hs.append(
        {
            "sample": sample,
            "cycle": int(cycles[c]),
            "base": flow[c],
            "region_row_px": int((r // nrc) * region_px),
            "region_col_px": int((r % nrc) * region_px),
            "region_px": region_px,
            "coupled_bases": int(cr_b[c, r]),
            "deletions": int(cr_d[c, r]),
            "expected": round(float(E[c, r]), 2),
            "del_rate": cr_d[c, r] / cr_b[c, r],
            "fold": cr_d[c, r] / E[c, r],
            "residual_z": float(resid[c, r]),
        }
    )
hs = pd.DataFrame(hs, columns=[
    "sample", "cycle", "base", "region_row_px", "region_col_px", "region_px",
    "coupled_bases", "deletions", "expected", "del_rate", "fold", "residual_z"])
hs = hs.sort_values("residual_z", ascending=False).head(int(P.max_hotspots))
hs.insert(0, "id", [
    f"{sample} cycle {c} @ r{r}-c{q}"
    for c, r, q in zip(hs.cycle, hs.region_row_px, hs.region_col_px)
])
if hs.empty:  # keep the table parseable (MultiQC rejects header-only CSVs)
    hs = pd.DataFrame([{"id": f"{sample} (no hotspots)", "sample": sample}],
                      columns=hs.columns)
hs.to_csv(out.hotspots, index=False, float_format="%.6g")

# full cycle x region matrix for downstream use / plotting
np.savez_compressed(
    out.cycle_region,
    bases=cr_b.astype(np.float32),
    deletions=cr_d.astype(np.float32),
    residual=resid.astype(np.float32),
    cycles=cycles,
    flow=flow,
    region_px=np.int32(region_px),
    n_region_cols=np.int32(nrc),
)

# ======================================= 3. COUPLING BIAS (qc-oligos panel)
inc = S[oi, pi]
# biases are estimated on "normal" cycles: spike / spatially localised cycles
# flow a single base and would otherwise masquerade as nucleotide bias
normal = ~(del_spike | spatial_cycle)[ci]
# previous synthesised base = 3' neighbour = reference base p+1
has_prev = (pi + 1 < lens[oi]) & valid[oi, np.minimum(pi + 1, L - 1)]
prev = np.where(has_prev, S[oi, np.minimum(pi + 1, L - 1)], -1)
base_rows = []
for b in range(4):
    m = inc == b
    mn = m & normal
    base_rows.append({
        "sample": sample, "base": "ACGT"[b], "coupled_bases": int(w_cov[mn].sum()),
        "del_rate": rate(w_del[mn].sum(), w_cov[mn].sum()),
        "mism_rate": rate(w_mis[mn].sum(), w_cov[mn].sum()),
        "del_rate_all_cycles": rate(w_del[m].sum(), w_cov[m].sum()),
        "mism_rate_all_cycles": rate(w_mis[m].sum(), w_cov[m].sum()),
    })
base_tab = pd.DataFrame(base_rows)
base_tab["del_vs_mean"] = base_tab["del_rate"] / rate(
    w_del[normal].sum(), w_cov[normal].sum())
base_tab.insert(0, "id", [f"{sample} {b}" for b in base_tab.base])
base_tab.to_csv(out.base_bias, index=False, float_format="%.6g")

mat = np.full((4, 4), np.nan)
for a in range(4):
    for b in range(4):
        m = (prev == a) & (inc == b) & normal
        mat[a, b] = rate(w_del[m].sum(), w_cov[m].sum())
pd.DataFrame(
    mat, index=pd.Index([f"{sample} after {x}" for x in "ACGT"], name="id"),
    columns=[f"{x} coupled" for x in "ACGT"],
).to_csv(out.neighbour_matrix, float_format="%.6g")

# steric crowding: purines among the previous 4 synthesised bases
K = 4
pur = np.isin(S, (0, 2)).astype(np.int8)
npur = np.zeros(len(oi), dtype=np.int8)
nctx = np.zeros(len(oi), dtype=np.int8)
for d in range(1, K + 1):
    q = pi + d
    okq = q < lens[oi]
    qq = np.minimum(q, L - 1)
    npur += (pur[oi, qq] & okq).astype(np.int8)
    nctx += okq
full_ctx = (nctx == K) & normal
pc_d = np.bincount(npur[full_ctx], weights=w_del[full_ctx], minlength=K + 1)
pc_b = np.bincount(npur[full_ctx], weights=w_cov[full_ctx], minlength=K + 1)
linegraph(f"{sample} deletion", [str(i) for i in range(K + 1)], rate(pc_d, pc_b),
          out.purine_context)

# distance from the glass: synthesis index (0 = first coupled reference base)
sidx = lens[oi] - 1 - pi
ns = int(lens.max())
si_b = np.bincount(sidx, weights=w_cov, minlength=ns)
linegraph(
    [f"{sample} deletion", f"{sample} substitution"],
    [str(i + 1) for i in range(ns)],
    [rate(np.bincount(sidx, weights=w_del, minlength=ns), si_b),
     rate(np.bincount(sidx, weights=w_mis, minlength=ns), si_b)],
    out.synth_index,
)

# QC-panel categories (qc-oligos manifest), by category x zone and rule
qc_rows = []
for keys, g in ol.groupby(["category", "subcategory", "spatial_rule", "zone"]):
    r = pooled(g)
    r["category"], r["subcategory"], r["spatial_rule"], r["zone"] = keys
    qc_rows.append(r)
qc = pd.DataFrame(qc_rows)
qc.insert(0, "sample", sample)
qc.insert(0, "id", [
    f"{sample} {c}" + (f"/{s_}" if s_ else "") + (f" [{r}]" if r else "") + f" {z}"
    for c, s_, r, z in zip(qc.category, qc.subcategory, qc.spatial_rule, qc.zone)
])
qc["id"] = qc["id"].str.replace(",", ";")
lead = ["id", "sample", "category", "subcategory", "spatial_rule", "zone"]
qc[lead + [c for c in qc.columns if c not in lead]].to_csv(
    out.qc_panel, index=False, float_format="%.6g")

# ================================================================= summary
spk = cycles[del_spike]
loc = cycles[spatial_cycle]
q_rates = zones[zones.group_type == "quadrant"].set_index("group")["del_rate"]
summary = {
    "Sample": sample,
    "oligos_in_design": n_ol,
    "pct_oligos_detected": round(100 * float((n_reads > 0).mean()), 2),
    "reads_used": int(n_reads.sum()),
    "perfect_frac": round(float(overall["perfect_frac"]), 4),
    "del_rate": float(overall["del_rate"]),
    "mism_rate": float(overall["mism_rate"]),
    "ins_rate": float(overall["ins_rate"]),
    "corner_vs_middle_del": round(zratio("corner"), 3),
    "edge_vs_middle_del": round(zratio("edge"), 3),
    "inner_border_vs_middle_del": round(zratio("inner_border"), 3),
    "worst_quadrant": q_rates.idxmax() if len(q_rates) else "",
    "quadrant_del_ratio": round(float(q_rates.max() / q_rates.min()), 3)
    if len(q_rates) and q_rates.min() > 0 else float("nan"),
    "morans_I_del": round(mi["del_rate"][0], 4),
    "morans_p_del": mi["del_rate"][1],
    "morans_I_ins": round(mi["ins_rate"][0], 4),
    "stray_ins_explained_frac": round(float(explained_frac), 4),
    "stray_ins_expected_frac": round(float(expected_frac), 4),
    "stray_light_slope": stray_slope,
    "depletion_slope": dep_slope,
    "n_spike_cycles": int(len(spk)),
    "spike_cycles": " ".join(map(str, spk[:20])),
    "n_spatial_cycles": int(len(loc)),
    "spatial_cycles": " ".join(map(str, loc[:20])),
    "n_hotspots": int(hs["cycle"].notna().sum()),
}
pd.DataFrame([summary]).to_csv(out.summary, index=False, float_format="%.6g")
log(pd.Series(summary).to_string())
