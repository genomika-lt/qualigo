# pylint: disable=undefined-variable
"""
photolitho_design.py

Build the per-oligo spatial / synthesis-cycle map of a maskless (DMD)
photolithographic array design and join it to the alignment reference.

Inputs (resolved from photolithography.design_dir by common.smk):
  *-designFile-positions_long.csv   one row per pixel: SEQ_ID, PROBE_CLASS,
                                    PROBE_SEQUENCE, ROW_NUM, COL_NUM
  *-settings-*.json                 chip size, 5'/3' extensions, linker
  masks/<project>-<cycle>-<base>[-<exposure>].bmp
                                    one 1-bit DMD mask per synthesis cycle
  layout.bmp (optional)             feature pixels (for local density)

For every reference oligo that is found in the design this writes:
  oligos.tsv.gz   position, quadrant, spatial zone, tile, sequence features,
                  optional QC-panel category
  cycles.npz      cycle_of[o, p]   synthesis cycle of reference base p
                  exposed[o, c]    feature exposed in cycle c (bit-packed)
                  nbr[o, c]        fraction of neighbouring feature pixels
                                   exposed in cycle c (x255, uint8)
                                   -> stray-light / depletion dose
  flow.csv        per cycle: base, exposure time, fraction of features exposed
  design_qc.csv   join / mask-consistency summary

Synthesis runs 3' -> 5': for a feature, the flow bases of its exposed cycles,
read in reverse, spell the 5'->3' product (extensions + probe + prefix/linker).
The reference sequence is located inside that product, which gives the exact
cycle in which every reference base was coupled.
"""

import glob
import json
import os
import re
import struct
import sys

import numpy as np
import pandas as pd
import pysam

sys.stderr = open(snakemake.log[0], "w")


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------- io
def read_bmp(path):
    """Minimal BMP reader (1-bit and 8-bit, uncompressed) -> bool (rows, cols).

    Pixel (0, 0) is the top-left of the image, i.e. ROW_NUM=1, COL_NUM=1.
    """
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] != b"BM":
        raise ValueError(f"{path}: not a BMP file")
    off = struct.unpack_from("<I", data, 10)[0]
    hdr = struct.unpack_from("<I", data, 14)[0]
    w, h = struct.unpack_from("<ii", data, 18)
    bpp = struct.unpack_from("<H", data, 28)[0]
    comp = struct.unpack_from("<I", data, 30)[0]
    if comp != 0:
        raise ValueError(f"{path}: compressed BMPs are not supported")
    ncol = struct.unpack_from("<I", data, 46)[0] or (1 << bpp)
    pal = np.frombuffer(data, np.uint8, count=4 * ncol, offset=14 + hdr).reshape(-1, 4)
    stride = ((w * bpp + 31) // 32) * 4
    raw = np.frombuffer(data, np.uint8, count=stride * abs(h), offset=off)
    raw = raw.reshape(abs(h), stride)
    if bpp == 1:
        idx = np.unpackbits(raw, axis=1)[:, :w]
    elif bpp == 8:
        idx = raw[:, :w]
    else:
        raise ValueError(f"{path}: unsupported bit depth {bpp}")
    if h > 0:  # bottom-up storage
        idx = idx[::-1]
    lum = pal[:, :3].astype(int).sum(1)  # palette index -> brightness
    return lum[idx] > (3 * 127)


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


# ---------------------------------------------------------------- parameters
def one(x):
    """Optional rule input: '' when absent, the path otherwise."""
    if isinstance(x, str):
        return x
    x = list(x)
    return x[0] if x else ""


I = snakemake.input
P = snakemake.params
positions_path = one(I.positions)
settings_path = one(I.settings)
masks_dir = one(I.masks)
layout_path = one(I.layout)
disp = one(I.display)
qc_manifest = one(I.manifest)
design_dir = os.path.dirname(os.path.abspath(positions_path))
tile_px = int(P.tile_px)
edge_margin = int(P.edge_margin)
nbr_radius = int(P.neighbour_radius)

out = snakemake.output

# ------------------------------------------------------------------ settings
fivep, threep = "", ""
chip_w = chip_h = None
if settings_path:
    with open(settings_path, encoding="utf-8") as fh:
        settings = json.load(fh)
    chip = settings.get("chip_options", {})
    chip_w, chip_h = chip.get("width"), chip.get("height")
    for spec in settings.get("chip_spec", []):
        if spec.get("PROBE_CLASS", "") == "" and spec.get("name") != "Fiducial":
            f5 = spec.get("dnaFivePrimeExt", "-")
            f3 = spec.get("dnaThreePrimeExt", "-")
            fivep = "" if f5 in ("-", None) else f5.upper()
            threep = "" if f3 in ("-", None) else f3.upper()
            break
log(f"settings: {settings_path}; 5' ext={fivep or '-'}; 3' ext={threep or '-'}")

# ---------------------------------------------------------------- positions
pos = pd.read_csv(
    positions_path,
    usecols=["SEQ_ID", "PROBE_CLASS", "PROBE_SEQUENCE", "ROW_NUM", "COL_NUM"],
    dtype={"SEQ_ID": str, "PROBE_CLASS": str, "PROBE_SEQUENCE": str},
    low_memory=False,
)
is_probe = pos["PROBE_CLASS"].isna() | (pos["PROBE_CLASS"].str.strip() == "")
fid = pos[~is_probe]
pos = pos[is_probe]
feat = (
    pos.groupby("SEQ_ID", sort=False)
    .agg(
        probe=("PROBE_SEQUENCE", "first"),
        row0=("ROW_NUM", "min"),
        col0=("COL_NUM", "min"),
        row1=("ROW_NUM", "max"),
        col1=("COL_NUM", "max"),
        n_px=("ROW_NUM", "size"),
    )
    .reset_index()
)
feat["probe"] = feat["probe"].str.upper()
log(f"design: {len(feat)} probe features, {len(fid)} fiducial pixels")
fs = int(np.median(feat["row1"] - feat["row0"] + 1))
chip_from_settings = chip_h is not None and chip_w is not None
if chip_h is None:
    chip_h = int(max(pos["ROW_NUM"].max(), fid["ROW_NUM"].max() if len(fid) else 0))
    chip_w = int(max(pos["COL_NUM"].max(), fid["COL_NUM"].max() if len(fid) else 0))

# --------------------------------------------------- join reference <-> design
fa = pysam.FastaFile(snakemake.input.ref)
ref_names = list(fa.references)
ref_seqs = [fa.fetch(r).upper() for r in ref_names]
fa.close()

# without settings.json the 5'/3' extensions are unknown: infer the common
# flanks from references that contain a design probe at a fixed offset
if not fivep and not threep:
    probes = set(feat["probe"].values)
    plens = sorted(set(feat["probe"].str.len()))
    _fa = pysam.FastaFile(snakemake.input.ref)
    offs = {}
    for name in _fa.references[:500]:
        r = _fa.fetch(name).upper()
        for pl_ in plens:
            for k in range(0, len(r) - pl_ + 1):
                if r[k:k + pl_] in probes:
                    key = (r[:k], r[k + pl_:])
                    offs[key] = offs.get(key, 0) + 1
                    break
    _fa.close()
    if offs:
        (f5, f3), n_hit = max(offs.items(), key=lambda kv: kv[1])
        if (f5 or f3) and n_hit >= 3:
            fivep, threep = f5, f3
            log(f"no extensions in settings: inferred 5' ext={fivep or '-'}, "
                f"3' ext={threep or '-'} from {n_hit} references")

by_probe = {}
by_full = {}
for i, s in enumerate(feat["probe"].values):
    by_probe.setdefault(s, i)
    by_full.setdefault(fivep + s + threep, i)

ref_idx, des_idx, how = [], [], []
n_rc = 0  # references found only as reverse complement of the design
for k, s in enumerate(ref_seqs):
    j, h = by_full.get(s), "full"
    if j is None:
        j, h = by_probe.get(s), "probe"
    if j is None and len(s) > len(fivep) + len(threep):
        core = s[len(fivep): len(s) - len(threep)]
        j, h = by_probe.get(core), "core"
    if j is None and (revcomp(s) in by_full or revcomp(s) in by_probe):
        n_rc += 1
    if j is not None:
        ref_idx.append(k)
        des_idx.append(j)
        how.append(h)

if n_rc:
    log(f"WARNING: {n_rc} reference oligos match the design only as reverse "
        "complement and are excluded; provide the reference in design (5'->3') "
        "orientation")
if not ref_idx:
    raise ValueError(
        "none of the reference sequences were found in the photolithography "
        "design; check `reference` (design 5'->3' orientation; "
        f"{n_rc} matched only as reverse complement) and "
        "`photolithography.design_dir`."
    )
log(f"joined {len(ref_idx)}/{len(ref_seqs)} reference oligos to the design "
    f"({pd.Series(how).value_counts().to_dict()})")

ol = feat.iloc[des_idx].reset_index(drop=True)
# a probe printed at several features cannot be resolved by sequence: its reads
# are attributed to the first feature and the oligo is flagged
n_same = feat.groupby("probe")["SEQ_ID"].transform("size")
ol["n_features_same_seq"] = n_same.iloc[des_idx].values
if (ol["n_features_same_seq"] > 1).any():
    log(f"WARNING: {int((ol['n_features_same_seq'] > 1).sum())} oligos share their "
        "probe sequence with other features; reads are assigned to the first")
ol.insert(0, "ref_id", [ref_names[k] for k in ref_idx])
ol["ref_seq"] = [ref_seqs[k] for k in ref_idx]
ol["ref_len"] = ol["ref_seq"].str.len()
ol["match"] = how
n_ol = len(ol)
r0 = ol["row0"].values.astype(int) - 1  # 0-based top-left pixel of feature
c0 = ol["col0"].values.astype(int) - 1

# ------------------------------------------------------------------- masks
pat = re.compile(r"-(\d+)-([A-Za-z0-9])(?:-(\d+))?\.bmp$")
masks = []
for p in glob.glob(os.path.join(masks_dir, "*.bmp")):
    m = pat.search(os.path.basename(p))
    if m:
        masks.append((int(m.group(1)), m.group(2).upper(), m.group(3), p))
if not masks:
    raise FileNotFoundError(f"no <name>-<cycle>-<base>.bmp masks in {masks_dir}")
masks.sort(key=lambda m: m[0])
_dup = pd.Series([m[0] for m in masks]).duplicated()
if _dup.any():
    raise ValueError(
        f"{masks_dir}: several masks for synthesis cycle(s) "
        f"{sorted(set(np.array([m[0] for m in masks])[_dup.values]))}"
    )
# chip size: from the masks themselves unless settings.json gave it
_shape = read_bmp(masks[0][3]).shape
if not chip_from_settings:
    chip_h, chip_w = _shape
cycles = np.array([m[0] for m in masks])
flow = np.array([m[1] for m in masks])
n_cyc = len(masks)
log(f"masks: {n_cyc} cycles ({cycles.min()}..{cycles.max()})")

# exposure time: filename suffix, else display script
expo_time = [float(m[2]) if m[2] else np.nan for m in masks]
if disp:
    dmap = {}
    with open(disp, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 3 and parts[0] == "display":
                mm = pat.search(parts[1])
                if mm:
                    dmap[int(mm.group(1))] = float(parts[2])
    expo_time = [dmap.get(c, t) for c, t in zip(cycles, expo_time)]

exposed = np.zeros((n_ol, n_cyc), dtype=bool)
nbr = np.zeros((n_ol, n_cyc), dtype=np.uint8)
frac_exposed = np.zeros(n_cyc)

# neighbour ring around the fs x fs feature, clipped at the chip border
R = nbr_radius
wr0 = np.clip(r0 - R, 0, None)
wr1 = np.clip(r0 + fs + R, None, chip_h)
wc0 = np.clip(c0 - R, 0, None)
wc1 = np.clip(c0 + fs + R, None, chip_w)
ring_area = (wr1 - wr0) * (wc1 - wc0) - fs * fs


def box_sum(I, a0, a1, b0, b1):
    return I[a1, b1] - I[a0, b1] - I[a1, b0] + I[a0, b0]


# static crowding: fraction of neighbouring pixels that are synthesis features
if layout_path:
    lay = read_bmp(layout_path)
    if lay.shape != (chip_h, chip_w):
        raise ValueError(f"{layout_path}: layout {lay.shape} != chip {(chip_h, chip_w)}")
else:
    # every synthesised pixel is exposed at least once: the union of the masks
    # is the layout (robust even if the positions file covers part of the chip)
    lay = np.zeros((chip_h, chip_w), dtype=bool)
    for m_ in masks:
        lay |= read_bmp(m_[3])
I = np.zeros((chip_h + 1, chip_w + 1), dtype=np.int32)
np.cumsum(np.cumsum(lay, 0, dtype=np.int32), 1, out=I[1:, 1:])
ring_feat = box_sum(I, wr0, wr1, wc0, wc1) - box_sum(I, r0, r0 + fs, c0, c0 + fs)
ol["layout_density"] = np.round(ring_feat / np.maximum(ring_area, 1), 4)
# neighbour exposure is expressed relative to the neighbouring *feature* pixels
# (gap / passivated mirrors are never exposed), so 1 = every neighbour ON
nbr_den = np.maximum(ring_feat, 1)

for k, (_, _, _, path) in enumerate(masks):
    m = read_bmp(path)
    if m.shape != (chip_h, chip_w):
        raise ValueError(f"{path}: mask {m.shape} != chip {(chip_h, chip_w)}")
    exposed[:, k] = m[r0, c0]
    frac_exposed[k] = exposed[:, k].mean()
    I = np.zeros((chip_h + 1, chip_w + 1), dtype=np.int32)
    np.cumsum(np.cumsum(m, 0, dtype=np.int32), 1, out=I[1:, 1:])
    ring = box_sum(I, wr0, wr1, wc0, wc1) - box_sum(I, r0, r0 + fs, c0, c0 + fs)
    nbr[:, k] = np.round(255.0 * np.minimum(ring / nbr_den, 1.0)).astype(np.uint8)


# -------------------------------------------- reference base -> synthesis cycle
L = int(ol["ref_len"].max())
cycle_of = np.full((n_ol, L), -1, dtype=np.int16)  # index into `cycles`
n_bad = np.zeros(n_ol, dtype=np.int32)
for o in range(n_ol):
    e = np.flatnonzero(exposed[o])
    product = "".join(flow[e][::-1])  # 5'->3' synthesised product
    s = ol["ref_seq"].values[o]
    at = product.find(s)
    if at < 0:
        n_bad[o] = len(s)
        continue
    idx = e[len(e) - 1 - (at + np.arange(len(s)))]
    cycle_of[o, : len(s)] = idx
ol["mask_consistent"] = n_bad == 0
ol["n_exposures"] = exposed.sum(1)
log(f"mask-consistent oligos: {int((n_bad == 0).sum())}/{n_ol}")

# ------------------------------------------------------------ spatial zones
mid_r, mid_c = chip_h / 2.0, chip_w / 2.0
rc = r0 + fs / 2.0  # feature centre (0-based px)
cc = c0 + fs / 2.0
top = rc < mid_r
left = cc < mid_c
ol["quadrant"] = np.select(
    [top & left, top & ~left, ~top & left], ["TL", "TR", "BL"], default="BR"
)
ol["row"] = np.round(rc, 1)
ol["col"] = np.round(cc, 1)

# outer array bounds from the synthesised features
rmin, rmax = rc.min(), rc.max()
cmin, cmax = cc.min(), cc.max()
d_top, d_bot = rc - rmin, rmax - rc
d_left, d_right = cc - cmin, cmax - cc
d_row = np.minimum(d_top, d_bot)
d_col = np.minimum(d_left, d_right)
ol["dist_outer_edge"] = np.round(np.minimum(d_row, d_col), 1)

# inner quadrant borders (fiducial crosshair gaps): per-quadrant bounds
d_inner = np.full(n_ol, np.inf)
for q in ("TL", "TR", "BL", "BR"):
    sel = ol["quadrant"].values == q
    if not sel.any():
        continue
    qr, qc = rc[sel], cc[sel]
    dr = np.minimum(qr - qr.min(), qr.max() - qr)
    dc = np.minimum(qc - qc.min(), qc.max() - qc)
    d_inner[sel] = np.minimum(dr, dc)
ol["dist_quadrant_edge"] = np.round(d_inner, 1)

zone = np.full(n_ol, "middle", dtype=object)
zone[d_inner < edge_margin] = "inner_border"
zone[np.minimum(d_row, d_col) < edge_margin] = "edge"
zone[(d_row < edge_margin) & (d_col < edge_margin)] = "corner"
ol["zone"] = zone

ol["tile_r"] = (rc // tile_px).astype(int)
ol["tile_c"] = (cc // tile_px).astype(int)

# --------------------------------------------------------- sequence features
seq = ol["ref_seq"]
ol["gc"] = np.round(seq.str.count("[GC]") / ol["ref_len"], 4)
ol["purine"] = np.round(seq.str.count("[AG]") / ol["ref_len"], 4)
ol["longest_homopolymer"] = seq.apply(
    lambda s: max(len(m.group(0)) for m in re.finditer(r"(.)\1*", s))
)

# ------------------------------------------------------ optional QC manifest
ol["category"] = "experimental"
ol["subcategory"] = ""
ol["spatial_rule"] = ""
if qc_manifest:
    man = pd.read_csv(qc_manifest, sep=None, engine="python", dtype=str)
    seq_col = next(
        (c for c in ("full_sequence", "sequence", "PROBE_SEQUENCE") if c in man.columns),
        None,
    )
    if seq_col is None or "category" not in man.columns:
        raise ValueError(
            f"{qc_manifest}: needs a sequence column (full_sequence/sequence) "
            "and a `category` column"
        )
    lut = {}
    for _, row in man.iterrows():
        s = str(row[seq_col]).upper()
        meta = (
            row["category"],
            row.get("subcategory", "") if "subcategory" in man.columns else "",
            row.get("spatial_rule", "") if "spatial_rule" in man.columns else "",
        )
        for key in (s, fivep + s + threep):
            lut.setdefault(key, meta)
    hits = 0
    for i, (s, pr) in enumerate(zip(ol["ref_seq"].values, ol["probe"].values)):
        meta = lut.get(s) or lut.get(pr)
        if meta:
            ol.iat[i, ol.columns.get_loc("category")] = meta[0]
            ol.iat[i, ol.columns.get_loc("subcategory")] = meta[1] or ""
            ol.iat[i, ol.columns.get_loc("spatial_rule")] = meta[2] or ""
            hits += 1
    log(f"QC manifest: {hits}/{len(man)} manifest oligos located in the design")

# -------------------------------------------------------------------- write
cols = [
    "ref_id", "SEQ_ID", "row", "col", "row0", "col0", "quadrant", "zone",
    "dist_outer_edge", "dist_quadrant_edge", "tile_r", "tile_c",
    "layout_density", "ref_len", "gc", "purine", "longest_homopolymer",
    "n_exposures", "mask_consistent", "n_features_same_seq", "match",
    "category", "subcategory",
    "spatial_rule",
]
ol[cols].to_csv(out.oligos, sep="\t", index=False, compression="gzip")

np.savez_compressed(
    out.cycles,
    cycle_of=cycle_of,
    exposed=np.packbits(exposed, axis=1),
    n_cycles=np.int32(n_cyc),
    nbr=nbr,
    cycles=cycles,
    flow=flow,
    ref_id=ol["ref_id"].values.astype(str),
)

pd.DataFrame(
    {
        "cycle": cycles,
        "base": flow,
        "exposure_s": expo_time,
        "frac_features_exposed": np.round(frac_exposed, 4),
        "n_ref_bases": np.bincount(
            cycle_of[cycle_of >= 0].ravel(), minlength=n_cyc
        ),
    }
).to_csv(out.flow, index=False)

pd.DataFrame(
    [
        {
            "design_dir": os.path.abspath(design_dir),
            "chip": f"{chip_w}x{chip_h}",
            "feature_px": fs,
            "n_design_probes": len(feat),
            "n_reference": len(ref_seqs),
            "n_joined": n_ol,
            "n_mask_consistent": int((n_bad == 0).sum()),
            "n_cycles": n_cyc,
            "five_prime_ext": fivep,
            "three_prime_ext": threep,
            "tile_px": tile_px,
            "edge_margin_px": edge_margin,
            "neighbour_radius_px": nbr_radius,
        }
    ]
).to_csv(out.qc, index=False)
log("done")
