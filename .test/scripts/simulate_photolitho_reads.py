#!/usr/bin/env python
"""
Simulate ONT reads from a photolithography design with known, planted
synthesis-error effects, to validate the qualigo photolithography module.

usage:
  simulate_photolitho_reads.py OLIGOS.tsv.gz CYCLES.npz REF.fa OUT_DIR \
      [--reads N] [--seed S]

OLIGOS / CYCLES are the outputs of the `photolitho_design` rule. Writes
OUT_DIR/fastq_pass/sim_0.fastq.gz and OUT_DIR/truth.json.

Planted effects (synthesis = per-base coupling failure -> deletion,
stray light -> insertion of a flowed base into a non-exposed feature):
  base deletion rate                     0.002
  nucleotide bias                        G x2
  3'-neighbour bias                      A coupled right after C x3
  spatial zone                           edge x2.5, corner x4
  spatial blob (TR quadrant)             x4 within 120 px of (270, 1440)
  cycle spike                            cycle 150: +0.08 for every base
  cycle x space                          cycle 200: +0.25 in the BL quadrant
  local depletion (exposed cycles)       +0.004 x neighbour exposure
  stray light (non-exposed cycles)       P(ins) = 0.03 x neighbour exposure
plus uniform sequencing noise: 1% substitutions, 0.4% insertions, 0.4% deletions.
"""

import argparse
import gzip
import json
import os

import numpy as np
import pandas as pd
import pysam

ap = argparse.ArgumentParser()
ap.add_argument("oligos")
ap.add_argument("cycles")
ap.add_argument("ref")
ap.add_argument("out_dir")
ap.add_argument("--reads", type=int, default=400000)
ap.add_argument("--seed", type=int, default=7)
a = ap.parse_args()

rng = np.random.default_rng(a.seed)
ol = pd.read_csv(a.oligos, sep="\t", dtype={"ref_id": str, "SEQ_ID": str})
z = np.load(a.cycles)
cycle_of = z["cycle_of"]
nbr = z["nbr"].astype(np.float32) / 255.0
cycles = z["cycles"]
flow = z["flow"].astype(str)
fa = pysam.FastaFile(a.ref)
seqs = [fa.fetch(r).upper() for r in ol["ref_id"]]

TRUTH = {
    "base_del": 0.002,
    "g_mult": 2.0,
    "a_after_c_mult": 3.0,
    "zone_mult": {"edge": 2.5, "corner": 4.0},
    "blob": {"quadrant": "TR", "row": 270, "col": 1440, "radius": 120, "mult": 4.0},
    "cycle_spike": {"cycle": 150, "add": 0.08},
    "cycle_space": {"cycle": 200, "quadrant": "BL", "add": 0.25},
    "depletion_add": 0.004,
    "stray_light_p": 0.03,
    "seq_noise": {"sub": 0.01, "ins": 0.004, "del": 0.004},
    "reads": a.reads,
    "seed": a.seed,
}

zm = ol["zone"].map(TRUTH["zone_mult"]).fillna(1.0).values
b = TRUTH["blob"]
in_blob = (
    (ol["quadrant"].values == b["quadrant"])
    & (np.hypot(ol["row"].values - b["row"], ol["col"].values - b["col"]) < b["radius"])
)
spatial_mult = zm * np.where(in_blob, b["mult"], 1.0)
ci_spike = int(np.flatnonzero(cycles == TRUTH["cycle_spike"]["cycle"])[0])
ci_cs = int(np.flatnonzero(cycles == TRUTH["cycle_space"]["cycle"])[0])
is_bl = ol["quadrant"].values == TRUTH["cycle_space"]["quadrant"]
acgt = np.isin(flow, list("ACGT"))

os.makedirs(os.path.join(a.out_dir, "fastq_pass"), exist_ok=True)
comp = str.maketrans("ACGT", "TGCA")
BASES = np.array(list("ACGT"))
sn = TRUTH["seq_noise"]
picks = rng.integers(0, len(ol), size=a.reads)

with gzip.open(os.path.join(a.out_dir, "fastq_pass", "sim_0.fastq.gz"), "wt") as fq:
    for n, o in enumerate(picks):
        s = seqs[o]
        Lr = len(s)
        cyc = cycle_of[o, :Lr]
        sarr = np.frombuffer(s.encode(), np.uint8)
        # --- synthesis: coupling failures (deletions)
        p = np.full(Lr, TRUTH["base_del"]) * spatial_mult[o]
        p[sarr == ord("G")] *= TRUTH["g_mult"]
        # previous synthesised base of p is p+1 (3' side)
        prev_c = np.zeros(Lr, bool)
        prev_c[:-1] = sarr[1:] == ord("C")
        p[(sarr == ord("A")) & prev_c] *= TRUTH["a_after_c_mult"]
        p += TRUTH["depletion_add"] * nbr[o, cyc]
        p[cyc == ci_spike] += TRUTH["cycle_spike"]["add"]
        if is_bl[o]:
            p[cyc == ci_cs] += TRUTH["cycle_space"]["add"]
        keep = rng.random(Lr) >= p
        # --- synthesis: stray-light insertions in non-exposed cycles between
        # consecutive couplings; gap g sits just before reference base g
        ins = [""] * (Lr + 1)
        for g in range(1, Lr):
            lo, hi = cyc[g] + 1, cyc[g - 1]  # cycles after base g, before g-1
            if hi <= lo:
                continue
            cand = np.arange(lo, hi)
            cand = cand[acgt[cand]]
            hit = cand[rng.random(cand.size) < TRUTH["stray_light_p"] * nbr[o, cand]]
            if hit.size:
                ins[g] = "".join(flow[hit[::-1]])  # later cycles are more 5'
        mol = "".join(ins[i] + (s[i] if keep[i] else "") for i in range(Lr)) + ins[Lr]
        # --- sequencing noise
        m = np.array(list(mol))
        u = rng.random(m.size)
        sub = u < sn["sub"]
        m[sub] = BASES[rng.integers(0, 4, sub.sum())]
        m = m[rng.random(m.size) >= sn["del"]]
        insm = rng.random(m.size) < sn["ins"]
        if insm.any():
            m = np.insert(m, np.flatnonzero(insm), BASES[rng.integers(0, 4, insm.sum())])
        read = "".join(m)
        if rng.random() < 0.5:
            read = read.translate(comp)[::-1]
        fq.write(f"@sim_{n}_{ol['ref_id'].values[o]}\n{read}\n+\n{'5' * len(read)}\n")

with open(os.path.join(a.out_dir, "truth.json"), "w") as fh:
    json.dump(TRUTH, fh, indent=2)
print(f"wrote {a.reads} reads to {a.out_dir}")
