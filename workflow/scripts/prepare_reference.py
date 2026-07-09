# pylint: disable=undefined-variable
"""Convert the reference to FASTA if it is a plain one-sequence-per-line file.

Detection is by content, not file extension: if the first non-empty line starts
with '>' the file is already FASTA and is passed through unchanged.
Only A, C, G, T are allowed.
"""

import sys

import pysam

sys.stderr = open(snakemake.log[0], "w")

VALID = set("ACGT")

in_path = snakemake.input[0]
out_path = snakemake.output.fasta

with open(in_path, encoding="utf-8") as handle:
    lines = [line.strip() for line in handle if line.strip()]

if not lines:
    raise ValueError(f"{in_path}: file is empty")

is_fasta = lines[0].startswith(">")
print(f"reference format: {'fasta' if is_fasta else 'sequence-per-line'}", file=sys.stderr)

with open(out_path, "w", encoding="utf-8") as out:
    if is_fasta:
        for line in lines:
            if not line.startswith(">"):
                line = line.upper()
                bad = set(line) - VALID
                if bad:
                    raise ValueError(f"{in_path}: invalid base(s) {sorted(bad)}; only ACGT allowed")
            out.write(line + "\n")
    else:
        for i, seq in enumerate(lines, start=1):
            seq = seq.upper()
            bad = set(seq) - VALID
            if bad:
                raise ValueError(f"{in_path}:{i}: invalid base(s) {sorted(bad)}; only ACGT allowed")
            out.write(f">oligo_{i}\n{seq}\n")

pysam.faidx(out_path)
print(f"wrote {out_path}", file=sys.stderr)
