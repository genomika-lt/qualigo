# pylint: disable=undefined-variable

import sys


VALID_BASES = set("ACGT")

input_path = snakemake.input.fasta
output_path = snakemake.output.sequences

sys.stderr = open(snakemake.log[0], "w", encoding="utf-8")

records = []
name = None
parts = []

with open(input_path, encoding="utf-8") as handle:
    for line_number, raw_line in enumerate(handle, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts)))
            name = line[1:].strip()
            if not name:
                raise ValueError(f"{input_path}:{line_number}: empty FASTA header")
            parts = []
        elif name is None:
            raise ValueError(
                f"{input_path}:{line_number}: sequence appears before the first FASTA header"
            )
        else:
            parts.append(line.upper())

if name is not None:
    records.append((name, "".join(parts)))

if not records:
    raise ValueError(f"{input_path}: no FASTA records found")

with open(output_path, "w", encoding="utf-8") as output_handle:
    for record_name, sequence in records:
        if not sequence:
            raise ValueError(f"{input_path}: FASTA record {record_name!r} is empty")
        invalid = set(sequence) - VALID_BASES
        if invalid:
            raise ValueError(
                f"{input_path}: FASTA record {record_name!r} contains invalid bases "
                f"{sorted(invalid)}"
            )
        output_handle.write(sequence + "\n")

print(f"wrote {len(records)} sequences to {output_path}", file=sys.stderr)