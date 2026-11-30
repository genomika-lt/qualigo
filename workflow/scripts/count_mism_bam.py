# pylint: disable=undefined-variable

import sys
import pysam
import pandas as pd

# logging
sys.stderr = open(snakemake.log[0], "w")

def count_mism_bam(bam, out, threads):

    inp = pysam.AlignmentFile(bam, 'rb', threads=threads)
    
    # init a dict to count mismaches
    mism_counts = {
        'NM0': 0, 'NM1': 0, 'NM2': 0,
        'NM3': 0, 'NM4': 0, 'NM>=5': 0
    }
    
    # parse the BAM file
    for read in inp.fetch():
        # use primary, mapped reads that carry an NM tag
        if read.is_unmapped or read.is_supplementary or read.is_secondary:
            continue
        if not read.has_tag("NM"):
            continue
        nm = read.get_tag("NM")
        key = f"NM{nm}" if nm <= 4 else "NM>=5"
        mism_counts[key] += 1
    
    inp.close()
    
    # flatten
    mism_df = pd.DataFrame(
        list(mism_counts.items()), columns=['mism', 'count']
    )

    # write output
    mism_df.to_csv(out, header=False, index=False)


count_mism_bam(
    bam = snakemake.input.bam,
    out = snakemake.output[0],
    threads = snakemake.threads
)
