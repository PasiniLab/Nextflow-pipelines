#!/usr/bin/env python3
"""Remove reads whose name is present in both BAMs (reference and spike-in).
Usage: remove_spikeDups.py <bam1> <bam2>
Writes <bam1>.temporary and <bam2>.temporary, same order as the input."""
import sys
import pysam

def read_names(path):
    with pysam.AlignmentFile(path, "rb") as bam:
        return {r.query_name for r in bam.fetch(until_eof=True)}

def common_names(bam1, bam2):
    names1 = read_names(bam1)
    with pysam.AlignmentFile(bam2, "rb") as bam:
        common = {r.query_name for r in bam.fetch(until_eof=True) if r.query_name in names1}
    return common   # names1 is freed here, keeping memory down

def write_without(path, common):
    removed = 0
    with pysam.AlignmentFile(path, "rb") as inp, \
         pysam.AlignmentFile(path + ".temporary", "wb", template=inp) as out:
        for r in inp.fetch(until_eof=True):
            if r.query_name in common:
                removed += 1
            else:
                out.write(r)
    return removed

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: remove_spikeDups.py <bam1> <bam2>")
    bam1, bam2 = sys.argv[1], sys.argv[2]
    common = common_names(bam1, bam2)
    print(f"{len(common)} read names found in both BAMs")
    for path in (bam1, bam2):
        print(f"{path}: removed {write_without(path, common)} alignments")
		
