#!/usr/bin/env python3
"""BAM -> bigwig with deepTools, scaled to reads per million (1e6 / mapped reads)."""
import subprocess
import pysam
import argparse
import sys

parser = argparse.ArgumentParser(description='Bam to bigwig with deeptools')
parser.add_argument('-t', '--target', help='target sample bam file', required=True)
parser.add_argument('-b', '--bigwig', help='name for the output bigwig file', required=True)
parser.add_argument('-p', '--threads', help='Number of threads to use', required=True)
parser.add_argument('-o', '--otherParams', nargs=argparse.REMAINDER, default=[],
                    help='extra parameters passed to bamCoverage')
                    
opt = parser.parse_args()

pysam.set_verbosity(0)   # silences the "index older than BAM" warning without touching files

with pysam.AlignmentFile(opt.target, "rb") as bam:
    mapped = bam.mapped
if mapped == 0:
    sys.exit(f"ERROR: no mapped reads in {opt.target}")


scale = 1e6 / mapped
print(f"Number of reads in ChIP is: {mapped}")
print(f"The scaling factor is: {scale}")

cmd = ["bamCoverage", "-b", opt.target, "-o", opt.bigwig, "-p", str(opt.threads),
       "--scaleFactor", str(scale)] + opt.otherParams
print("Running:", " ".join(cmd), flush=True)
subprocess.run(cmd, check=True)
