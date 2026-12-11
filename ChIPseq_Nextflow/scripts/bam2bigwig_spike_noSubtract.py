#!/usr/bin/env python3
"""BAM -> bigwig with spike-in normalisation (https://bio-protocol.org/e2981):
   scale = (input_spike / input_ref) / chip_spike * 1e6"""
import argparse
import subprocess
import sys
import pysam

parser = argparse.ArgumentParser(description='Bam to bigwig for spike-in samples')
parser.add_argument('-t', '--target', required=True, help='ChIP bam, reference genome')
parser.add_argument('-s', '--spike',  required=True, help='ChIP bam, spike-in genome')
parser.add_argument('-i', '--refmm',  required=True, help='input bam, reference genome')
parser.add_argument('-x', '--refdm',  required=True, help='input bam, spike-in genome')
parser.add_argument('-b', '--bigwig', required=True, help='output bigwig file')
parser.add_argument('-p', '--threads', required=True, help='number of threads')
parser.add_argument('-o', '--otherParams', nargs=argparse.REMAINDER, default=[],
                    help='extra parameters passed to bamCoverage')
opt = parser.parse_args()

pysam.set_verbosity(0)

def mapped(path):
    with pysam.AlignmentFile(path, "rb") as bam:
        return bam.mapped

chip_ref, chip_spike = mapped(opt.target), mapped(opt.spike)
input_ref, input_spike = mapped(opt.refmm), mapped(opt.refdm)

for name, n in [("ChIP spike", chip_spike), ("input reference", input_ref)]:
    if n == 0:
        sys.exit(f"ERROR: 0 mapped reads in {name} BAM, cannot compute scaling factor")

gamma = input_spike / input_ref
scale = gamma / chip_spike * 1e6

print(f"Number of reads in ChIP is: {chip_ref}")
print(f"Number of Spike reads in ChIP is: {chip_spike}")
print(f"Number of reads in Input is: {input_ref}")
print(f"Number of Spike reads in Input is: {input_spike}")
print(f"The scaling factor is: {scale}")

cmd = ["bamCoverage", "-b", opt.target, "-o", opt.bigwig, "-p", str(opt.threads),
       "--scaleFactor", str(scale)] + opt.otherParams
print("Running:", " ".join(cmd), flush=True)
subprocess.run(cmd, check=True)
