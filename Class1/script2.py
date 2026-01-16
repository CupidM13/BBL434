#!/usr/bin/env python3

import sys

if len(sys.argv) != 2:
    print(f"Usage: {sys.argv[0]} <seq.fa>")
    sys.exit(1)

seq = sys.argv[1]
k = 3

sequence = ""

# Read single-sequence FASTA
with open(seq) as f:
    for line in f:
        if not line.startswith(">"):
            sequence += line.strip()

kmer_dict = {}

# Generate 3-mers
for i in range(len(sequence) - k + 1):
    kmer = sequence[i:i+k]
    kmer_dict[kmer] = kmer_dict.get(kmer, 0) + 1

print(kmer_dict)
