#!/usr/bin/env python3

import sys

if len(sys.argv) != 2:
    print(f"Usage: {sys.argv[0]} <fasta_file>")
    sys.exit(1)

seq = sys.argv[1]
seq_length = 0

with open(seq) as f:
    for line in f:
        if not line.startswith(">"):
            seq_length += len(line.strip())

print(seq_length)
