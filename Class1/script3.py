#!/usr/bin/env python3

import sys

if len(sys.argv) != 2:
    print(f"Usage: {sys.argv[0]} <seq.mfa>")
    sys.exit(1)

seq = sys.argv[1]
record_count = 0

with open(seq) as f:
    for line in f:
        if line.startswith(">"):
            record_count += 1

print(record_count)
