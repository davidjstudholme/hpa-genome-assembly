#!/usr/bin/env python3
"""Compare FASTA sequence multisets independent of record order and identifiers."""
import argparse
from collections import Counter
import gzip
import hashlib
import sys

def signatures(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    counts = Counter()
    parts = None
    def add():
        seq = "".join(parts).upper()
        if not seq:
            raise ValueError(f"Empty FASTA record: {path}")
        counts[(len(seq), hashlib.sha256(seq.encode("ascii")).hexdigest())] += 1
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if parts is not None:
                    add()
                parts = []
            elif parts is None:
                raise ValueError(f"Sequence before header: {path}")
            else:
                parts.append("".join(line.split()))
        if parts is not None:
            add()
    if not counts:
        raise ValueError(f"No FASTA records: {path}")
    return counts

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cleaned")
    p.add_argument("deposited")
    a = p.parse_args()
    left, right = signatures(a.cleaned), signatures(a.deposited)
    print("source\trecords\tbases")
    for label, c in [("cleaned", left), ("deposited", right),
                     ("cleaned_only", left-right), ("deposited_only", right-left)]:
        print(f"{label}\t{sum(c.values())}\t{sum(k[0]*n for k,n in c.items())}")
    print("identical_sequence_multisets\t" + str(left == right).lower())
    return 0 if left == right else 1

if __name__ == "__main__":
    sys.exit(main())
