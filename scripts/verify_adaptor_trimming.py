#!/usr/bin/env python3
"""Apply archived terminal trim coordinates in memory and compare sequence multisets."""
import argparse
from collections import Counter
import gzip
import hashlib
import re

def fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                parts.append(line)
    if name is not None:
        yield name, "".join(parts).upper()

def signature(seq):
    return len(seq), hashlib.sha256(seq.encode("ascii")).hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cleaned")
    p.add_argument("deposited")
    p.add_argument("report")
    a = p.parse_args()
    trims = {}
    with open(a.report) as f:
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) != 4 or not fields[3].startswith("adaptor:"):
                continue
            name, length, span, _ = fields
            m = re.fullmatch(r"(\d+)\.\.(\d+)", span)
            if not m or name in trims:
                raise ValueError(f"Unsupported or duplicate trim: {line}")
            start, end = map(int, m.groups())
            length = int(length)
            if not 1 <= start <= end <= length or (start != 1 and end != length):
                raise ValueError(f"Not a terminal trim: {line}")
            trims[name] = (length, start, end)
    if not trims:
        raise ValueError("No adaptor trims found")
    expected, observed = Counter(), Counter()
    seen = set()
    removed = 0
    for name, seq in fasta(a.cleaned):
        if name in trims:
            if name in seen:
                raise ValueError(f"Duplicate trimmed ID: {name}")
            length, start, end = trims[name]
            if len(seq) != length:
                raise ValueError(f"Length mismatch for {name}: {len(seq)} != {length}")
            seq = seq[:start-1] + seq[end:]
            removed += end-start+1
            seen.add(name)
        expected[signature(seq)] += 1
    if seen != set(trims):
        raise ValueError(f"Missing trim IDs: {set(trims)-seen}")
    for _, seq in fasta(a.deposited):
        observed[signature(seq)] += 1
    print(f"trimmed_records\t{len(seen)}")
    print(f"removed_bases\t{removed}")
    print(f"expected_only_records\t{sum((expected-observed).values())}")
    print(f"deposited_only_records\t{sum((observed-expected).values())}")
    print(f"exact_match_after_trimming\t{str(expected == observed).lower()}")
    return 0 if expected == observed else 1

if __name__ == "__main__":
    raise SystemExit(main())
