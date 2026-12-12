"""Summarise the three historical window tables. Run with the extracted folder as argument."""
from pathlib import Path
from statistics import median
import csv
import hashlib
import sys

root = Path(sys.argv[1])
series = {}
for name in ('Cala2', 'Noks', 'Emoy2'):
    path = root / (name + '.versus.hpaV8.3.renamed.rmdup.pileup.bins.txt')
    windows = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            key = row['scaffold'], int(row['start']), int(row['end'])
            if key in windows or key[2]-key[1] != 4999:
                raise ValueError(key)
            windows[key] = (float(row['mean_depth']), int(row['bin50']),
                            int(row['bin66']) == int(row['bin75']) == 0)
    series[name] = windows
    print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=sys.stderr)
shared = set.intersection(*(set(w) for w in series.values()))
matched = {k for k in shared if all(w[k][2] and w[k][0] > 0 for w in series.values())}
out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
out.writerow(['sample','scaffolds','windows','median_depth','pass_filter','zero_depth_pass',
              'positive_bin50_pass','positive_depth_pass','positive_bin50_and_depth_pass',
              'shared_coordinates','matched_pass_positive_depth','positive_bin50_matched'])
for name, w in series.items():
    passed = [v for v in w.values() if v[2]]
    covered = [v for v in passed if v[0] > 0]
    out.writerow([name,len({k[0] for k in w}),len(w),median(v[0] for v in w.values()),
                  len(passed),sum(v[0]==0 for v in passed),sum(v[1]>0 for v in passed),
                  len(covered),sum(v[1]>0 for v in covered),len(shared),len(matched),
                  sum(w[k][1]>0 for k in matched)])
