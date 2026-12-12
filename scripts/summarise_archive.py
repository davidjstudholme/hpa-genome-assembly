"""Summarise existing reports only. No external packages required."""
import csv
import json
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1] / 'final_assemblies'
report = root / 'quast_results/results_2025_07_19_13_30_09/report.tsv'
with report.open() as handle:
    rows = {key: values for key, *values in csv.reader(handle, delimiter='\t')}
summaries = {}
for file in root.glob('*.busco/short_summary.specific.stramenopiles_odb10.*.json'):
    key = file.parent.name.rsplit('.', 2)[0]
    if key in summaries:
        raise ValueError(key)
    summaries[key] = json.loads(file.read_text())['results']
if set(summaries) != set(rows['Assembly']) or len(rows['Assembly']) != 9:
    raise ValueError('Review assembly names across both report sets')
out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
out.writerow(['assembly','records_all','bp_all','records_ge500','bp_ge500','N50_ge500_bp',
              'BUSCO_complete','single','duplicated','fragmented','missing','markers'])
for i, name in enumerate(rows['Assembly']):
    b = summaries[name]
    metrics = [rows[k][i] for k in ('# contigs (>= 0 bp)', 'Total length (>= 0 bp)',
                                    '# contigs', 'Total length', 'N50')]
    counts = [int(b[k]) for k in ('Complete BUSCOs','Single copy BUSCOs','Multi copy BUSCOs',
                                  'Fragmented BUSCOs','Missing BUSCOs','n_markers')]
    c, s, d, f, m, n = counts
    if int(metrics[1]) != int(b['Total length']) or c != s+d or c+f+m != n:
        raise ValueError(name)
    out.writerow([name, *metrics, *counts])
