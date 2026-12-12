"""Plot the archived proxy under three denominators. Requires matplotlib."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

root = Path(__file__).resolve().parent
with (root / 'windows.tsv').open() as f:
    data = list(csv.DictReader(f, delimiter='\t'))
fig, ax = plt.subplots(figsize=(10, 5))
fig.subplots_adjust(left=.10, right=.97, bottom=.21, top=.74)
fig.text(.05,.91,'Which windows count?',fontsize=19,weight='bold',color='#172E43')
fig.text(.05,.83,'Percentage of retained windows with bin50 > 0   /   Historical Hpa tables',fontsize=12)
ax.set_axisbelow(True)
ax.grid(axis='y',color='#e2e9ee')
for j, (row, colour) in enumerate(zip(data,['#AD4127','#215491','#007562'])):
    vals = [int(row[n])/int(row[d]) for n,d in [
        ('positive_bin50_pass','pass_filter'),
        ('positive_bin50_and_depth_pass','positive_depth_pass'),
        ('positive_bin50_matched','matched_pass_positive_depth')]]
    bars = ax.bar([k+.24*(j-1) for k in range(3)],vals,width=.21,color=colour,label=row['sample'])
    ax.bar_label(bars,labels=[f'{v:.2%}' for v in vals],padding=3,fontsize=10)
ax.set_ylim(0,.065)
ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.set_xticks([0,1,2],['Original bin filter','Also require depth > 0','Same positive-depth windows\npassing in all three samples'])
ax.tick_params(length=0,pad=7)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.legend(ncol=3,loc='upper right',frameon=False,bbox_to_anchor=(1,1.18))
fig.text(.05,.035,'Overlapping windows  •  2,729 shared after filtering  •  These percentages describe windows, not bases.',fontsize=10)
fig.savefig(root / 'comparison.png',dpi=160)
