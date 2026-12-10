from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# Read the aligned FASTA (optional filename argument).
fasta = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('RG_parents_12cets_renamed_plusbdolRG1added_AA.fasta')
seqs = {}
for record in fasta.read_text().split('>')[1:]:
    name, *lines = record.splitlines()
    name = name.strip().lower().replace('bottlenosdolphin', 'bottlenosedolphin')
    seqs[name] = ''.join(lines).upper()
L = len(next(iter(seqs.values())))
assert all(len(s) == L for s in seqs.values())

# Group species in report order.
baleen = ['Bowhead', 'N. Atlantic right whale', 'Blue whale',
          'Humpback whale', 'Gray whale', 'Minke whale']
toothed = ['Sperm whale', 'Pygmy sperm whale', 'Beluga whale',
           'Narwhal', 'Bottlenose dolphin', 'Orca']
keys = lambda name: name.lower().replace('n. atlantic right whale', 'narightwhale').replace(' ', '')
groups = [('Mysticeti | RG1', baleen, 'rg1'),
          ('Odontoceti | RG1', toothed, 'rg1'),
          ('Odontoceti | RG2', toothed, 'rg2')]

# Classify every alignment column relative to its own parent.
def state(r, p, i):
    if r == '!': return 3
    if r == '*' and i < L - 1: return 2
    if r == p == '-': return 5
    if r == p: return 0
    if '-' in (r, p): return 4
    return 1

matrix, rows, headings, plotted = [], [], [], []
for group_id, (heading, species, copy) in enumerate(groups):
    headings.append(len(rows))
    rows.append(heading)
    matrix.append([5] * L)  # White row for group heading.
    for name in species:
        key = keys(name)
        rg = f'{key}_{copy}'
        if rg not in seqs: continue
        parent = seqs[f'{key}_parent']
        matrix.append([state(r, p, i) for i, (r, p) in enumerate(zip(seqs[rg], parent))])
        # Give matching residues the same group background as Figure 4.
        matrix[-1] = [[0, 6, 7][group_id] if v == 0 else v for v in matrix[-1]]
        rows.append(name)
        plotted.append(rg)
assert sorted(plotted) == sorted(n for n in seqs if '_rg' in n)

# Plot.
colors = ['#D5E9F7', '#803D56', '#FF0000', '#FF8500',
          '#969696', '#FFFFFF', '#FFFAEB', '#FFF3CE']
labels = ['Match (Mysticeti RG1)', 'Substitution', 'Internal stop', 'Frameshift',
          'Gap difference', 'Shared gap', 'Match (Odontoceti RG1)', 'Match (Odontoceti RG2)']
fig, ax = plt.subplots(figsize=(10, 6.5))
ax.imshow(matrix, cmap=ListedColormap(colors), vmin=-0.5, vmax=7.5,
          aspect='auto', interpolation='nearest', extent=(0.5, L+0.5, len(rows)-0.5, -0.5))
ax.set_yticks(range(len(rows)), rows, fontsize=9)
for i in headings:
    ax.get_yticklabels()[i].set_fontweight('bold')
ax.tick_params(axis='y', length=0)
ax.set_xticks([1, 50, 100, 150, 200, 250, L])
ax.set_xlabel('MACSE alignment column')
for side in ['top', 'left', 'right']:
    ax.spines[side].set_visible(False)

# Make coding disruptions stand out with distinct marker shapes.
for y, row in enumerate(matrix):
    for x, value in enumerate(row, 1):
        if value in (2, 3):
            ax.scatter(x, y, color=colors[value],
                       marker='*' if value == 2 else 'D',
                       s=65 if value == 2 else 30,
                       edgecolors='black', linewidths=0.5, zorder=5)

# Label substitutions above the relevant lineage block.
ref = seqs['bowhead_parent']
cols = [i for i, aa in enumerate(ref, 1) if aa not in '-!*']

# Residue, label, label group, groups to outline, horizontal offset.
annotations = [
    (48,  'V48M/R', 1, [1],    -15),
    (58,  'D58S/G', 0, [0, 1],   0),
    (59,  'T59R',   1, [1],     15),
    (192, 'E192V',  0, [0],      0),
]

for pos, label, label_group, highlight_groups, offset in annotations:
    col = cols[pos - 1]
    y = headings[label_group]
    ax.annotate(label, xy=(col, y + 0.48),
                xytext=(col + offset, y - 0.08),
                ha='center', va='center', fontsize=9,
                fontweight='bold', color='#641B32',
                arrowprops=dict(arrowstyle='-', color='#641B32',
                                lw=0.65, shrinkA=1, shrinkB=0),
                annotation_clip=False)
    for g in highlight_groups:
        ax.vlines([col - 0.5, col + 0.5],
                  headings[g] + 0.5, headings[g + 1] - 0.5,
                  color='#641B32', linewidth=0.65)

# Use the same symbols in the legend as in the plot.
handles = [Patch(facecolor=colors[i], edgecolor='gray', label=labels[i])
           for i in [0, 6, 7, 1]]
handles += [Line2D([], [], marker=m, linestyle='None',
                   markerfacecolor=colors[i], markeredgecolor='black',
                   markersize=9 if i == 2 else 6, label=labels[i])
            for i, m in [(2, '*'), (3, 'D')]]
handles += [Patch(facecolor=colors[i], edgecolor='gray', label=labels[i])
            for i in [4, 5]]
ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.13),
          ncol=3, frameon=False, fontsize=9)
fig.savefig('PCNA_alignment_annotated.png', dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig('PCNA_alignment_annotated.svg', bbox_inches='tight', facecolor='white')
