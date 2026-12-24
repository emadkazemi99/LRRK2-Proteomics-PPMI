import csv
import itertools
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties

csf_path, plasma_path, figure_path = map(Path, sys.argv[1:])
contrasts = (
    'LRRK2_PD_vs_Healthy_Control', 'LRRK2_PD_vs_Sporadic_PD',
    'LRRK2_Prodromal_vs_Healthy_Control', 'LRRK2_Prodromal_vs_LRRK2_PD',
)
labels = (
    'LRRK2-PD vs\nhealthy controls', 'LRRK2-PD vs\nsporadic PD',
    'NMC-LRRK2 vs\nhealthy controls', 'NMC-LRRK2 vs\nLRRK2-PD',
)


def read_results(path):
    with path.open(newline='') as f:
        relevant = [row for row in csv.DictReader(f) if row['contrast'] in contrasts
                    and row['BH_FDR'] not in ('', 'NA')
                    and float(row['BH_FDR']) < 0.05]
    seen = set()
    result = []
    for row in relevant:
        k = row['database'], row['contrast'], row['pathway_name']
        assert k not in seen, k
        seen.add(k)
        q = float(row['BH_FDR'])
        nes = float(row['NES'])
        assert 0 < q < 0.05 and math.isfinite(nes)
        result.append((k[0], k[1], k[2], q, nes))
    return result


def choose_panel(data, database):
    selected = []
    for contrast, positive in itertools.product(contrasts, (True, False)):
        subset = [r for r in data if r[0] == database and r[1] == contrast and (r[4] > 0) == positive]
        ordered = sorted(subset, key=lambda r: (r[3], -abs(r[4]), r[2]))
        selected.extend(ordered[:5])
    return sorted(selected, key=lambda r: (r[3], -abs(r[4]), r[2]))


def pathway_label(code):
    name = code.split('_', 1)[1].replace('_', ' ').lower()
    special = {
        'formation of fibrin clot clotting cascade': 'Formation of fibrin clot (clotting cascade)',
        'signaling by tgfb family members': 'Signalling by TGF-β family members',
        'ecm proteoglycans': 'ECM proteoglycans',
        'response to bmp': 'Response to BMP',
        'mrna metabolic process': 'mRNA metabolic process',
        'rna splicing': 'RNA splicing',
        'toll like receptor cascades': 'Toll-like receptor cascades',
        'metabolism of fat soluble vitamins': 'Metabolism of fat-soluble vitamins',
        'alpha amino acid metabolic process': 'Alpha-amino acid metabolic process',
        'cell cell adhesion': 'Cell–cell adhesion',
        'small molecule metabolic process': 'Small-molecule metabolic process',
        'small molecule catabolic process': 'Small-molecule catabolic process',
        'defense response to other organism': 'Defence response to other organism',
        'cell adhesion': 'Cell adhesion',
    }
    label = special.get(name, name.capitalize())
    return label


csf, plasma = read_results(csf_path), read_results(plasma_path)
assert len(csf) == 27 and len(plasma) == 57
panels = [
    ('A', 'CSF Reactome', choose_panel(csf, 'Reactome')),
    ('B', 'CSF GO Biological Process', choose_panel(csf, 'GO_BP')),
    ('C', 'Plasma Reactome', choose_panel(plasma, 'Reactome')),
    ('D', 'Plasma GO Biological Process', choose_panel(plasma, 'GO_BP')),
]
assert any(r[1:3] == ('LRRK2_PD_vs_Sporadic_PD', 'REACTOME_TOLL_LIKE_RECEPTOR_CASCADES') for r in panels[0][2])
assert any(r[1:3] == ('LRRK2_Prodromal_vs_LRRK2_PD', 'GOBP_ALCOHOL_BIOSYNTHETIC_PROCESS') for r in panels[1][2])

arial = Path('/System/Library/Fonts/Supplemental/Arial.ttf')
if arial.exists():
    matplotlib.font_manager.fontManager.addfont(str(arial))
    arial_bold = arial.with_name('Arial Bold.ttf')
    if arial_bold.exists():
        matplotlib.font_manager.fontManager.addfont(str(arial_bold))
    matplotlib.rcParams['font.family'] = FontProperties(fname=str(arial)).get_name()
matplotlib.rcParams['axes.unicode_minus'] = True
ink, muted, line = '#20252A', '#656D77', '#D9DFE5'
scale_max = 2.5
assert max(abs(r[4]) for r in csf + plasma) <= scale_max
cmap = LinearSegmentedColormap.from_list('nes', ['#2166AC', '#F8F9FB', '#B2182B'])
norm = Normalize(-1, 1)


def dot_area(score):
    return 62.0 * score**1.18


width = 8.65
plot_left, plot_width = 4.12, 4.22
row_height = 0.268
panel_overhead = 1.05
panel_paths = [list(dict.fromkeys(r[2] for r in rows)) for _, _, rows in panels]
heights = [len(paths)*row_height + panel_overhead + sum(
    0.105 for p in paths if len(pathway_label(p)) > 59) for paths in panel_paths]
height = sum(heights) + 0.86
fig = plt.figure(figsize=(width, height), facecolor='white')
renderer = fig.canvas.get_renderer()
font = FontProperties(size=9.7)


def fig_text(x, y, string, **kwargs):
    return fig.text(x/width, y/height, string, **kwargs)


def wrap_to_width(label):
    lines = ['']
    for word in label.split():
        candidate = (lines[-1] + ' ' + word).lstrip()
        if lines[-1] and renderer.get_text_width_height_descent(candidate, font, False)[0] > 3.77*fig.dpi:
            lines.append(word)
        else:
            lines[-1] = candidate
    return '\n'.join(lines)


y = height - 0.31
for (tag, title, rows), paths in zip(panels, panel_paths):
    names = [wrap_to_width(pathway_label(p)) for p in paths]
    row_heights = [row_height + 0.14*s.count('\n') for s in names]
    plot_height = sum(row_heights)
    center = [v + h/2 for v, h in zip(itertools.accumulate([0, *row_heights]), row_heights)]
    top = y - 0.245
    bottom = top - plot_height
    ax = fig.add_axes([plot_left/width, bottom/height, plot_width/width, plot_height/height])
    ax.set(xlim=(-0.5, 3.5), ylim=(plot_height, 0))
    ax.set_axis_off()
    fig_text(0.22, y, tag, color=ink, va='center', size=15.3, weight='bold')
    fig_text(width/2, y, title, color=ink, ha='center', va='center', size=13.1, weight='bold')
    positions = dict(zip(paths, center))
    present = {row[1] for row in rows}
    for x, (contrast, label) in enumerate(zip(contrasts, labels)):
        ax.vlines(x, 0, plot_height, lw=0.46, color='#E5E9EE', zorder=1)
        fig_text(plot_left + ((x+0.5)/4)*plot_width, bottom-0.09, label,
                 color=ink, va='top', ha='center', size=9.4, weight='bold', linespacing=1.05)
        if contrast not in present:
            ax.text(x, center[-1], 'No pathway met\nFDR < 0.05', ha='center', va='center',
                    color=muted, fontsize=8.15, linespacing=1.12, zorder=3,
                    bbox={'facecolor': 'white', 'edgecolor':'none', 'pad': 1.5})
    for ypos, label in zip(center, names):
        fig_text(plot_left - 0.12, top-ypos, label, ha='right', va='center',
                 color=ink, size=9.7, linespacing=1.03)
    for contrast in contrasts:
        points = sorted((positions[r[2]], math.sqrt(dot_area(-math.log10(r[3]))))
                        for r in rows if r[1] == contrast)
        for (a, da), (b, db) in zip(points, points[1:]):
            assert (b-a)*72 - (da+db)/2 - 0.46 >= 1.8, (tag, contrast, a, b, (b-a)*72 - (da+db)/2 - 0.46)
    ax.scatter([contrasts.index(r[1]) for r in rows], [positions[r[2]] for r in rows],
               c=[r[4]/scale_max for r in rows], s=[dot_area(-math.log10(r[3])) for r in rows],
               cmap=cmap, norm=norm, edgecolors='#374151', linewidths=0.46, zorder=4, clip_on=False)
    y = bottom - (panel_overhead - 0.245)
assert y > 0.45, y

legend_y = 0.48
fig_text(2.07, legend_y+0.02, r'$-\log_{10}(\mathrm{FDR})$', size=9.7, color=ink, va='center')
sizes = fig.add_axes([2.95/width, (legend_y-0.13)/height, 1.75/width, 0.28/height])
sizes.set(xlim=(-0.27, 2.73), ylim=(0, 1))
sizes.set_axis_off()
for x, score in enumerate((2, 4, 6)):
    sizes.scatter([x],[0.52],s=[dot_area(score)], facecolors='white', edgecolors='#505962', linewidths=0.65,clip_on=False)
    sizes.text(x+0.35, 0.52, str(score), color=ink, fontsize=9.3, ha='left', va='center', clip_on=False)
fig_text(4.95, legend_y+0.02, 'NES / 2.5', size=9.7, color=ink, weight='bold', va='center')
color_ax = fig.add_axes([5.67/width, (legend_y-0.050)/height, 2.2/width, 0.125/height])
bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm,cmap=cmap), cax=color_ax,
                   orientation='horizontal', ticks=[-1,-0.5,0,0.5,1],
                   format=matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'.replace('-', '−')))
bar.outline.set_linewidth(0.52)
bar.outline.set_edgecolor('#8A929A')
bar.ax.tick_params(length=2.2, width=0.55, labelsize=9.3, colors=ink, pad=2)
fig.savefig(figure_path, dpi=300, facecolor='white')
