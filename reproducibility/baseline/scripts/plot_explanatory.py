"""Publication plots from compact summaries only; runs in existing amber_env."""
import csv
import gzip
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from common import ROOT, FIG
DATA = ROOT / 'data/explanatory'
FIG.mkdir(exist_ok=True)
summary = json.loads((DATA / 'SUMMARY.json').read_text(encoding='utf-8'))
systems = summary['systems']
labels = [s['label'].replace(' (modeled)', '*') for s in systems]
ids = [s['system'] for s in systems]
plt.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'svg.fonttype': 'none'})


def read(name):
    with gzip.open(DATA / (name + '.csv.gz'), 'rt', newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(FIG / (name + '.png'), dpi=220, facecolor='white')
    fig.savefig(FIG / (name + '.pdf'), metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)


def intervals(ax, metric, offset=0, color='#167D8D', label=None):
    for i, s in enumerate(systems):
        r = s['geometry'][metric]
        y = i + offset
        ax.plot([float(r['p05']), float(r['p95'])], [y, y], color=color, lw=1)
        ax.plot([float(r['p25']), float(r['p75'])], [y, y], color=color, lw=5, solid_capstyle='butt')
        ax.scatter(float(r['median']), y, color=color, s=24,
                   label=label if i == 0 else None, zorder=3)


with (DATA / 'contact_figure_values.csv').open(encoding='utf-8', newline='') as f:
    contacts = list(csv.DictReader(f))
selected = summary['compact_residues']
lookup = {(r['system'], int(r['resid'])): r for r in contacts
          if r['window'] == 'full' and float(r['cutoff_nm']) == .4}
matrix = np.array([[100 * float(lookup[(s, r)]['occupancy']) for r in selected] for s in ids])
assert matrix.shape == (9, len(selected)) and len(selected) == 24
fig, ax = plt.subplots(figsize=(14, 5.8), layout='constrained')
im = ax.imshow(matrix, vmin=0, vmax=100, cmap='cividis', aspect='auto')
ax.set_yticks(range(9), labels)
reslabels = [lookup[(ids[0], r)]['resname'].title() + str(r) +
             ('*' if lookup[(ids[0], r)]['pocket'] == 'True' else '') for r in selected]
ax.set_xticks(range(len(selected)), reslabels, rotation=60, ha='right')
ax.set_title('Residue contact occupancy at ≤0.40 nm | Full 500 ns', loc='left', pad=14)
fig.colorbar(im, ax=ax, label='Frames with contact (%)', shrink=.8)
fig.supxlabel('* Operational pocket; α-amyrone* denotes the modeled stereoisomer', fontsize=9)
save(fig, 'Figure_6_contacts')

fig, axes = plt.subplots(1, 3, figsize=(15, 6), sharey=True, layout='constrained',
                         gridspec_kw={'width_ratios': [1.1, 1.1, .8]})
intervals(axes[0], 'ligand_heavy_after_CA_fit_nm')
intervals(axes[1], 'ligand_heavy_after_self_fit_nm', -.13, '#9E4669', 'Internal RMSD')
intervals(axes[1], 'ligand_COM_displacement_after_CA_fit_nm', .13, '#167D8D', 'COM displacement')
axes[2].barh(range(9), [100 * float(s['hb']['occupancy']) for s in systems], color='#647B3D', height=.55)
for i, s in enumerate(systems):
    v = 100 * float(s['hb']['occupancy'])
    axes[2].text(v + 1, i, f'{v:.2f}', va='center', fontsize=9)
axes[0].set_yticks(range(9), labels)
axes[0].invert_yaxis()
for ax, title in zip(axes, ['A  Relative heavy-atom RMSD', 'B  Internal motion and COM', 'C  Any direct H-bond']):
    ax.set_title(title, loc='left', fontsize=11, pad=12)
    ax.set_ylim(8.6, -.6)
    ax.grid(axis='x', alpha=.18)
    ax.set_axisbelow(True)
axes[0].set_xlabel('RMSD (nm)')
axes[1].set_xlabel('Distance (nm)')
axes[1].legend(loc='lower right', fontsize=8)
axes[2].set_xlabel('Frames (%)')
axes[2].set_xlim(0, 80)
fig.supxlabel('Geometry: median, IQR and 5th–95th percentiles | One trajectory per ligand | * Modeled stereoisomer', fontsize=10)
save(fig, 'Figure_7_geometry_hbonds')

fig, axes = plt.subplots(1, 2, figsize=(14, 7.2), sharey=True, layout='constrained')
y = np.arange(9)
for term, model, color, offset, label in [
    ('GGAS', 'gb', '#444444', -.22, 'Gas (both models)'),
    ('GSOLV', 'gb', '#167D8D', 0, 'GB solvation'),
    ('GSOLV', 'pb', '#9E4669', .22, 'PB solvation')]:
    axes[0].barh(y + offset, [s['energy'][model][term] for s in systems], height=.21, color=color, label=label)
polar = np.array([s['polar_shift'] for s in systems])
nonpolar = np.array([s['nonpolar_shift'] for s in systems])
axes[1].barh(y, polar, height=.5, color='#167D8D', label='Polar contrast')
axes[1].barh(y, nonpolar, left=polar, height=.5, color='#AD6A2B', label='Nonpolar contrast')
axes[1].scatter([s['total_shift'] for s in systems], y, marker='|', s=140, color='black', label='Reported total contrast', zorder=3)
axes[0].set_yticks(y, labels)
axes[0].set_ylim(8.6, -.6)
for ax, title in zip(axes, ['A  Gas and solvation contributions', 'B  PB minus GB: solvation balance']):
    ax.set_title(title, loc='left', pad=12)
    ax.axvline(0, color='black', lw=.6)
    ax.set_xlabel('Mean energy (kcal mol⁻¹)')
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.14), fontsize=9, frameon=False)
    ax.grid(axis='x', alpha=.15)
    ax.set_axisbelow(True)
fig.supxlabel('101 matched configurations per system/model | Archived components, no new endpoints | * Modeled stereoisomer', fontsize=10)
save(fig, 'Figure_8_energy_balance')

geometry = read('geometry')
hbonds = read('hbonds_aggregate')
fig, axes = plt.subplots(2, 2, figsize=(13, 10), layout='constrained')
for ax, metric, title, cmap in zip(axes.flat,
    ['ligand_heavy_after_CA_fit_nm', 'ligand_heavy_after_self_fit_nm',
     'ligand_COM_displacement_after_CA_fit_nm', 'hbond'],
    ['Relative heavy-atom RMSD (nm)', 'Internal heavy-atom RMSD (nm)',
     'COM displacement (nm)', 'Any direct H-bond (%)'],
    ['cividis', 'cividis', 'cividis', 'YlGn']):
    values = []
    for system in ids:
        if metric == 'hbond':
            rows = {r['window']: 100 * float(r['occupancy']) for r in hbonds
                    if r['system'] == system and r['group'] == 'system'}
        else:
            rows = {r['window']: float(r['mean']) for r in geometry
                    if r['system'] == system and r['metric'] == metric}
        values.append([rows['block' + str(i)] for i in range(1, 6)])
    im = ax.imshow(values, aspect='auto', cmap=cmap, vmin=0)
    ax.set_yticks(range(9), labels, fontsize=9)
    ax.set_xticks(range(5), ['0–100', '100–200', '200–300', '300–400', '400–500'], rotation=35, ha='right')
    ax.set_title(title, loc='left', pad=10)
    ax.set_xlabel('Prespecified block (ns)')
    fig.colorbar(im, ax=ax, shrink=.8)
fig.supxlabel('Blocks are temporal summaries, not independent replicas | Half-open blocks except final endpoint | * Modeled stereoisomer', fontsize=10)
save(fig, 'Figure_S1_blocks')
print('PLOTS_OK: four PNG/PDF pairs from compact tables')
