from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'svg.hashsalt':'R22'})
rows=[{k:(v if k=='system' else float(v)) for k,v in r.items()} for r in read_csv(DATA/'core/integrated.csv')]
systems=[r['system'] for r in rows]
HERE=FIG
labels = ['Alpha-amyrin', 'Beta-amyrone', 'Beta-amyrin', 'Lupeol',
          'EPIC (provisional)', 'AF7 (neutral model)', 'Alpha-amyrone',
          'CID 101663382', 'CID 101685610']
assert [s.split('-')[0] for s in systems] == [str(i) for i in range(1, 10)]
plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42})
def save(fig, name):
    fig.tight_layout()
    fig.savefig(HERE / (name + '.png'), dpi=180)
    fig.savefig(HERE / (name + '.pdf'))
    plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
for ax, model, color in zip(axes, ('gb', 'pb'), ('#287c8e', '#b44759')):
    ax.errorbar([r[model + '_mean_kcal_mol'] for r in rows], np.arange(9),
                xerr=[r[model + '_sd_kcal_mol'] for r in rows], fmt='o', color=color, capsize=3)
    ax.set_xlabel('Endpoint estimate (kcal/mol)'); ax.set_title('MM/' + model.upper() + 'SA')
    ax.grid(axis='x', alpha=.2)
axes[0].set_yticks(np.arange(9)); axes[0].set_yticklabels(labels); axes[0].invert_yaxis()
save(fig, 'fig1_energies')

fig, axes = plt.subplots(2, 2, figsize=(12, 8))
for ax, key, title in zip(axes.flat,
        ('protein_rmsd_mean_nm', 'ligand_rmsd_fit_ca_mean_nm', 'rmsf_ca_mean_nm', 'ligand_buried_sasa_nm2'),
        ('Protein RMSD (nm)', 'Ligand RMSD after CA fit (nm)', 'Mean CA RMSF (nm)', 'Ligand-side buried SASA (nm2)')):
    ax.barh(labels, [r[key] for r in rows], color='#287c8e'); ax.invert_yaxis(); ax.set_xlabel(title)
save(fig, 'fig2_structure')

fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for cutoff, color in zip((0.15, 0.20, 0.25), ('#287c8e', '#b44759', '#6b7935')):
    axes[0].plot([r['clusters_' + str(cutoff)] for r in rows], np.arange(9), 'o-', label=str(cutoff)+' nm', color=color)
    axes[1].plot([r['dominant_fraction_' + str(cutoff)] for r in rows], np.arange(9), 'o-', color=color)
axes[0].set_yticks(np.arange(9)); axes[0].set_yticklabels(labels); axes[0].invert_yaxis()
axes[0].legend(); axes[0].set_xlabel('Number of CA conformational clusters')
axes[1].set_xlabel('Dominant cluster fraction'); axes[1].set_xlim(0, 1.03)
save(fig, 'fig3_clusters')

projection = read_csv(DATA/'core/pca_projections.csv')
assert len(projection) == 4509
fig, axes = plt.subplots(3, 3, figsize=(10, 9), sharex=True, sharey=True)
for ax, system, label in zip(axes.flat, systems, labels):
    subset = [r for r in projection if r['system'] == system]
    assert len(subset) == 501
    ax.scatter([float(r['pc1_nm']) for r in subset], [float(r['pc2_nm']) for r in subset], s=4, alpha=.45, color='#287c8e')
    ax.set_title(label); ax.set_xlabel('PC1 (nm)'); ax.set_ylabel('PC2 (nm)')
save(fig, 'fig4_pca')
