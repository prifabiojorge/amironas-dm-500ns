from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'svg.hashsalt':'R22'})
rows=read_csv(DATA/'chemistry/Table_S7_chemical_descriptors.csv')
inputs=[{'label':x['ligand']} for x in read_csv(DATA/'chemistry/Table_S1_exact_ligand_identities.csv')]
n=9
similarity=np.array([[float(v) for k,v in row.items() if k!='label'] for row in read_csv(DATA/'chemistry/Table_S8_Morgan_Tanimoto_matrix.csv')])
scores=np.array([[float(r[k]) for k in ['PC1','PC2']] for r in read_csv(DATA/'chemistry/Table_S11_descriptor_PCA_scores.csv')])
explained=json.loads((DATA/'chemistry/Table_S11_descriptor_PCA_metadata.json').read_text())['explained_variance_ratio']
HERE=FIG
fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.5), constrained_layout=True)
image = axes[0].imshow(similarity, cmap="viridis", vmin=0, vmax=1)
axes[0].set_xticks(range(n), [x["label"] for x in inputs], rotation=55, ha="right", fontsize=8)
axes[0].set_yticks(range(n), [x["label"] for x in inputs], fontsize=8)
axes[0].set_title("A  Morgan fingerprint similarity")
for i in range(n):
    for j in range(n):
        axes[0].text(j, i, f"{similarity[i,j]:.2f}", ha="center", va="center", fontsize=6.5,
                     color="white" if similarity[i,j] < 0.45 else "black")
fig.colorbar(image, ax=axes[0], fraction=0.046, pad=0.03, label="Tanimoto coefficient")

for i, item in enumerate(inputs):
    axes[1].scatter(scores[i, 0], scores[i, 1], s=70, edgecolor="black", linewidth=0.5,
                    label=f"{i + 1}  {item['label']}")
    axes[1].annotate(str(i + 1), (scores[i, 0], scores[i, 1]), ha="center", va="center", fontsize=7, color="white")
axes[1].axhline(0, color="0.8", lw=0.8)
axes[1].axvline(0, color="0.8", lw=0.8)
axes[1].set_xlabel(f"PC1 ({explained[0]*100:.1f}%)")
axes[1].set_ylabel(f"PC2 ({explained[1]*100:.1f}%)")
axes[1].set_title("B  Standardized descriptor projection")
axes[1].legend(loc="center", bbox_to_anchor=(0.60, 0.53), frameon=False, fontsize=8, ncol=2,
               columnspacing=1.1, handletextpad=0.4)
for spine in ("top", "right"):
    axes[1].spines[spine].set_visible(False)
fig.savefig(HERE / "fig5_chemical_space.png", dpi=300)
fig.savefig(HERE / "fig5_chemical_space.pdf")
plt.close(fig)

