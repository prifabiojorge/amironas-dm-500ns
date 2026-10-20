from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'svg.hashsalt':'R22'})
POCKET=[68,108,109,110,129,130,133,134,137]
pocket_rows=read_csv(DATA/'decomposition/pocket_decomposition.csv.gz')
summaries=read_csv(DATA/'decomposition/all_residue_summary.csv.gz')
for rows in [pocket_rows,summaries]:
 for row in rows:
  row['simulation_resid']=int(row['simulation_resid'])
  row['MM_plus_polar']=float(row['MM_plus_polar'])
systems=[m['system'] for m in MOLECULES]
out=FIG
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
molecules=MOLECULES
names=[r['publication_label'].replace(' (modeled)','') for r in molecules]
systems=[r['system'] for r in molecules]
residue_names=[next(r['resname'] for r in pocket_rows if r['simulation_resid']==n) for n in POCKET]
labels=[name.title()+str(n) for name,n in zip(residue_names,POCKET)]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none','pdf.fonttype':42})
matrices=[]
for model in ('gb','pb'):
    matrices.append(np.array([[next(r['MM_plus_polar'] for r in pocket_rows if r['system']==s and r['model']==model and r['simulation_resid']==n) for n in POCKET] for s in systems]))
limit=max(float(np.abs(m).max()) for m in matrices)
fig,axes=plt.subplots(1,2,figsize=(10,4.3),sharey=True,layout='constrained')
for ax,matrix,title in zip(axes,matrices,['A  GB: MM + polar','B  PB: MM + polar']):
    image=ax.imshow(matrix,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit),aspect='auto')
    ax.set_title(title,loc='left',fontsize=11,fontweight='bold')
    ax.set_xticks(range(9),labels,rotation=50,ha='right')
    ax.set_yticks(range(9),names)
fig.colorbar(image,ax=axes,label='Mean residue contribution (kcal mol⁻¹)',shrink=.85)
for extension in ('png','pdf','svg'):fig.savefig(out/('Figure_11_residue_decomposition.'+extension),dpi=400,bbox_inches='tight')
plt.close(fig)
arrays=[]
for model,term in [('gb','van der Waals'),('gb','Electrostatic'),('gb','Polar Solvation'),('pb','Polar Solvation')]:
    arrays.append(np.array([[float(next(r[term] for r in summaries if r['system']==s and r['model']==model and r['side']=='R' and int(r['simulation_resid'])==n)) for n in POCKET] for s in systems]))
limit=max(float(np.abs(m).max()) for m in arrays)
fig,axes=plt.subplots(2,2,figsize=(10.2,8.2),sharey=True,layout='constrained')
for ax,matrix,title in zip(axes.flat,arrays,['A  van der Waals','B  Electrostatic','C  GB polar solvation','D  PB polar solvation']):
    image=ax.imshow(matrix,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit),aspect='auto')
    ax.set_title(title,loc='left',fontsize=11,fontweight='bold')
    ax.set_xticks(range(9),labels,rotation=50,ha='right');ax.set_yticks(range(9),names)
fig.colorbar(image,ax=axes.ravel().tolist(),label='Mean contribution (kcal mol⁻¹)',shrink=.8)
for extension in ('png','pdf','svg'):fig.savefig(out/('Figure_S6_energy_components.'+extension),dpi=400,bbox_inches='tight')
plt.close(fig)
