from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'svg.hashsalt':'R22'})
times=read_csv(DATA/'structural/structural_timeseries.csv.gz')
rmsfs=read_csv(DATA/'structural/rmsf_per_residue.csv')
records=[]
POCKET=[68,108,109,110,129,130,133,134,137]
COLORS=['#0072B2','#D55E00','#009E73','#CC79A7','#785EF0','#E69F00','#A45159','#168AAD','#5D737E']
for i,mol in enumerate(MOLECULES):
 t=[r for r in times if r['system']==mol['system']]
 f=[r for r in rmsfs if r['system']==mol['system']]
 assert len(t)==5001 and len(f)==676
 d={'rmsf':np.array([[float(r['simulation_resid']),float(r['rmsf_nm'])] for r in f]),
    'rg':np.array([[float(r['time_ns'])*1000,float(r['protein_rg_nm'])] for r in t]),
    'sasa':np.array([[float(r['time_ns'])*1000,float(r['complex_sasa_nm2']),float(r['ligand_exposed_sasa_nm2'])] for r in t]),
    'buried':np.array([float(r['ligand_buried_sasa_nm2']) for r in t])}
 records.append(dict(system=mol['system'],label=mol['publication_label'].replace(' (modeled)',''),color=COLORS[i],data=d))
out=FIG
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,
                     'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})

def export(fig, stem):
    for suffix in ('png','pdf','svg'):
        fig.savefig(out/(stem+'.'+suffix),dpi=400,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def smooth(values):
    # shortcut: ten-frame averages are display-only; CSVs retain every frame.
    values=np.asarray(values)
    return np.r_[np.arange(499)+.45,499.5],np.r_[values[:4990].reshape(499,10).mean(axis=1),values[4990:].mean()]

fig, axes = plt.subplots(2,2,figsize=(10.4,7.4))
for r in records:
    d=r['data']
    axes[0,0].plot(d['rmsf'][:,0],d['rmsf'][:,1],color=r['color'],lw=.8,label=r['label'])
    mask=(d['rmsf'][:,0]>=60)&(d['rmsf'][:,0]<=145)
    axes[0,1].plot(d['rmsf'][mask,0],d['rmsf'][mask,1],color=r['color'],lw=1)
    axes[1,0].plot(*smooth(d['rg'][:,1]),color=r['color'],lw=.7)
    axes[1,1].plot(*smooth(d['buried']),color=r['color'],lw=.7)
for ax,title in zip(axes.flat,['A  Protein flexibility','B  Pocket-region flexibility','C  Protein compactness','D  Ligand interfacial burial']):
    ax.set_title(title,loc='left',fontsize=10,fontweight='bold')
for ax in axes[0]:
    ax.set_xlabel('Simulation residue number');ax.set_ylabel('Cα RMSF (nm)')
for resid in POCKET:
    axes[0,1].axvline(resid,color='#BBBBBB',lw=.6,alpha=.6,zorder=0)
for ax in axes[1]:ax.set_xlabel('Time (ns)');ax.set_xlim(0,500)
axes[1,0].set_ylabel('Protein Rg (nm)')
axes[1,1].set_ylabel('Ligand-side buried SASA (nm²)')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.015))
fig.tight_layout(rect=(0,.09,1,1))
export(fig,'Figure_10_structural_profiles')
for kind,stem,ylabel in [('rmsf','Figure_S3_RMSF','Cα RMSF (nm)'),('rg','Figure_S4_Rg','Protein Rg (nm)'),('sasa','Figure_S5_SASA','SASA (nm²)')]:
    fig,axs=plt.subplots(3,3,figsize=(10.5,7.8),sharex=True,sharey=True)
    for ax,r in zip(axs.flat,records):
        d=r['data'];ax.set_title(r['label'],loc='left',fontsize=10)
        if kind=='rmsf':
            ax.plot(d['rmsf'][:,0],d['rmsf'][:,1],color=r['color'],lw=.8)
            for resid in POCKET:ax.axvline(resid,color='#DDDDDD',lw=.6,zorder=0)
        elif kind=='rg':
            ax.plot(d['rg'][:,0]/1000,d['rg'][:,1],color=r['color'],lw=.3,alpha=.32)
            ax.plot(*smooth(d['rg'][:,1]),color=r['color'],lw=.8)
        else:
            ax.plot(d['sasa'][:,0]/1000,d['sasa'][:,2],color='#0072B2',lw=.3,alpha=.28)
            ax.plot(d['sasa'][:,0]/1000,d['buried'],color='#D55E00',lw=.3,alpha=.28)
            ax.plot(*smooth(d['sasa'][:,2]),color='#0072B2',lw=.8,label='Exposed')
            ax.plot(*smooth(d['buried']),color='#D55E00',lw=.8,label='Buried')
        if kind!='rmsf':ax.set_xlim(0,500)
    for ax in axs[-1]:ax.set_xlabel('Simulation residue number' if kind=='rmsf' else 'Time (ns)')
    for ax in axs[:,0]:ax.set_ylabel(ylabel)
    if kind=='sasa':fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
    fig.tight_layout(rect=(0,.04 if kind=='sasa' else 0,1,1))
    export(fig,stem)
