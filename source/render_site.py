"""PyMOL ray-traced overview and nine matched site views; no new scientific analysis."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pymol2
from pymol.cgo import BEGIN,END,LINE_STRIP,COLOR,VERTEX,LINEWIDTH

HERE=Path(__file__).resolve().parent
OUT=HERE/'output'
DATA=json.loads((OUT/'COORDINATES.json').read_text(encoding='utf-8'))
COLORS=['#0072B2','#D55E00','#009E73','#CC79A7','#785EF0','#E69F00','#A45159','#168AAD','#5D737E']


def main():
    with pymol2.PyMOL() as p:
        cmd=p.cmd
        cmd.set('max_threads',min(48,int(os.environ.get('SLURM_CPUS_PER_TASK','4'))))
        cmd.bg_color('white')
        for k,v in [('orthoscopic',1),('retain_order',1),('ray_shadows',0),('ambient',.5),('specular',.15),
                    ('antialias',2),('ray_trace_mode',1),('ray_trace_gain',.015),
                    ('cartoon_fancy_helices',1),('cartoon_smooth_loops',1),
                    ('depth_cue',0),('ray_opaque_background',1),('stick_radius',.16)]:
            cmd.set(k,v)
        cmd.load(str(OUT/'protein_reference.pdb'),'protein')
        assert cmd.count_atoms('protein and name CA')==676
        cmd.dss('protein')
        cmd.color('gray75','protein')
        residues='+'.join(str(x) for x in DATA['residues'])
        cmd.select('pocket','protein and resi '+residues)
        cmd.select('local_context','byres (protein within 18 of pocket)')
        cmd.hide('everything')
        cmd.show('cartoon','protein')
        cmd.show('sticks','pocket')
        cmd.color('palegreen','pocket')
        cmd.set('cartoon_color','gray75','protein')
        versions=dict(pymol=list(cmd.get_version()))
        for i,s in enumerate(DATA['systems']):
            obj='lig_'+str(i+1)
            cmd.load(str(OUT/(s['system']+'_500ns.pdb')),obj)
            assert cmd.count_atoms(obj)==s['heavy_atoms']
            loaded=cmd.get_model(obj).atom
            assert {a.id for a in loaded}==set(range(1,s['heavy_atoms']+1))
            expected_xyz=np.array(s['final_heavy_angstrom'])
            for atom in loaded:
                assert np.max(np.abs(np.array(atom.coord)-expected_xyz[atom.id-1]))<.0011
            cmd.unbond(obj,obj)
            for a,b in s['bonds']:cmd.bond(f'{obj} and id {a}',f'{obj} and id {b}')
            loaded=cmd.get_model(obj).atom
            actual={tuple(sorted((loaded[a].id,loaded[b].id))) for a,b,order in cmd.get_bonds(obj)}
            assert actual=={tuple(sorted(pair)) for pair in s['bonds']}
            rgb=tuple(int(COLORS[i][j:j+2],16)/255 for j in (1,3,5))
            cmd.set_color('ligcolor_'+str(i+1),rgb)
            cmd.color('ligcolor_'+str(i+1),obj)
            cmd.color('oxygen',obj+' and elem O')
            cmd.show('sticks',obj)
            path_rgb=tuple(.55+.45*c for c in rgb)
            path=[LINEWIDTH,1.5,BEGIN,LINE_STRIP,COLOR,*path_rgb]
            for xyz in s['com_angstrom']:path.extend([VERTEX,*xyz])
            path.append(END)
            cmd.load_cgo(path,'path_'+str(i+1))
            cmd.pseudoatom('start_'+str(i+1),pos=s['com_angstrom'][0],vdw=.28)
            cmd.color('black','start_'+str(i+1))
            cmd.show('spheres','start_'+str(i+1))
            cmd.disable('path_'+str(i+1));cmd.disable('start_'+str(i+1))
        cmd.reset();cmd.zoom('protein',buffer=4)
        view=cmd.get_view()
        cmd.png(str(OUT/'panel_A_overview.png'),width=1450,height=1950,dpi=600,ray=1)
        cmd.scene('A_overview','store')
        low,high=np.array(DATA['zoom_extent_angstrom'])
        pad=4.0
        for i in range(8):
            xyz=np.array([high[d] if i&(1<<d) else low[d] for d in range(3)])
            xyz+=np.array([pad if i&(1<<d) else -pad for d in range(3)])
            cmd.pseudoatom('zoom_bounds',pos=xyz.tolist())
        cmd.zoom('zoom_bounds',buffer=0);pocket_view=cmd.get_view();cmd.disable('zoom_bounds')
        for i,s in enumerate(DATA['systems'],1):
            cmd.hide('cartoon','protein');cmd.show('cartoon','local_context')
            cmd.set('cartoon_transparency',.4,'protein')
            for j in range(1,10):
                for prefix in ['lig_','path_','start_']:cmd.disable(prefix+str(j))
            for prefix in ['lig_','path_','start_']:cmd.enable(prefix+str(i))
            cmd.set_view(pocket_view)
            cmd.png(str(OUT/f'panel_B_{i}.png'),width=1050,height=850,dpi=600,ray=1)
            cmd.scene(f'B_{i}','store')
        cmd.save(str(OUT/'site_9ligands.pse'))
        views=dict(overview=list(view),pocket=list(pocket_view))
    record=dict(status='PASS_PYMOL_RAY_RENDER',software=versions,colors=COLORS,views=views,
        source_sha256=hashlib.sha256((OUT/'COORDINATES.json').read_bytes()).hexdigest(),
        sampling=DATA['sampling'],same_pocket_camera=True,ligand_bonds_checked=True,
        atom_identity_check='Original PDB serial IDs and coordinates, independent of internal PyMOL ordering',
        protein_cartoon='PyMOL geometry-based secondary-structure depiction; not a new DSSP analysis',
        representation='Reference protein and pocket; individually CA-aligned ligands at 500 ns; sampled COM paths; no simultaneous nine-ligand binding')
    (OUT/'RENDER.json').write_text(json.dumps(record,indent=2)+'\n')
    print('PASS_PYMOL_SITE_FIGURE',flush=True)


if __name__=='__main__':main()
