"""Render archived 0/500 ns poses and sampled COM paths, without new MD."""
import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np
import pymol2
from pymol.cgo import CYLINDER

HERE = Path(__file__).resolve().parent
OUT = HERE/'output'
COLORS = ['#0072B2','#D55E00','#009E73','#CC79A7','#785EF0','#E69F00','#A45159','#168AAD','#5D737E']
SELECTED = [0,3,5]


def main():
    OUT.mkdir(exist_ok=True)
    data = json.loads((HERE/'COORDINATES.json').read_text(encoding='utf-8'))
    original = json.loads((HERE/'RENDER.json').read_text(encoding='utf-8'))
    with pymol2.PyMOL() as p:
        cmd = p.cmd
        cmd.set('max_threads', min(48,int(os.environ.get('SLURM_CPUS_PER_TASK','4'))))
        cmd.bg_color('white')
        for key,value in [('orthoscopic',1),('retain_order',1),('ray_shadows',0),('ambient',.5),
                          ('specular',.15),('antialias',2),('ray_trace_mode',1),
                          ('ray_trace_gain',.015),('cartoon_fancy_helices',1),
                          ('cartoon_smooth_loops',1),('depth_cue',0),('ray_opaque_background',1)]:
            cmd.set(key,value)
        cmd.load(str(HERE/'protein_reference.pdb'),'protein')
        assert cmd.count_atoms('protein and name CA') == 676
        cmd.dss('protein')
        residues = '+'.join(map(str,data['residues']))
        cmd.select('pocket','protein and resi '+residues)
        cmd.select('local_context','byres (protein within 18 of pocket)')
        cmd.hide('everything')
        cmd.show('cartoon','local_context')
        cmd.color('gray80','protein')
        cmd.set('cartoon_transparency',.55,'protein')
        cmd.show('sticks','pocket')
        cmd.set('stick_radius',.10,'pocket')
        cmd.color('palegreen','pocket')
        checks = []
        for i in SELECTED:
            system = data['systems'][i]
            template = (HERE/(system['system']+'_500ns.pdb')).read_text(encoding='utf-8')
            rgb = tuple(int(COLORS[i][j:j+2],16)/255 for j in (1,3,5))
            for state,field in [('initial','initial_heavy_angstrom'),('final','final_heavy_angstrom')]:
                if state=='initial' and i!=3:
                    continue
                coords = np.array(system[field])
                assert coords.shape == (system['heavy_atoms'],3)
                lines = []
                for line in template.splitlines():
                    if line.startswith(('ATOM  ','HETATM')):
                        atom_id = int(line[6:11])
                        x,y,z = coords[atom_id-1]
                        line = line[:30]+f'{x:8.3f}{y:8.3f}{z:8.3f}'+line[54:]
                    lines.append(line)
                obj = f'{state}_{i+1}'
                cmd.read_pdbstr('\n'.join(lines)+'\n',obj)
                assert cmd.count_atoms(obj) == system['heavy_atoms']
                atoms = cmd.get_model(obj).atom
                assert {a.id for a in atoms} == set(range(1,system['heavy_atoms']+1))
                for atom in atoms:
                    assert np.max(np.abs(np.array(atom.coord)-coords[atom.id-1])) < .0011
                cmd.unbond(obj,obj)
                for a,b in system['bonds']:
                    cmd.bond(f'{obj} and id {a}',f'{obj} and id {b}')
                atoms = cmd.get_model(obj).atom
                actual = {tuple(sorted((atoms[a].id,atoms[b].id))) for a,b,_ in cmd.get_bonds(obj)}
                assert actual == {tuple(sorted(pair)) for pair in system['bonds']}
                color = rgb if state=='final' else tuple(.7+.3*c for c in rgb)
                cmd.set_color(obj+'_color',color)
                cmd.color(obj+'_color',obj)
                cmd.show('sticks',obj)
                cmd.set('stick_radius', .20 if state=='final' else .10, obj)
                if state=='initial':
                    cmd.set('stick_transparency',.45,obj)
            all_positions = np.array(system['com_angstrom'])
            assert all_positions.shape == (51,3)
            path = all_positions[::10]
            assert path.shape == (6,3)
            cgo = []
            for a,b in zip(path[:-1],path[1:]):
                distance = np.linalg.norm(b-a)
                if distance>1e-8:
                    # Dashed connections are visual guides between fixed samples.
                    steps = max(1,math.ceil(distance/.35))
                    for step in range(steps):
                        first = a+(b-a)*step/steps
                        last = a+(b-a)*(step+.55)/steps
                        cgo.extend([CYLINDER,*first,*last,.045,*rgb,*rgb])
            cmd.load_cgo(cgo,'path_'+str(i+1))
            checks.append(dict(system=system['system'],id=i+1,atoms=system['heavy_atoms'],
                               displayed_pose_atom_ids_and_bonds='PASS',COM_samples=6,
                               initial_pose_displayed=(i==3)))
        cmd.set_view(original['views']['pocket'])
        cmd.png(str(OUT/'pocket_motion.png'),width=1600,height=1600,dpi=600,ray=1)
        cmd.save(str(OUT/'pocket_motion.pse'))
        record = dict(status='PASS_ARCHIVED_COORDINATE_POCKET_RENDER',
                      job=os.environ.get('SLURM_JOB_ID'),pymol=list(cmd.get_version()),
                      coordinate_sha256=hashlib.sha256((HERE/'COORDINATES.json').read_bytes()).hexdigest(),
                      selected=checks,view=list(cmd.get_view()),
                      sampling='Archived 500 ns poses for 1/4/6; additional 0 ns lupeol pose; six COM samples every 100 ns',
                      initial_poses='Lupeol only: thin pale sticks',final_poses='1/4/6: thick saturated sticks',
                      context='Common initial AF7 protein and pocket, not each trajectory side-chain conformation',
                      molecular_coordinates_changed=False,new_MD=False,new_endpoints=False)
    (OUT/'POCKET_RENDER.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    print('PASS_ARCHIVED_POCKET_RENDER',flush=True)


if __name__=='__main__':
    main()
