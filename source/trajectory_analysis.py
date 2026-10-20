"""Frozen Stage-B analyses. Large arrays stay in the per-system remote directory."""
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np

CUTS = [0.35, 0.40, 0.45, 0.60]
GAS = ['BOND','ANGLE','DIHED','VDWAALS','EEL','1-4 VDW','1-4 EEL']


def sha(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8388608), b''):
            value.update(block)
    return value.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite(values):
    require(np.isfinite(values).all(), 'Nonfinite numbers')
    return values


def windows(times):
    return [('full',np.ones(len(times),dtype=bool)),('last200',times>=300),('last100',times>=400)] + [
        ('block'+str(i+1),(times>=100*i) & ((times<100*(i+1)) if i<4 else (times<=500))) for i in range(5)]


def describe(values):
    values = finite(np.asarray(values,dtype=float))
    require(len(values)>1,'At least two observations required')
    q = np.quantile(values,[.05,.25,.5,.75,.95],method='linear')
    return dict(n=len(values),mean=float(values.mean()),sd=float(values.std(ddof=1)),
                minimum=float(values.min()),p05=float(q[0]),p25=float(q[1]),median=float(q[2]),
                p75=float(q[3]),p95=float(q[4]),maximum=float(values.max()))


def fit(mobile, reference):
    """Equal-weight proper Kabsch rotation, applied to row vectors."""
    center, target = mobile.mean(axis=0), reference.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile-center).T @ (reference-target))
    sign = np.linalg.det(u @ vt)
    rotation = u @ np.diag([1.,1.,1. if sign>0 else -1.]) @ vt
    require(abs(np.linalg.det(rotation)-1)<1e-9,'Improper rotation')
    return rotation, center, target


def rmsd(a,b):
    return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))


def csv_gz(path, fields, rows):
    with Path(path).open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as compressed:
            with io.TextIOWrapper(compressed,encoding='utf-8',newline='') as stream:
                writer = csv.DictWriter(stream,fieldnames=fields)
                writer.writeheader()
                writer.writerows(rows)


def check_geometry_input(n_atoms,n_frames,expected_atoms):
    require(n_atoms==expected_atoms,'Atom count drift')
    require(n_frames==5001,'Frame count drift')


def series(path):
    values=np.array([[float(v) for v in line.split()] for line in Path(path).read_text().splitlines()
                     if line.strip() and not line.startswith(('#','@'))])
    finite(values)
    require(values.shape==(5001,2) and np.allclose(values[:,0],np.arange(5001)*100,rtol=0,atol=.02),'Historical series grid')
    return values[:,1]


def parse_energy(raw):
    tables={}
    model=section=header=None
    for row in csv.reader(io.StringIO(raw.decode('utf-8-sig'))):
        if not row or not any(row): continue
        label=row[0].strip()
        if label in ('GENERALIZED BORN:','POISSON BOLTZMANN:'):
            model='gb' if label.startswith('GENERALIZED') else 'pb'
            section=header=None
        elif len(row)==1:
            section=label
            header=None
        elif label=='Frame #':
            header=row
            require((model,section) not in tables,'Duplicate energy section')
            tables[model,section]={}
        elif header:
            require(len(row)==len(header),'Energy column mismatch')
            frame=int(row[0])
            require(frame not in tables[model,section],'Duplicate frame')
            tables[model,section][frame]=dict(zip(header[1:],map(float,row[1:])))
    result={}
    for model in ('gb','pb'):
        selected=[]
        for prefix in ('complex','receptor','ligand'):
            candidates=[v for (m,s),v in tables.items() if m==model and s.lower().startswith(prefix)]
            require(len(candidates)==1,'Missing/ambiguous '+model+' '+prefix)
            table=candidates[0]
            require(sorted(table)==list(range(1,5002,50)),'Energy frame mismatch')
            fields=list(table[1])
            require(all(list(v)==fields for v in table.values()),'Inconsistent columns')
            selected.append((fields,finite(np.array([[table[f][k] for k in fields] for f in sorted(table)]))))
        require(selected[0][0]==selected[1][0]==selected[2][0],'Mismatched energy terms')
        fields=selected[0][0]
        delta=selected[0][1]-selected[1][1]-selected[2][1]
        polar=['EGB','ESURF'] if model=='gb' else ['EPB','ENPOLAR','EDISPER']
        require(set(GAS+polar+['GGAS','GSOLV','TOTAL'])<=set(fields),'Unknown/missing energy terms; no zero imputation')
        col=lambda term:delta[:,fields.index(term)]
        errors=[np.max(np.abs(sum(col(k) for k in GAS)-col('GGAS'))),
                np.max(np.abs(sum(col(k) for k in polar)-col('GSOLV'))),
                np.max(np.abs(col('GGAS')+col('GSOLV')-col('TOTAL')))]
        require(max(errors)<=.10,'Energy component sum exceeds frozen rounding tolerance')
        saved=[v for (m,s),v in tables.items() if m==model and s.lower().startswith('delta')]
        require(len(saved)==1 and sorted(saved[0])==list(range(1,5002,50)),'Archived Delta section/grid')
        archived=np.array([[saved[0][f][k] for k in fields] for f in sorted(saved[0])])
        finite(archived)
        error=float(np.max(np.abs(archived-delta)))
        require(error<=.10,'Reconstructed vs archived Delta')
        result[model]={'fields':fields,'delta':delta,'sum_errors':list(map(float,errors)),
                       'archived_delta_max_error':error}
    return result


def hbond_flags(xyz, triples, box):
    from MDAnalysis.lib.distances import calc_bonds, calc_angles
    if not len(triples): return np.zeros(0,dtype=bool)
    d,h,a=triples.T
    distance=finite(calc_bonds(xyz[d],xyz[a],box=box))/10
    angle=finite(np.rad2deg(calc_angles(xyz[d],xyz[h],xyz[a],box=box)))
    return (distance<=.35) & (angle>=150)


def energy_outputs(work, sources, expected):
    parsed=parse_energy(Path(sources['energy']['path']).read_bytes())
    times=np.arange(101)*5.
    records=[]
    for model,data in parsed.items():
        for label,mask in windows(times):
            for i,field in enumerate(data['fields']):
                records.append(dict(model=model,window=label,term=field,**describe(data['delta'][mask,i])))
        for label,key in [('full','mean_kcal_mol'),('last200','last200_mean_kcal_mol'),('last100','last100_mean_kcal_mol')]:
            value=next(r['mean'] for r in records if r['model']==model and r['window']==label and r['term']=='TOTAL')
            require(abs(value-expected[model][key])<=.03,'R6 energy mean mismatch '+model+' '+label)
        np.savez_compressed(work/(model+'_energy_series.npz'),time_ns=times,terms=np.array(data['fields']),delta=data['delta'])
    csv_gz(work/'energy_components.csv.gz',list(records[0]),records)
    contrasts=[]
    for term in parsed['gb']['fields']:
        if term not in parsed['pb']['fields']: continue
        diff=parsed['pb']['delta'][:,parsed['pb']['fields'].index(term)]-parsed['gb']['delta'][:,parsed['gb']['fields'].index(term)]
        for label,mask in windows(times): contrasts.append(dict(term=term,contrast='PB_minus_GB',window=label,**describe(diff[mask])))
    csv_gz(work/'energy_contrasts.csv.gz',list(contrasts[0]),contrasts)
    return {m:{k:v for k,v in d.items() if k!='delta'} for m,d in parsed.items()}


def main(bundle, system):
    import resource
    import MDAnalysis as mda
    import scipy
    from MDAnalysis.lib.distances import distance_array
    started=time.monotonic()
    bundle=Path(bundle)
    manifest=json.loads((bundle/'BUNDLE.json').read_text())
    for name,digest in manifest['files'].items(): require(sha(bundle/name)==digest,'Bundle drift '+name)
    inputs=json.loads((bundle/'ENTRADAS.json').read_text())
    selection=next(s for s in json.loads((bundle/'SELECOES.json').read_text())['systems'] if s['system']==system)
    source=next(s for s in inputs['systems'] if s['system']==system)
    software=inputs['software']
    require(platform.python_version()==software['python'],'Python version drift')
    for name,actual in [('MDAnalysis',mda.__version__),('numpy',np.__version__),('scipy',scipy.__version__)]:
        require(actual==software['packages'][name],name+' version drift')
    for item in (software['gmx_executable'],software['gmx_binary']): require(sha(item['path'])==item['sha256'],'GROMACS drift')
    for item in list(source['files'].values())+list(source['topology_sources'].values()):
        require(sha(item['path'])==item['sha256'],'Input drift '+item['path'])
    work=bundle/'outputs'/system
    work.mkdir(parents=True,exist_ok=True)
    import fcntl
    output_lock=(work/'processing.lock').open('a')
    fcntl.flock(output_lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
    require(not (work/'result.json').exists(),'Existing result; refuse overwrite')
    files=source['files']
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    from MDAnalysis.lib.mdamath import triclinic_box
    # The low-level reader keeps offsets in memory, without sidecars beside frozen inputs.
    ref=mda.Universe(files['reference']['path'])
    with XTCFile(files['trajectory']['path'],'r') as reader:
        check_geometry_input(reader.n_atoms,len(reader),len(selection['masses']))
        gro=Path(files['reference']['path']).read_text().splitlines()[2:-1]
        require(len(gro)==reader.n_atoms,'Reference atom count')
        for residue in selection['residues']:
            require(all(gro[i-1][5:10].strip()==residue['resname'] for i in residue['heavy_index1']),'Residue identity drift')
        masses=np.array(selection['masses'])
        ref.add_TopologyAttr('masses',masses)
        ca=np.array(selection['groups']['CA_R1'])-1
        lig=np.array(selection['groups']['Ligand_R1'])-1
        lh=np.array(selection['groups']['Ligand_heavy_R1'])-1
        residues=selection['residues']
        heavy=np.array([i for r in residues for i in r['heavy_index1']])-1
        offsets=np.cumsum([0]+[len(r['heavy_index1']) for r in residues])[:-1]
        pocket=np.array([r['operational_pocket'] for r in residues])
        group_masks=[np.ones(676,dtype=bool),pocket,~pocket]
        hb=selection['hydrogen_bond_candidates']
        ligand_set=set(lig)
        triples=np.array([[d-1,h-1,a-1] for d,h in hb['donor_hydrogen_index1'] for a in hb['acceptors_index1']
                          if ((d-1 in ligand_set)!=(a-1 in ligand_set))],dtype=int).reshape(-1,3)
        require(len(set(map(tuple,triples)))==len(triples),'Duplicate H-bond candidate')
        atom_res={i-1:r for r in residues for i in r['heavy_index1']}
        hb_res=np.array([int(atom_res[d if d not in ligand_set else a]['simulation_resid']) for d,h,a in triples])
        events=np.zeros((5001,len(triples)),dtype=bool)
        distances=np.empty((5001,676))
        counts=np.empty((5001,4,676),dtype=np.uint16)
        group_counts=np.empty((5001,3,4),dtype=np.uint16)
        group_mindist=np.empty((5001,3))
        geometry=np.empty((5001,3))
        times=np.empty(5001)
        reference=ref.atoms.positions.astype(float)/10
        first=None
        previous=None
        max_image_error=0.
        max_jump=0.
        for frame,ts in enumerate(reader):
            require(frame<5001,'Too many frames')
            xyz=finite(ts.x.astype(float)*10)
            box=finite(triclinic_box(*ts.box).astype(float))
            box[:3]*=10
            require(np.all(box[:3]>0),'Invalid box')
            times[frame]=ts.time/1000
            require(abs(times[frame]-frame*.1)<.00002,'Trajectory time grid drift')
            nm=xyz/10
            if first is None:
                first=nm.copy()
                require(np.max(np.abs(first-reference))<=.0011,'Reference not first frame')
            dmat=distance_array(xyz[heavy],xyz[lh],box=box,backend='serial')/10
            finite(dmat)
            by_res=np.minimum.reduceat(dmat,offsets,axis=0)
            distances[frame]=by_res.min(axis=1)
            # Image QC compares global and contact-range minima, not distant periodic images.
            direct=distance_array(xyz[heavy],xyz[lh],backend='serial')/10
            direct_res=np.minimum.reduceat(direct,offsets,axis=0).min(axis=1)
            near=distances[frame]<=.60
            image_error=max(abs(float(dmat.min()-direct.min())),
                            float(np.max(np.abs(distances[frame,near]-direct_res[near]))) if near.any() else 0.)
            require(image_error<=.005,'Reconstructed image mismatch')
            max_image_error=max(max_image_error,image_error)
            for ci,cutoff in enumerate(CUTS): counts[frame,ci]=(by_res<=cutoff).sum(axis=1)
            for gi,mask in enumerate(group_masks):
                minima=by_res[mask].min(axis=0)
                group_mindist[frame,gi]=minima.min()
                group_counts[frame,gi]=[(minima<=c).sum() for c in CUTS]
            events[frame]=hbond_flags(xyz,triples,box)
            rotation,center,target=fit(nm[ca],first[ca])
            transformed=(nm[lh]-center)@rotation+target
            geometry[frame,0]=rmsd(transformed,first[lh])
            rotation_l,center_l,target_l=fit(nm[lh],first[lh])
            geometry[frame,1]=rmsd((nm[lh]-center_l)@rotation_l+target_l,first[lh])
            reference_com=np.average(first[lig],axis=0,weights=masses[lig])
            aligned_com=(np.average(nm[lig],axis=0,weights=masses[lig])-center)@rotation+target
            geometry[frame,2]=np.linalg.norm(aligned_com-reference_com)
            if previous is not None:
                jump=float(np.linalg.norm(aligned_com-previous))
                require(jump<min(box[:3])/20,'COM jump reaches half shortest box length')
                max_jump=max(max_jump,jump)
            previous=aligned_com
            if frame%1000==0: print(system,'frame',frame,flush=True)
        require(frame==5000,'Missing frames')
    finite(geometry)
    historical=series(files['ligand_rmsd']['path'])
    for index,item in enumerate(residues):
        require(item['resname']==gro[selection['groups']['CA_R1'][index]-1][5:10].strip(),'CA/residue ordering')
    np.savez_compressed(work/'contact_series.npz',time_ns=times,minimum_nm=distances,ligand_atom_counts=counts,
                        group_minimum_nm=group_mindist,group_ligand_atom_counts=group_counts)
    np.savez_compressed(work/'hbond_events.npz',time_ns=times,triples_index1=triples+1,
                        packed_events=np.packbits(events,axis=0),event_frames=5001)
    np.savez_compressed(work/'geometry_series.npz',time_ns=times,metrics=geometry,historical_R7_all_atom=historical)
    contact_records=[]
    group_records=[]
    for window,mask in windows(times):
        for ri,r in enumerate(residues):
            summary=describe(distances[mask,ri])
            for ci,cutoff in enumerate(CUTS):
                c=counts[mask,ci,ri]
                contact_records.append(dict(resid=r['simulation_resid'],resname=r['resname'],
                    source_chain=r['source_chain'],source_resid=r['source_resid'],
                    UniProt_P09917_position=r['UniProt_P09917_position'],pocket=r['operational_pocket'],
                    window=window,cutoff_nm=cutoff,occupancy=float(np.mean(c>0)),
                    mean_ligand_atoms=float(c.mean()),**summary))
        for gi,group in enumerate(['protein','pocket','outside_pocket']):
            for ci,cutoff in enumerate(CUTS):
                c=group_counts[mask,gi,ci]
                group_records.append(dict(group=group,window=window,cutoff_nm=cutoff,
                                          occupancy=float(np.mean(c>0)),mean_ligand_atoms=float(c.mean()),
                                          **describe(group_mindist[mask,gi])))
    csv_gz(work/'contacts_residues.csv.gz',list(contact_records[0]),contact_records)
    csv_gz(work/'contacts_groups.csv.gz',list(group_records[0]),group_records)
    metrics=['ligand_heavy_after_CA_fit_nm','ligand_heavy_after_self_fit_nm','ligand_COM_displacement_after_CA_fit_nm','historical_R7_all_atom_nm']
    geom_records=[dict(metric=metric,window=w,**describe(data[mask]))
                  for metric,data in zip(metrics,list(geometry.T)+[historical]) for w,mask in windows(times)]
    csv_gz(work/'geometry.csv.gz',list(geom_records[0]),geom_records)
    hb_records=[]
    hb_aggregate=[]
    pair_indices={}
    for i,(d,h,a) in enumerate(triples):pair_indices.setdefault((d,a),[]).append(i)
    pair_indices={pair:pair_indices[pair] for pair in sorted(pair_indices)}
    for window,mask in windows(times):
        ev=events[mask]
        for i,(d,h,a) in enumerate(triples):
            hb_records.append(dict(kind='DHA',donor_index1=d+1,hydrogen_index1=h+1,acceptor_index1=a+1,
                donor_name=gro[d][10:15].strip(),hydrogen_name=gro[h][10:15].strip(),acceptor_name=gro[a][10:15].strip(),
                protein_resid=hb_res[i],direction='ligand_to_protein' if d in ligand_set else 'protein_to_ligand',
                window=window,n=len(ev),positive_frames=int(ev[:,i].sum()),occupancy=float(ev[:,i].mean())))
        for (d,a),indices in pair_indices.items():
            union=ev[:,indices].any(axis=1)
            i=indices[0]
            hb_records.append(dict(kind='DA_union_H',donor_index1=d+1,hydrogen_index1='',acceptor_index1=a+1,
                donor_name=gro[d][10:15].strip(),hydrogen_name='',acceptor_name=gro[a][10:15].strip(),protein_resid=hb_res[i],
                direction='ligand_to_protein' if d in ligand_set else 'protein_to_ligand',window=window,
                n=len(ev),positive_frames=int(union.sum()),occupancy=float(union.mean())))
        per_frame=ev.sum(axis=1)
        hb_aggregate.append(dict(group='system',resid='',resname='',window=window,candidates=len(triples),
                                observed_candidates=int(ev.any(axis=0).sum()),occupancy=float(np.mean(per_frame>0)),**describe(per_frame)))
        for r in residues:
            ri=np.where(hb_res==int(r['simulation_resid']))[0]
            per_res=ev[:,ri].sum(axis=1)
            hb_aggregate.append(dict(group='residue',resid=r['simulation_resid'],resname=r['resname'],window=window,
                candidates=len(ri),observed_candidates=int(ev[:,ri].any(axis=0).sum()),
                occupancy=float(np.mean(per_res>0)),**describe(per_res)))
    csv_gz(work/'hbonds_pairs.csv.gz',list(hb_records[0]) if hb_records else
           ['kind','donor_index1','hydrogen_index1','acceptor_index1','window','n','positive_frames','occupancy'],hb_records)
    csv_gz(work/'hbonds_aggregate.csv.gz',list(hb_aggregate[0]),hb_aggregate)
    with (bundle/'energy_windows.csv').open(newline='') as stream:
        expected={r['model']:r for r in csv.DictReader(stream) if r['system']==system}
    expected={m:{k:float(v) for k,v in r.items() if k not in ('model','system')} for m,r in expected.items()}
    energy=energy_outputs(work,files,expected)
    from verify_arrays import validate
    saved_array_qa=validate(work,selection)
    require(all(sha(item['path'])==item['sha256'] for item in source['files'].values()),'Input changed during processing')
    output_sha={p.name:sha(p) for p in work.iterdir() if p.is_file() and p.name!='processing.lock'}
    record={'stage':'C','system':system,'status':'PASS','geometry_frames':5001,'energy_frames_per_model':101,
            'residues':676,'windows':8,'hbond_candidates':len(triples),'observed_hbond_triples':int(events.any(axis=0).sum()),
            'max_image_error_nm':max_image_error,'max_aligned_COM_step_nm':max_jump,'energy_checks':energy,
            'saved_array_qa':saved_array_qa,
            'seconds':time.monotonic()-started,'maxrss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'job_id':os.environ.get('SLURM_JOB_ID'),'array_job_id':os.environ.get('SLURM_ARRAY_JOB_ID'),
            'array_task_id':os.environ.get('SLURM_ARRAY_TASK_ID'),
            'software':{'python':platform.python_version(),'numpy':np.__version__,'MDAnalysis':mda.__version__,'scipy':scipy.__version__},
            'source_sha256':{k:v['sha256'] for k,v in files.items()},'bundle_sha256':sha(bundle/'BUNDLE.json'),
            'output_sha256':output_sha,'new_endpoint_calculations':False,'manuscript_edited':False,'stop_before':'Etapa D'}
    temporary=work/'result.tmp'
    temporary.write_text(json.dumps(record,indent=2))
    temporary.replace(work/'result.json')
    print('STAGE_C_PASS',system,flush=True)


if __name__=='__main__':
    main(sys.argv[1],sys.argv[2])
