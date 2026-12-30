"""Validate complete single-residue GB/PB outputs against the archived endpoint grid."""
import csv
import gzip
import hashlib
import io
import json
import math
import statistics
from pathlib import Path

TERMS = ['Internal','van der Waals','Electrostatic','Polar Solvation','Non-Polar Solv.','TOTAL']


def finite(values):
    assert all(math.isfinite(v) for v in values), 'Nonfinite energy'
    return values


def endpoint(path):
    # The section grammar is the same as the certified R6/R20C endpoint reader.
    tables = {}
    model = section = header = None
    for row in csv.reader(io.StringIO(path.read_text(encoding='utf-8-sig'))):
        if not row or not any(row):continue
        label = row[0].strip()
        if label in ('GENERALIZED BORN:','POISSON BOLTZMANN:'):
            model = 'gb' if label.startswith('GENERALIZED') else 'pb'
            section = header = None
        elif len(row)==1:
            section=label;header=None
        elif label=='Frame #':
            header=row
            assert (model,section) not in tables,'Duplicate endpoint section'
            tables[model,section]={}
        elif header:
            assert len(row)==len(header),'Endpoint column mismatch'
            frame=int(row[0])
            assert frame not in tables[model,section]
            values=finite(list(map(float,row[1:])))
            tables[model,section][frame]=dict(zip(header[1:],values))
    result={}
    for model in ('gb','pb'):
        sections=[]
        for prefix in ('complex','receptor','ligand'):
            matches=[v for (m,s),v in tables.items() if m==model and s.lower().startswith(prefix)]
            assert len(matches)==1,(model,prefix)
            sections.append(matches[0])
        frames=sorted(sections[0])
        assert all(sorted(s)==frames for s in sections)
        result[model]={f:{k:sections[0][f][k]-sections[1][f][k]-sections[2][f][k] for k in sections[0][f]} for f in frames}
    return result


def decomposition(path):
    model=section=None
    tables={}
    for row in csv.reader(io.StringIO(path.read_text(encoding='utf-8-sig'))):
        if not row or not any(row):continue
        label=row[0].strip()
        if 'Generalized Born Decomposition' in label:model='gb';section=None
        elif 'Poisson Boltzmann Decomposition' in label:model='pb';section=None
        elif label in ('DELTAS:','Delta (Complex - Receptor - Ligand):'):section='delta'
        elif label=='Frame #':
            assert row[1:]==['Residue']+TERMS,row
        elif model and section=='delta' and label.lstrip('-').isdigit():
            assert len(row)==8,row
            key=(int(row[0]),row[1])
            table=tables.setdefault(model,{})
            assert key not in table,'Duplicate frame-residue'
            table[key]=finite(list(map(float,row[2:])))
    assert set(tables)=={'gb','pb'},'Missing decomposition model'
    return tables


def residue_key(label):
    fields=label.split(':')
    assert fields[0] in ('R','L') and len(fields)>=4,label
    return fields[0],fields[-2],int(fields[-1])


def summary_decomposition(path):
    model=section=None
    result={}
    for row in csv.reader(io.StringIO(path.read_text(encoding='utf-8-sig'))):
        if not row:continue
        label=row[0].strip()
        if 'Energy Decomposition Analysis' in label:
            model='gb' if 'Generalized Born' in label else 'pb';section=None
        elif label=='DELTAS:':section='delta'
        elif model and section=='delta' and label.startswith(('R:','L:')):
            assert len(row)==19,(label,len(row))
            values=finite([float(row[1+3*i]) for i in range(6)])
            assert label not in result.setdefault(model,{})
            result[model][label]=values
    assert set(result)=={'gb','pb'}
    return result


def validate_result(out, prior, evidence, mode):
    text = (out / 'DECOMP.dat').read_text()
    assert 'Generalized Born' in text and 'Poisson Boltzmann' in text
    assert 'idecomp = 2' in text
    expected_frames = 3 if mode == 'pilot' else 101
    report = (out / 'FINAL.dat').read_text()
    assert 'Calculations performed using ' + str(expected_frames) + ' complex frames' in report
    expected=list(range(1,5002,2500 if mode=='pilot' else 50))
    old,new=endpoint(prior),endpoint(out/'FRAME.csv')
    frame_data=decomposition(out/'DECOMP_FRAME.csv')
    summary=summary_decomposition(out/'DECOMP.dat')
    reference=Path(evidence['files']['reference']['path'])
    assert hashlib.sha256(reference.read_bytes()).hexdigest()==evidence['files']['reference']['sha256']
    lines=reference.read_text().splitlines()
    residues={int(line[:5]):line[5:10].strip() for line in lines[2:-1] if line[10:15].strip()=='CA'}
    assert len(residues)==676
    aliases={'HID':'HIS','HIE':'HIS','HIP':'HIS','CYX':'CYS','CYM':'CYS','LYN':'LYS','ASH':'ASP','GLH':'GLU'}
    checks={}
    detailed=[]
    for model in ('gb','pb'):
        assert sorted(new[model])==expected
        table=frame_data[model]
        assert sorted({f for f,r in table})==expected
        labels=[r for f,r in table if f==expected[0]]
        assert len(labels)==len(set(labels))==677,'Expected all 676 residues and ligand'
        assert sum(residue_key(r)[0]=='R' for r in labels)==676
        assert sum(residue_key(r)[0]=='L' for r in labels)==1
        mapped={residue_key(r)[2]:residue_key(r)[1] for r in labels if residue_key(r)[0]=='R'}
        assert set(mapped)==set(residues),'Residue numbering mismatch'
        assert all(aliases.get(mapped[n],mapped[n])==aliases.get(residues[n],residues[n]) for n in residues),'Residue identity mismatch'
        assert set(summary[model])==set(labels)
        for f in expected:assert {r for frame,r in table if frame==f}==set(labels)
        for label in labels:
            for i in range(6):
                assert abs(statistics.mean(table[f,label][i] for f in expected)-summary[model][label][i])<=.0051
        mm_error=polar_error=0.
        nonpolar_differences=[]
        for f in expected:
            a,b=old[model][f],new[model][f]
            mm_error=max(mm_error,abs(a['GGAS']-b['GGAS']))
            pol='EGB' if model=='gb' else 'EPB'
            polar_error=max(polar_error,abs(a[pol]-b[pol]))
            nonpolar_differences.append(b['GSOLV']-b[pol]-(a['GSOLV']-a[pol]))
        assert mm_error<=.10 and polar_error<=.10,(model,mm_error,polar_error)
        closure={}
        targets={0:lambda v:v['BOND']+v['ANGLE']+v['DIHED'],
                 1:lambda v:v['VDWAALS']+v['1-4 VDW'],
                 2:lambda v:v['EEL']+v['1-4 EEL'],
                 3:lambda v:v['EGB' if model=='gb' else 'EPB']}
        for i,fn in targets.items():
            summed=sum(values[i] for values in summary[model].values())
            target=statistics.mean(fn(new[model][f]) for f in expected)
            closure[TERMS[i]]=abs(summed-target)
        assert max(closure.values())<=.12,closure
        # PB nonpolar partition is not assumed to exist merely because a column is printed.
        np_sum=sum(v[4] for v in summary[model].values())
        np_global=statistics.mean(v['GSOLV']-v['EGB' if model=='gb' else 'EPB'] for v in new[model].values())
        np_resolved=abs(np_sum-np_global)<=.12
        checks[model]=dict(residues=677,gas_vs_archived_max_abs=mm_error,polar_vs_archived_max_abs=polar_error,
                           mean_nonpolar_shift_vs_archived=statistics.mean(nonpolar_differences),
                           component_sum_errors=closure,nonpolar_sum=np_sum,nonpolar_global=np_global,
                           nonpolar_resolved=np_resolved)
        for label,values in summary[model].items():
            side,resname,resid=residue_key(label)
            detailed.append([evidence['system'],model,side,resid,resname]+values+[np_resolved])
    with gzip.open(out/'decomposition_summary.csv.gz','wt',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['system','model','side','simulation_resid','resname']+TERMS+['nonpolar_resolved']);writer.writerows(detailed)
    with gzip.open(out/'decomposition_frames.csv.gz','wt',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['system','model','time_ns','side','simulation_resid','resname']+TERMS)
        for model,table in frame_data.items():
            for (frame,label),values in table.items():
                side,resname,resid=residue_key(label)
                writer.writerow([evidence['system'],model,(frame-1)/10,side,resid,resname]+values)
    return dict(status='PASS_DECOMPOSITION',frames=expected_frames,decomposition_scheme=2,checks=checks)
