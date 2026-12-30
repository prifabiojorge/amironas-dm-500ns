"""Run with Python 3 from the extracted data archive; no dependencies."""
from pathlib import Path
import csv
from statistics import mean
root=Path(__file__).resolve().parent/'retrospective'
def read(path):
    with (root/path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def one(data,**keys):
    x,=[r for r in data if all(r[k]==v for k,v in keys.items())]
    return x
def check(x,y,tol=1e-7):
    if abs(x-y)>tol or not abs(x-y)<=tol:
        raise ValueError((x,y))
a=read('markers/contrastes.csv')
c=read('markers/cruzamento.csv')
j=read('hydration/joint.csv')
p=read('hydration/partners.csv')
s=read('energy/series.csv')
overview=read('overview/integracao.csv')
for pair,ids in [('beta','32'),('alpha','17')]:
    for i in range(6):
        window=f'B{i}' if i else 'full'
        entry=one(overview,pair=pair,window=window)
        angle=one(a,pair=pair,axis='main',window=window)
        for k in ['O','EA']:
            check(float(entry['delta'+k+'_deg']),float(angle[k+'_alcohol_minus_ketone']),0.000501)
        for model in ['GB','PB']:
            def score(lig):
                values=[float(r[model]) for r in s if r['system'].startswith(lig+'-') and (not i or min(5,int(float(r['ns'])//100)+1)==i)]
                check(len(values),int(entry['n_energy']))
                return mean(values)
            check(score(ids[0])-score(ids[1]),float(entry[model]),0.000501)
        if pair=='beta':
            for lig in ids:
                joint=one(j,id=lig,window=f'block{i}' if i else 'full')
                row=one(c,id=lig,axis='main',window=window)
                for k,f in [('contact_pct','simultaneous35'),('contact_direct_pct','intersection'),('direct_pct','direct')]:
                    check(float(row[k]),100*int(joint[f])/int(joint['n']))
for i,counts in [(3,(227,2)),(4,(0,290)),(5,(16,287))]:
    for res,n in zip(['VAL110','ASP166'],counts):
        event=one(p,id='3',window='block'+str(i),residue=res,kind='bridge',direction='all')
        check(int(event['frames']),n)
        check(float(event['pct']),100*n/(1000+(i==5)))
print('Retrospective summaries verified')

