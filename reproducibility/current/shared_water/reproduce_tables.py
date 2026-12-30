from pathlib import Path
import csv,json,collections
d=Path(__file__).resolve().parent;o=d/'rebuilt';o.mkdir(exist_ok=True)
def read(n):
 with (d/n).open(encoding='utf8') as f:return list(csv.DictReader(f))
def save(n,head,rows):
 with (o/n).open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head);w.writerows(rows)
events=read('events.csv');counts=collections.defaultdict(set)
for x in events:counts[float(x['nm']),int(x['deg'])].add(int(x['frame']))
save('Table_S26.csv',['nm','deg','frames'],[[a,b,len(v)] for (a,b),v in sorted(counts.items())])
v=json.loads((d/'R53_geometry.json').read_text())
rows=[]
for k,x in sorted(v.items()):
 frames={int(i) for i,w in x['hits']};opp={i for i,ds in enumerate(x['distances_nm']) if max(ds)<=.7}
 assert frames<=opp
 rows.append([k,5001,len(frames),len(opp),100*len(frames)/len(opp) if opp else ''])
save('Table_S27.csv',['id','n','shared','opportunity','conditional_pct'],rows)
hit={int(x['frame']) for x in read('confirmed.csv')}
save('blocks.csv',['block','n','shared'],[[j+1,1000+(j==4),sum(j*1000<=i<(j+1)*1000+(j==4) for i in hit)] for j in range(5)])
save('energy_coverage.csv',['ns','shared'],[[i,int(i*10 in hit)] for i in range(0,501,5)])
assert sum(i*10 in hit for i in range(0,501,5))==7
assert len(hit)==208
print('Tables S26/S27, five blocks and exact-time energy coverage rebuilt.')

