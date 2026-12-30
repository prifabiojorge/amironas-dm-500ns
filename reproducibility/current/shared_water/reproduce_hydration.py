"""Offline geometry check, standard library only. Run inside shared_water."""
from pathlib import Path
import json,zlib,csv,math,itertools,collections
d=Path(__file__).resolve().parent
def angle(x,D,H,A):
 u=[a-b for a,b in zip(x[D],x[H])];v=[a-b for a,b in zip(x[A],x[H])]
 return math.degrees(math.acos(max(-1,min(1,sum(a*b for a,b in zip(u,v))/(math.hypot(*u)*math.hypot(*v))))))
assert angle({0:[0,0,0],1:[1,0,0],2:[2,0,0]},0,1,2)==180
events=collections.defaultdict(set)
for i,(ws,xyz,box) in enumerate(json.loads(zlib.decompress((d/'local.z').read_bytes()))):
 for j,w in enumerate(ws):
  ids=[10883,10884,2322,2323,2723,2724,w,w+1,w+2]
  x=dict(zip(ids,xyz[:6]+xyz[6+j*3:9+j*3]))
  arms=[[(w,w+1,10883),(w,w+2,10883),(10883,10884,w)],
        [(w,w+1,2723),(w,w+2,2723),(w,w+1,2724),(w,w+2,2724)],
        [(w,w+1,2322),(w,w+2,2322),(2322,2323,w)]]
  metrics=[[(D,H,A,math.dist(x[D],x[A])/10,angle(x,D,H,A)) for D,H,A in group] for group in arms]
  for cut,deg in itertools.product([.33,.35,.37],[140,150,160]):
   if all(any(q[3]<=cut and q[4]>=deg for q in group) for group in metrics):events[cut,deg].add((i,w))
with (d/'grid.csv').open() as f:
 for row in csv.DictReader(f):
  ev=events[float(row['nm']),int(row['deg'])]
  assert len({i for i,w in ev})==int(row['frames'])
with (d/'confirmed.csv').open() as f:expected={(int(x['frame']),int(x['OW0'])) for x in csv.DictReader(f)}
assert events[.35,150]==expected and len(expected)==208
assert [sum(j*1000<=i<(j+1)*1000+(j==4) for i,w in expected) for j in range(5)]==[0,0,0,135,73]
print('Geometry grid, nominal identities and block counts reproduced.')

