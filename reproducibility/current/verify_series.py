"""Run with Python 3.10+ inside the extracted Supplementary Data directory."""
from pathlib import Path
import csv
import gzip
import math
from statistics import mean

folder = Path(__file__).resolve().parent / 'interface'
with (folder / 'SUMMARY.csv').open(encoding='utf8') as stream:
    summary = {(r['system'], r['window'], r['metric']): (int(r['n']), float(r['mean']))
               for r in csv.DictReader(stream)}
paths = sorted(folder.glob('*.csv.gz'))
assert len(paths) == 9
checks = 0
for path in paths:
    system = path.name[:-7]
    with gzip.open(path, 'rt') as stream:
        frames = list(csv.DictReader(stream))
    assert len(frames) == 5001
    for i, r in enumerate(frames):
        assert int(r['frame']) == i and abs(float(r['time_ns']) - i/10) < 1e-4
        for cut in ('0p35', '0p4', '0p45'):
            both = all(int(r[d+'_contacts_'+cut]) > 0 for d in ('N', 'C'))
            assert int(r['bridge_'+cut]) == int(both)
    blocks = [frames[i:i+1000] for i in range(0,5000,1000)]
    blocks[-1].append(frames[-1])
    windows = {'full': frames, 'post100': frames[1000:]}
    for i, block in enumerate(blocks,1):
        windows['block'+str(i)] = block
        windows['without_block'+str(i)] = [x for b in blocks if b is not block for x in b]
    for window, part in windows.items():
        for key in frames[0]:
            if key.startswith('bridge_') or key.endswith(('_angle_deg','_rotation_deg')):
                n, m = summary[system,window,key]
                assert n == len(part) and math.isclose(mean(float(x[key]) for x in part),m,abs_tol=1e-8)
                checks += 1
print('Verified:',len(paths)*5001,'frames;',checks,'window means')
