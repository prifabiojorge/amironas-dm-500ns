"""Standard-library integrity, allowlist and private-information checks."""
import re
from common import *

PRIVATE = re.compile(rb'(?i:/home/' + rb'users/|[a-z]:[\\/]Users[\\/]|[a-z]:[\\/]Documents[\\/]|gate\.ifi|coaraci\.ifi)|-----BEGIN [A-Z ]*PRIVATE KEY-----|gh[pousr]_[A-Za-z0-9]{20,}|AKIA[A-Z0-9]{16}')
FORBIDDEN = {'.xtc', '.trr', '.tpr', '.cpt', '.pkl', '.pem', '.key', '.exe', '.dll', '.zip', '.pse'}


def scan_bytes(raw):
    assert PRIVATE.search(raw) is None, 'Private information pattern found'


def main():
    count = verify_manifest()
    manifest = json.loads((ROOT / 'MANIFEST.json').read_text())
    actual = set()
    for path in ROOT.rglob('*'):
        name = path.relative_to(ROOT)
        if any(p in ['.git', 'build', '__pycache__'] for p in name.parts):
            continue
        assert not path.is_symlink(), 'Symlink not allowed'
        if not path.is_file():
            continue
        assert path.suffix not in FORBIDDEN and path.name != '.env', str(name)
        assert path.stat().st_size < 15_000_000, str(name)
        raw = path.read_bytes()
        scan_bytes(raw)
        if path.suffix == '.gz':
            scan_bytes(gzip.decompress(raw))
        actual.add(name.as_posix())
    assert actual == set(manifest) | {'MANIFEST.json'}, 'Unexpected or missing package file'
    assert sum(v['bytes'] for v in manifest.values()) < 100_000_000
    assert len(MOLECULES) == len({m['system'] for m in MOLECULES}) == 9
    assert len(read_csv(DATA / 'structural/structural_timeseries.csv.gz')) == 45009
    assert len(read_csv(DATA / 'structural/rmsf_per_residue.csv')) == 6084
    assert len(read_csv(DATA / 'decomposition/all_residue_summary.csv.gz')) == 12186
    assert len(read_csv(DATA / 'decomposition/pocket_decomposition.csv.gz')) == 162
    assert len(read_csv(DATA / 'decomposition/pocket_decomposition_frames.csv.gz')) == 16362
    for path in (ROOT / 'scripts').glob('*.py'):
        compile(path.read_text(encoding='utf-8'), path.name, 'exec')
    print(json.dumps(dict(status='PASS_PACKAGE_INTEGRITY_AND_PRIVACY', files=count,
                         trajectories_included=False, private_patterns_found=False)))


if __name__ == '__main__':
    main()
