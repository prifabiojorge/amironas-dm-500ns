"""Package-relative paths; no connection, credentials or trajectory downloads."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
BUILD = ROOT / 'build'
FIG = BUILD / 'figures'
FIG.mkdir(parents=True, exist_ok=True)
MOLECULES = json.loads((DATA / 'molecules.json').read_text(encoding='utf-8'))


def read_csv(path):
    opener = gzip.open if path.name.endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def verify_manifest():
    manifest = json.loads((ROOT / 'MANIFEST.json').read_text())
    for name, expected in manifest.items():
        path = ROOT / name
        assert path.resolve().is_relative_to(ROOT.resolve()), name
        assert path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected['sha256'], name
    return len(manifest)
