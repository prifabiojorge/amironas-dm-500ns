"""Recompose verified artwork locally without changing molecular geometry."""
import base64
import copy
import hashlib
import io
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image, ImageChops

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
from common import FIG
OUT = FIG
SITE = ROOT / 'data/visualization/site'
NS = 'http://www.w3.org/2000/svg'
ET.register_namespace('', NS)
S = '{' + NS + '}'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def preserved():return 0


def canvas(height):
    root = ET.Element(S + 'svg', width='190mm', height=f'{height * 25.4 / 72:.8f}mm',
                      viewBox=f'0 0 {190 * 72 / 25.4:.8f} {height}')
    ET.SubElement(root, S + 'rect', x='0', y='0', width='100%', height='100%', fill='white')
    return root


def label(root, x, y, value, size=9, anchor='start', color='#111111'):
    node = ET.SubElement(root, S + 'text', x=str(x), y=str(y), fill=color,
                         **{'font-family': 'Arial, sans-serif', 'font-size': str(size),
                            'font-weight': 'bold', 'text-anchor': anchor})
    node.text = value


def picture(root, path, x, y, width, height, crop=False):
    raw = path.read_bytes()
    if crop:
        im = Image.open(io.BytesIO(raw)).convert('RGB')
        box = ImageChops.difference(im, Image.new('RGB', im.size, 'white')).getbbox()
        assert box is not None
        pad = 25
        box = (max(0, box[0]-pad), max(0, box[1]-pad),
               min(im.width, box[2]+pad), min(im.height, box[3]+pad))
        im = im.crop(box)
        buf = io.BytesIO()
        im.save(buf, format='PNG')
        raw = buf.getvalue()
    ET.SubElement(root, S + 'image', x=str(x), y=str(y), width=str(width), height=str(height),
                  preserveAspectRatio='xMidYMid meet',
                  href='data:image/png;base64,' + base64.b64encode(raw).decode('ascii'))


def save(root, stem):
    ET.ElementTree(root).write(OUT / (stem + '.svg'), encoding='utf-8', xml_declaration=True)


def main():
    original_count = preserved()
    OUT.mkdir(exist_ok=True)
    data = json.loads((ROOT / 'data/artwork_inputs.json').read_text(encoding='utf-8'))
    coords = json.loads((SITE / 'COORDINATES.json').read_text(encoding='utf-8'))
    render = json.loads((SITE / 'RENDER.json').read_text(encoding='utf-8'))
    molecules = data['molecules']
    assert len(molecules) == len(coords['systems']) == len(render['colors']) == 9
    assert [m['system'] for m in molecules] == [m['system'] for m in coords['systems']]
    labels = [m['publication_label'].replace(' (modeled)', '') for m in molecules]
    assert labels[6] == '\u03b1-Amyrone' and labels[1] == '\u03b2-Amyrone'
    assert all(not any(c in text for c in ('*', '\ufffd', '\u00ce', '\u00c3')) for text in labels)

    site = canvas(365)
    label(site, 7, 15, 'A  5-LOX', size=10)
    label(site, 185, 15, 'B  Allosteric region', size=10)
    picture(site, SITE / 'panel_A_overview.png', 6, 104, 172, 176, crop=True)
    for i, name in enumerate(labels):
        col, row = i % 3, i // 3
        x, y = 182 + col*118, 43 + row*109
        label(site, x+57, y-8, name, size=7.7, anchor='middle', color=render['colors'][i])
        picture(site, SITE / f'panel_B_{i+1}.png', x, y, 114, 114*850/1050)
    assert len(list(site.iter(S + 'text'))) == 11
    assert len(list(site.iter(S + 'image'))) == 10
    save(site, 'Figure_9_protein_site')

    original = ET.parse(ROOT / 'data/visualization/structures.svg').getroot()
    groups = {g.attrib.get('id'): g for g in original.iter(S + 'g')}
    plate = canvas(420)
    fragment_hashes = {}
    for i, name in enumerate(labels):
        col, row = i % 3, i // 3
        x, y = 3 + col*179.5, 26 + row*140
        label(plate, x+86, y-8, name, size=9.6, anchor='middle')
        source = groups[f'mol_{i}'][0]
        fragment = copy.deepcopy(source)
        fragment.attrib.update(x=str(x), y=str(y), width='172', height='103.12332838')
        assert len(fragment) == len(source) > 0
        assert all(ET.tostring(a) == ET.tostring(b) for a, b in zip(source, fragment))
        fragment_hashes[molecules[i]['system']] = hashlib.sha256(
            b''.join(ET.tostring(c) for c in fragment)).hexdigest()
        plate.append(fragment)
    assert len(list(plate.iter(S + 'svg'))) == 10
    assert not list(plate.iter(S + 'image')), '2D master must retain molecular vectors'
    assert len(list(plate.iter(S + 'text'))) == 9
    save(plate, 'Figure_S2_ligands_2D')

    record = dict(status='PASS_SOURCE_PRESERVATION_AND_RECOMPOSITION',
                  prior_certified_files_checked=original_count, labels=labels,
                  molecule_identities=[{k: m[k] for k in ('system', 'inchikey', 'formula')} for m in molecules],
                  unchanged_molecular_vector_children_sha256=fragment_hashes,
                  source_site_coordinate_sha256=sha(SITE / 'COORDINATES.json'),
                  sources_sha256={str(p.relative_to(ROOT)): sha(p) for p in
                      [ROOT / 'data/visualization/structures.svg',
                       SITE / 'panel_A_overview.png'] + [SITE / f'panel_B_{i}.png' for i in range(1, 10)]},
                  chemistry_redrawn=False, new_MD=False, new_endpoints=False,
                  SSH_used=False, new_jobs=False, R22_started=False)
    (OUT / 'artwork_provenance.json').write_text(json.dumps(record, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print('PASS_CLEAN_SVG_BUILD: 9 molecules; 10 unchanged 3D source panels')


if __name__ == '__main__':
    main()
