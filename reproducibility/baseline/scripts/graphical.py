"""Visual narrative: nine structures, protein/pocket motion, two color orders."""
import copy
import hashlib
import json
import math
import re
import runpy
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
from common import FIG
OUT = FIG
helpers = runpy.run_path(str(ROOT/'scripts/artwork.py'))
picture,sha,preserved,S = (helpers[k] for k in ('picture','sha','preserved','S'))
COLORS = ['#0072B2','#D55E00','#009E73','#CC79A7','#785EF0','#E69F00','#A45159','#168AAD','#5D737E']
INK,GRAY = '#20383B','#9BAEB3'


def text(root,x,y,value,size=38,color=INK,anchor='middle'):
    el=ET.SubElement(root,S+'text',x=str(x),y=str(y),fill=color,
                      **{'font-family':'Arial, sans-serif','font-size':str(size),
                         'font-weight':'bold','text-anchor':anchor})
    el.text=value
    return el


def line(root,x1,y1,x2,y2,width=3,color=GRAY):
    ET.SubElement(root,S+'line',x1=str(x1),y1=str(y1),x2=str(x2),y2=str(y2),
                  stroke=color,**{'stroke-width':str(width),'stroke-linecap':'round'})


def arrow(root,x1,y1,x2,y2,width=5):
    line(root,x1,y1,x2,y2,width)
    ux,uy=x2-x1,y2-y1
    length=math.hypot(ux,uy)
    ux,uy=ux/length,uy/length
    points=[(x2,y2),(x2-18*ux+9*uy,y2-18*uy-9*ux),(x2-18*ux-9*uy,y2-18*uy+9*ux)]
    ET.SubElement(root,S+'polygon',points=' '.join(f'{x},{y}' for x,y in points),fill=GRAY)


def badge(root,x,y,identity,radius=25):
    color=COLORS[identity-1]
    el=ET.SubElement(root,S+'g',**{'data-ligand-id':str(identity)})
    ET.SubElement(el,S+'circle',cx=str(x),cy=str(y),r=str(radius),fill=color)
    rgb=[int(color[i:i+2],16)/255 for i in (1,3,5)]
    linear=[c/12.92 if c<=.04045 else ((c+.055)/1.055)**2.4 for c in rgb]
    lum=sum(a*b for a,b in zip(linear,(.2126,.7152,.0722)))
    fg='#FFFFFF' if lum<.179 else '#111111'
    contrast=(1.05/(lum+.05)) if fg=='#FFFFFF' else ((lum+.05)/.05)
    assert contrast>=4.5
    text(el,x,y+11,str(identity),32,fg)


def main():
    checked=preserved()
    collection=json.loads((ROOT/'data/visualization/collection.json').read_text(encoding='utf-8'))
    panel=ROOT/collection['local_output']
    pocket=panel/'pocket_motion.png'
    render=json.loads((panel/'POCKET_RENDER.json').read_text(encoding='utf-8'))
    assert sha(pocket)==collection['outputs']['pocket_motion.png']['sha256']
    assert render['status']=='PASS_ARCHIVED_COORDINATE_POCKET_RENDER'
    assert [r['id'] for r in render['selected']]==[1,4,6]
    data=json.loads((ROOT/'data/artwork_inputs.json').read_text(encoding='utf-8'))
    systems=data['summary']['systems']
    molecules=data['molecules']
    assert len(systems)==len(molecules)==9
    orders={m:[int(s['system'].split('-')[0]) for s in sorted(systems,key=lambda s:s['energy'][m]['TOTAL'])]
            for m in ('gb','pb')}
    assert orders['gb'][0]==3 and orders['pb'][0]==1
    original=ET.parse(ROOT/'data/visualization/structures.svg').getroot()
    groups={g.attrib.get('id'):g for g in original.iter(S+'g')}

    root=ET.Element(S+'svg',width='130mm',height='52mm',viewBox='0 0 2000 800',version='1.1')
    ET.SubElement(root,S+'title').text='Same pocket. Different behavior.'
    ET.SubElement(root,S+'desc').text=(
        'Nine color-coded verified ligand structures lead to the actual 5-LOX protein and a magnified pocket. '
        'Saturated sticks depict archived 500 ns poses for ligands 1, 4 and 6; a thin pale pose marks lupeol at 0 ns. '
        'Dashed paths connect six centers of mass per ligand sampled every 100 ns. GB and PB list all nine identities in ascending endpoint-score order. '
        'Molecule numbers are identity keys, not activities or rank numbers.')
    ET.SubElement(root,S+'rect',x='0',y='0',width='2000',height='800',fill='white')
    text(root,1000,73,'Same pocket. Different behavior.',58)

    depictions=[]
    for i,row in enumerate(molecules):
        col,gridrow=i%3,i//3
        x,y=18+col*150,165+gridrow*185
        fragment=copy.deepcopy(groups[f'mol_{i}'][0])
        fragment.attrib.update(x=str(x),y=str(y),width='143',height='85.73774146')
        fragment.set('data-ligand-id',str(i+1))
        source_paths=[(e.attrib.get('class'),e.attrib.get('d')) for e in groups[f'mol_{i}'][0].iter(S+'path')]
        for path in fragment.iter(S+'path'):
            style=path.attrib.get('style','')
            style=style.replace('#000000',COLORS[i]).replace('#FF0000',COLORS[i]).replace('#ff0000',COLORS[i])
            style=re.sub(r'stroke-width:([\d.]+)px',lambda m:f'stroke-width:{float(m[1])*1.8:.3f}px',style)
            path.set('style',style)
        actual_paths=[(e.attrib.get('class'),e.attrib.get('d')) for e in fragment.iter(S+'path')]
        assert actual_paths==source_paths
        root.append(fragment)
        badge(root,x+71.5,y+128,i+1,23)
        depictions.append(dict(id=i+1,system=row['system'],label=row['publication_label'].replace(' (modeled)',''),
                               inchikey=row['inchikey'],color=COLORS[i],
                               geometry_sha256=hashlib.sha256(json.dumps(source_paths).encode()).hexdigest()))
    arrow(root,470,405,500,405,5)

    overview=ROOT/'data/visualization/site/panel_A_overview.png'
    picture(root,overview,510,182,540,517,crop=True)
    text(root,770,753,'5-LOX',38)
    # The source PyMOL orthographic view places the pocket at the image center.
    ET.SubElement(root,S+'circle',cx='791',cy='438',r='77',fill='none',stroke='#49766F',**{'stroke-width':'3'})
    line(root,859,401,1112,298,2.5,'#B7C7C6')
    line(root,859,475,1112,534,2.5,'#B7C7C6')

    definitions=ET.SubElement(root,S+'defs')
    clip=ET.SubElement(definitions,S+'clipPath',id='pocket_clip')
    ET.SubElement(clip,S+'circle',cx='1310',cy='416',r='232')
    zoom=ET.SubElement(root,S+'g',**{'clip-path':'url(#pocket_clip)'})
    picture(zoom,pocket,1078,184,464,464)
    ET.SubElement(root,S+'circle',cx='1310',cy='416',r='232',fill='none',stroke='#7E9D97',**{'stroke-width':'3'})
    for identity in (1,4,6):
        badge(root,1260+(identity==4)*50+(identity==6)*100,668,identity,18)
    # Style key only, not an invented molecular trajectory.
    ET.SubElement(root,S+'circle',cx='1140',cy='715',r='9',fill='white',stroke=GRAY,**{'stroke-width':'3'})
    arrow(root,1155,715,1442,715,3)
    ET.SubElement(root,S+'circle',cx='1458',cy='715',r='9',fill='#49766F')
    text(root,1140,765,'0',33)
    text(root,1458,765,'500 ns',33)
    arrow(root,1566,416,1627,416,5)

    for model,x in [('gb',1705),('pb',1880)]:
        text(root,x,151,model.upper(),45)
        column=ET.SubElement(root,S+'g',id=model+'_order',**{'data-order':','.join(map(str,orders[model]))})
        for rank,identity in enumerate(orders[model]):
            badge(column,x,208+rank*59,identity,25)

    OUT.mkdir(exist_ok=True)
    ET.ElementTree(root).write(OUT/'Graphical_Abstract_v3.svg',encoding='utf-8',xml_declaration=True)
    record=dict(status='PASS_MINIMAL_TEXT_VISUAL_COMPOSITION',previous_certified_files_checked=checked,
                molecules=depictions,orders_ascending_mean_score=orders,
                magnified_ligand_ids=[1,4,6],molecular_panel_job=render['job'],
                visible_non_numeric_labels=['Same pocket. Different behavior.','5-LOX','500 ns','GB','PB'],
                size_mm=[130,52],aspect_ratio=2.5,
                exact_2D_path_geometry_preserved=True,display_color_and_line_width_changed=True,
                source_sha256={str(p.relative_to(ROOT)):sha(p) for p in [
                    ROOT/'data/artwork_inputs.json',
                    ROOT/'data/visualization/structures.svg',overview,pocket,
                    panel/'POCKET_RENDER.json']},
                generative_image_model_used=False,new_MD=False,new_endpoints=False,R22_started=False)
    (OUT/'graphical_provenance.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('PASS_MINIMAL_TEXT_VISUAL_COMPOSITION')


if __name__=='__main__':
    main()
