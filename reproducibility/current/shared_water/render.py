from pathlib import Path
import csv, json, math
from xml.sax.saxutils import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image
import pypdfium2 as pdf
D=Path(__file__).resolve().parent
# Arial is the accepted-artwork font; Liberation Sans is a
# metric-compatible fallback when Arial is unavailable.
import os
_FONT_DIRS=['/usr/share/fonts/truetype/liberation','/usr/share/fonts/truetype/dejavu']
def _font_file(names):
    for name in names:
        for cand in [name]+[os.path.join(d,name) for d in _FONT_DIRS]:
            if os.path.exists(cand):
                return cand
    return names[0]
FONT_USED={}
for f,names in [('Regular',['arial.ttf','LiberationSans-Regular.ttf','DejaVuSans.ttf']),
                ('Bold',['arialbd.ttf','LiberationSans-Bold.ttf','DejaVuSans-Bold.ttf'])]:
    chosen=_font_file(names)
    FONT_USED[f]=chosen
    pm.registerFont(TTFont(f,chosen))
print('render.py fonts:',FONT_USED)
a=json.loads((D/'R56_snapshots.json').read_text())['snapshots']
with (D/'R52_series.csv').open() as f: rows=list(csv.DictReader(f))
hits=[int(x['frame']) for x in rows if int(x['shared'])]
assert len(rows)==5001 and len(hits)==208 and [x['frame'] for x in a]==[843,3114]
blocks=[rows[1000*i:1000*(i+1) if i<4 else None] for i in range(5)]
counts=[[sum(int(x[k]) for x in b) for b in blocks] for k in ('VAL110','ASP166','shared')]
assert counts[-1]==[0,0,0,135,73]
ink='#142D3E'; gray='#516573'; pale='#D7E1E6'; green='#007967'; blue='#135FC1'; red='#CA362B'; gold='#A54B08'
def start(name,h,mm):
    global c,H,W,S,svg,path
    W,H=1000,h
    path=D/name
    S=mm/25.4*72/W
    c=Canvas(str(path.with_suffix('.pdf')),pagesize=(W*S,H*S),invariant=1)
    c.setTitle('Water bridges between beta-amyrin and 5-LOX')
    c.scale(S,S);c.setLineCap(1)
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{mm}mm" height="{mm*h/W}mm"><rect width="100%" height="100%" fill="white"/>']
def line(x,y,u,v,col,w=2):
    c.setStrokeColor(col);c.setLineWidth(w);c.line(x,H-y,u,H-v)
    svg.append(f'<path d="M{x:.4f} {y:.4f} L{u:.4f} {v:.4f}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linecap="round"/>')
def dot(x,y,r,col):
    c.setFillColor(col);c.circle(x,H-y,r,fill=1,stroke=0)
    svg.append(f'<circle cx="{x:.4f}" cy="{y:.4f}" r="{r}" fill="{col}"/>')
def text(x,y,t,n=22,col=ink,b=True,center=False):
    f='Bold' if b else 'Regular'
    w=pm.stringWidth(t,f,n)
    if center:x-=w/2
    assert x>=0 and x+w<=W and n<=y<H,(x,y,t,w)
    c.setFillColor(col);c.setFont(f,n);c.drawString(x,H-y,t)
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial" font-weight="{700 if b else 400}" font-size="{n}" fill="{col}">{escape(t)}</text>')
def finish():
    c.showPage();c.save()
    path.with_suffix('.svg').write_text('\n'.join(svg+['</svg>']),encoding='utf8',newline='\n')
    doc=pdf.PdfDocument(str(path.with_suffix('.pdf')))
    im=doc[0].render(scale=600/72).to_pil().convert('RGB')
    im.save(path.with_suffix('.png'),dpi=(600,600))
    im.resize((W,H),Image.Resampling.LANCZOS).save(D/(path.stem+'_preview.png'))
def molecular(i,x,y,scale,ga=False):
    s=a[i]; water=s['water']
    atoms={v[0]:v for v in s['atoms'] if v[3]=='LIG' or v[2] in ([110] if i==0 else [142,166]) or v[0]==water}
    atoms={k:v for k,v in atoms.items() if not v[1].startswith('H') and v[1]!='N' and (v[3] not in ['TYR','ASP'] or v[1] not in ['N','C','O'])}
    # Common orthonormal projection, translated to the bridging water in each frame.
    def pos(k):
        u,v,w=[atoms[k][j]-atoms[water][j] for j in (4,5,6)]
        return x+scale*(u-.32*w)/math.hypot(1,.32),y-scale*(v-.04*w-.0128*u)/math.sqrt(1+.04**2+.0128**2)
    bonds=[]
    for k,p in atoms.items():
        for l,q in atoms.items():
            if k<l and p[2:4]==q[2:4] and .9<math.dist(p[4:],q[4:])<1.85:
                bonds.append((k,l))
    assert sum(atoms[k][3]=='LIG' for k,l in bonds)==35
    for d,h,t,nm,deg in s['legs']:
        assert abs(math.dist(atoms[d][4:],atoms[t][4:])/10-nm)<.0001 and deg>=150 and nm<=.35
        u,v=pos(t if d==water else d)
        for j in (.32,.51,.70):
            line(x+j*(u-x),y+j*(v-y),x+(j+.07)*(u-x),y+(j+.07)*(v-y),blue,3.3)
    for k,l in sorted(bonds,key=lambda pair:sum(atoms[z][6] for z in pair)):
        line(*pos(k),*pos(l),'white',8)
        line(*pos(k),*pos(l),green if atoms[k][3]=='LIG' else gray,5)
    for k,v in atoms.items():
        if k==water:continue
        col=green if v[3]=='LIG' else gray
        if v[1][0]=='O':col=red
        if v[1]=='N':col='#5155A5'
        dot(*pos(k),7 if col==red else 3.8,col)
    dot(x,y,13,blue);dot(x,y,8,'white');dot(x,y,5,blue)
    xx=x+22 if i==0 else x-60
    yy=y+6 if i==0 else y-44
    text(xx,yy,'H',22,blue);text(xx+16,yy+5,'2',15,blue);text(xx+25,yy,'O',22,blue)
    u,v=pos(10883)
    text(u+3,v+32,'C3–O',20,green,center=True)
def panels(top,ga):
    for i in range(2):
        left=500*i
        if ga:text(left+250,top+30,['84.3 ns','311.4 ns'][i],25,ink,center=True)
        else:
            text(left+18,top+29,'AB'[i],27)
            text(left+60,top+29,['84.3 ns','311.4 ns'][i],24)
        molecular(i,left+335,top+190,19.5,ga)
        if not i:
            text(377,top+136,'Val110',24,gray)
            text(75,top+259,'β-Amyrin',23,green)
        else:
            text(911,top+90,'Tyr142',23,gray)
            text(906,top+278,'Asp166',23,gray)
            text(559,top+157,'β-Amyrin',23,green)
    line(500,top+12,500,top+315,pale)
start('Figure_07',662,178)
panels(0,False)
line(16,338,984,338,pale)
text(18,375,'C',27)
text(59,375,'Water bridges to β-amyrin',24)
for j,(label,col) in enumerate([('Val110',gold),('Asp166',gray),('Shared water',blue)]):
    y=471+j*55
    text(18,y,label,21,col)
    for i,b in enumerate(blocks):
        x=260+i*160
        n=counts[j][i]
        text(x,y,f'{100*n/len(b):.2f}%',21,col,False,True)
        line(x-59,y+13,x+59,y+13,'#E8EEF1',6)
        if n:line(x-59,y+13,x-59+118*n/len(b)/.30,y+13,col,6)
for i,t in enumerate(['0–100','100–200','200–300','300–400','400–500']):
    text(260+160*i,421,t,21,ink,center=True)
text(18,421,'Time (ns)',21)
for j in hits:line(180+800*j/5000,618,180+800*j/5000,646,blue,1.2)
for i in range(6):line(180+160*i,610,180+160*i,651,pale,1)
text(18,639,'Shared frames',20,blue)
finish()
start('Graphical_Abstract',406,132)
text(500,32,'β-Amyrin at the 5-LOX interface',31,ink,center=True)
panels(41,True)
line(25,362,975,362,pale)
text(500,395,'A shared water bridge to Asp166 and Tyr142 in 208 of 5,001 frames',27,blue,center=True)
finish()

