"""Explicit plotting routines extracted for the local R63 correction.

Sources (code only; no editorial text):
- Figure_03, Figure_06 and Figure_S2: R34 plot() (lines 55-85) and its
  calls on lines 87, 90 and 177 respectively; colours from line 54.
- Figure_04: R44 pick/bridge/series/delta (lines 131-139),
  canvas/label/panel (lines 200-226) and the drawing block on
  lines 227-234; colours from lines 196-199.

Minimal adaptations from the originals: former globals (fig, data,
labels, pairs, a, c, h, img, d) are parameters or closure variables,
and the R34 absolute Windows font path is replaced by the bare font
names 'arial.ttf' / 'arialbd.ttf' already used by R44, so no absolute
path remains. Colours, canvas sizes, font sizes, DPI and drawing
logic are otherwise preserved exactly.
"""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

# Font resolution: Arial is the accepted-artwork font. Liberation Sans
# is metric-compatible and is used only when Arial is unavailable;
# the resolved font is recorded so pixel comparisons stay honest.
_FONT_CANDIDATES = {
    False: ('arial.ttf', 'LiberationSans-Regular.ttf', 'DejaVuSans.ttf'),
    True: ('arialbd.ttf', 'LiberationSans-Bold.ttf', 'DejaVuSans-Bold.ttf'),
}
FONT_USED = {}

def _font(size, bold=False):
    for name in _FONT_CANDIDATES[bold]:
        try:
            font = ImageFont.truetype(name, size)
        except OSError:
            continue
        FONT_USED['bold' if bold else 'regular'] = name
        return font
    raise OSError('No Arial/Liberation/DejaVu font available')

# R34, line 54
navy, teal, orange = '#182D40', '#00766D', '#B64C14'

# R44, lines 196-199
ink = '#152F40'
blue = '#006DA1'
gold = '#AA4700'
green = '#00796A'

def _plot(name, w, h, labels, panels, out_dir):
    im=Image.new('RGB',(w,h),'white')
    draw=ImageDraw.Draw(im)
    def text(x,y,s,size=48,color=navy,anchor='mm',bold=False):
        font=_font(size, bold)
        draw.text((x,y),s,font=font,fill=color,anchor=anchor)
    margin=482 if len(labels)==9 else 316
    width=(w-margin-40)//len(panels)
    for i,label in enumerate(labels):
        text(margin-30,305+i*132,label,44,anchor='rm')
    for j,(title,lo,hi,ticks,series) in enumerate(panels):
        left=margin+width*j+55
        def X(n):
            return left+(width-125)*(n-lo)/(hi-lo)
        text(X((hi+lo)/2),62,title,47,bold=True)
        for k,(label,values) in enumerate(series):
            col=[teal,orange,navy][k]
            text(X(lo+(hi-lo)*(k+.5)/len(series)),164,label,42,col,bold=True)
        for tick in ticks:
            x=X(tick)
            draw.line((x,236,x,h-119),fill='#8499AA' if tick==0 else '#DBE2E6',width=4)
            text(x,h-60,str(tick),40)
        for i in range(len(labels)):
            y=305+i*132
            for k,(_,values) in enumerate(series):
                x=X(values[i])
                yy=y+(k-(len(series)-1)/2)*32
                col=[teal,orange,navy][k]
                draw.line((X(0),yy,x,yy),fill=col,width=8)
                (draw.ellipse if k==0 else draw.rectangle)((x-12,yy-12,x+12,yy+12),fill=col)
    out = Path(out_dir) / name
    im.save(out, dpi=(350, 350))
    return out


def plot_figure_03(data, labels, out_dir):
    return _plot('Figure_03.png', 2450, 1540, labels,[('Simultaneous contact with both domains (%)',0,100,[0,20,40,60,80,100],[(cut+' nm',[100*float(x['bridge_'+key]) for x in data]) for cut,key in [('0.35','0p35'),('0.40','0p4'),('0.45','0p45')]])], out_dir)


def plot_figure_06(data, labels, out_dir):
    return _plot('Figure_06.png', 2450, 1540, labels,[(res+' (kcal/mol)',-6,6,[-6,-3,0,3,6],[(m.upper(),[float(x[f'{res.lower()}_{m}_mm_plus_polar_mean_kcal_mol']) for x in data]) for m in ('gb','pb')]) for res in ('Val110','Arg68')], out_dir)


def plot_figure_s2(pairs, out_dir):
    return _plot('Figure_S2.png', 2450, 1150,[f'{100*i}–{100*i+100} ns' for i in range(5)]+['Overall'],[(s+' series (percentage points)',-70,70,[-60,-30,0,30,60],[(lab,[float(z[key+'_difference_pp']) for z in [*group[1:6],group[0]]]) for key,lab in [('0p35','0.35 nm'),('0p4','0.40 nm'),('0p45','0.45 nm')]]) for s,group in [('β',pairs[:12]),('α',pairs[12:])]], out_dir)


def _pick(data,**kw):
    r,=[r for r in data if all(r[k]==v for k,v in kw.items())]
    return r
def _bridge(h, res, i):
    return float(_pick(h,id='3',window='block'+str(i),kind='bridge',direction='all',residue=res)['pct'])
def _series(c, id, k):
    return [float(_pick(c,id=id,axis='main',window=f'B{i}')[k]) for i in range(1,6)]
def _delta(a, k):
    return [float(_pick(a,pair='beta',axis='main',window=f'B{i}')[k]) for i in range(1,6)]


def plot_figure_04(a, c, h, out_dir):
    img = d = None
    def canvas(w,h):
        nonlocal img, d
        img=Image.new('RGB',(w,h),'white')
        d=ImageDraw.Draw(img)
    def label(x,y,s,size=44,color=ink,bold=False,anchor='lm'):
        font=_font(size, bold)
        box=d.textbbox((x,y),s,font=font,anchor=anchor)
        assert box[0]>=0 and box[2]<img.width and box[1]>=0 and box[3]<img.height,(s,box)
        d.text((x,y),s,font=font,fill=color,anchor=anchor)
    def panel(x,y,name,labels,values,limits,colors):
        label(x,y,name,50,bold=True)
        for z,(lab,col) in enumerate(zip(labels,colors)):
            xx=x+z*600
            d.line((xx,y+85,xx+65,y+85),fill=col,width=8)
            label(xx+85,y+85,lab,43,col)
        X=lambda i:x+145+i*253
        Y=lambda v:y+600-(v-limits[0])*420/(limits[-1]-limits[0])
        for tick in limits:
            label(x+93,Y(tick),str(tick),40,anchor='rm')
            d.line((X(0),Y(tick),X(4),Y(tick)),fill='#CBDAE0',width=3)
        for i in range(5):
            label(X(i),y+665,f'{i*100}–{i*100+100}',39,anchor='mm')
        for z,(seq,col) in enumerate(zip(values,colors)):
            pts=[(X(i),Y(v)) for i,v in enumerate(seq)]
            d.line(pts,fill=col,width=8)
            for u,v in pts:
                (d.rectangle if z else d.ellipse)((u-14,v-14,u+14,v+14),fill=col)
    canvas(2720,1680)
    panel(65,65,'A   β angle contrast (°)',['Scaffold E→A','C3 oxygen'],[_delta(a, 'EA_alcohol_minus_ketone'),_delta(a, 'O_alcohol_minus_ketone')],[-120,-110,-100,-90,-80],[ink,green])
    panel(1420,65,'B   Both domains at 0.35 nm (%)',['β-Amyrin','β-Amyrone'],[_series(c, i,'contact_pct') for i in '32'],[0,20,40,60,80],[blue,gold])
    panel(65,855,'C   β-Amyrin hydrogen bonds (%)',['Direct','Via water'],[_series(c, '3',k) for k in ['direct_pct','water_pct']],[0,10,20,30,40,50],[ink,green])
    partners=[[_bridge(h, res, i) for i in range(1,6)] for res in ['VAL110','ASP166']]
    panel(1420,855,'D   β-Amyrin water bridges (%)',['Val110','Asp166'],partners,[0,10,20,30,40],[blue,gold])
    label(1360,1620,'Time interval (ns)',47,bold=True,anchor='mm')
    out = Path(out_dir) / 'Figure_04.png'
    img.save(out, dpi=(400, 400))
    return out
