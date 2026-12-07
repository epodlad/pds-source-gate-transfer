"""Common journal-size styles, PDF input access and clean PDF output."""
from pathlib import Path
import csv
import io
import json
import numpy as np
import pymupdf as fitz
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'inputs'
OUT=ROOT/'figures'
OUT.mkdir(exist_ok=True)
BLUE,ORANGE,RED='#245f8c','#ad4c23','#a33438'
INK,GRAY,PALE='#20282d','#58636a','#e9edf0'
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':7.2,
    'pdf.fonttype':42,'pdf.compression':9,'axes.labelsize':7.2,'axes.titlesize':8,
    'xtick.labelsize':6.8,'ytick.labelsize':6.8,'axes.linewidth':.55,
    'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.55,'ytick.major.width':.55,
    'xtick.major.pad':2,'ytick.major.pad':2,'text.color':INK,'axes.labelcolor':INK,
    'axes.edgecolor':GRAY,'xtick.color':INK,'ytick.color':INK,'lines.linewidth':1.05})
def sheet(w,h):
    return plt.figure(figsize=(w/72,h/72))
def size(f):return f.get_size_inches()*72
def axat(f,x,y,w,h):
    W,H=size(f)
    return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def label(f,x,y,t,**kw):
    W,H=size(f)
    return f.text(x/W,1-y/H,t,va='top',**kw)
def title(f, x, y, text, *, linespacing=1.05):
    """Align the panel letter and title on a shared baseline in PDF points."""
    letter, gap, body = text.partition('   ')
    if gap and len(letter) == 1 and letter.isupper():
        label(f, x, y, letter, size=8, weight='bold', color=INK)
        x += 13
        text = '\n'.join(line.lstrip() for line in body.splitlines())
    return label(f, x, y, text, size=8, weight='normal', color=INK,
                 linespacing=linespacing)

def subtitle(f, x, y, text, **kwargs):
    kwargs.setdefault('color', GRAY)
    return label(f, x, y, text, size=7, **kwargs)
def frame(ax):ax.spines[['top','right']].set_visible(False)
def save(f,name):
    stream=io.BytesIO()
    f.savefig(stream,format='pdf',metadata={'Creator':None,'Producer':None,'CreationDate':None})
    plt.close(f)
    with fitz.open('pdf',stream.getvalue()) as doc:
        doc.set_metadata({});doc.del_xml_metadata()
        doc.save(OUT/name,garbage=4,deflate=True,use_objstms=1,no_new_id=True)
def rows(name):
    with (DATA/name).open(newline='') as fp:return list(csv.DictReader(fp))
def record(name):return json.loads((DATA/name).read_text())
def bitmap(page,info):
    pix=fitz.Pixmap(page.parent,info['xref'])
    return np.array(Image.open(io.BytesIO(pix.tobytes('png'))).convert('RGB'))
def line_points(d):
    return np.array([(p.x,p.y) for p in [d['items'][0][1],*[a[2] for a in d['items']]]])
