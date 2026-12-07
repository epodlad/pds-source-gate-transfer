"""Restyle the archived four-ridge train sketch; no event values are inferred."""
from style import *

def main():
    d=fitz.open(DATA/'method_train_1col.pdf');ds=d[0].get_drawings()
    boxes=[(107,39,161,69),(177,39,231,69),(107,90,232,125),(107,145,161,175),(177,145,231,175),(107,196,232,231)]
    f=sheet(240,246)
    title(f,4,3,'How is a candidate train identified?');label(f,234,5,'Sketch',size=7.1,ha='right',color=GRAY)
    notes=[('A   Sample both proxies','Brightness along the trial\npath as a function of time.'),
           ('B   Trace outward peaks','Each ridge is one density\nenhancement.'),
           ('C   Match the peaks','Keep peaks present in\nboth proxies.'),
           ('D   Compare intervals','At one height, peaks at\nnearly equal intervals\nform a candidate train.')]
    for i,(h,sub) in enumerate(notes):
        y=24+47*i;title(f,4,y,h);label(f,4,y+11,sub,size=7.25,linespacing=1.16)
    for k,(bounds,loc) in enumerate(zip(boxes,[(111,28,44,23),(179,28,44,23),(111,75,112,23),(111,122,44,23),(179,122,44,23),(111,169,112,23)])):
        x0,y0,x1,y1=bounds;rect=fitz.Rect(bounds);a=axat(f,*loc);a.set(xticks=[],yticks=[],xlim=(x0,x1),ylim=(y1,y0))
        component=BLUE if k in (0,3) else ORANGE if k in (1,4) else INK
        geom=[line_points(g) for g in ds if g['type']=='s' and g['color'] and abs(g['color'][0]-.1215686)<.0001 and len(g['items'])>=4 and g['items'][0][0]=='l' and rect.contains(g['rect'])]
        assert len(geom)==4
        for num,v in enumerate(geom,1):
            ls='-' if k in (0,1) else ['-','--','-.',':'][num-1]
            a.plot(v[:,0],v[:,1],ls=ls,color=component,lw=.8)
            if k==2:a.text(v[-1,0],y0+1,str(num),va='top',ha='center',size=7)
            if k in (3,4,5):
                mid=y0+(y1-y0)*.62
                cross=np.interp(mid,v[::-1,1],v[::-1,0]);a.plot(cross,mid,'o',ms=2.8,mfc='white',mec=component,mew=.7)
        if k in (0,1,3,4):label(f,loc[0]+loc[2]/2,loc[1]-9,'T (tB)' if k in (0,3) else 'P (pB)',ha='center',size=7.1,color=component)
        if k==5:
            a.axhline(mid,color=GRAY,lw=.45,ls=':')
            cross=[np.interp(mid,v[::-1,1],v[::-1,0]) for v in geom]
            for u,v in zip(cross,cross[1:]):a.annotate('',(v,mid+4),(u,mid+4),arrowprops=dict(arrowstyle='<->',color=BLUE,lw=.65,mutation_scale=4,shrinkA=0,shrinkB=0))
        a.set_xlabel('time',size=7.15,labelpad=.6)
        a.set_ylabel('r',size=7.15,rotation=0,labelpad=2)
    label(f,4,209,'Arrows: time intervals between peaks at a fixed height.',size=7.4,color=BLUE)
    label(f,4,222,'Table 5: Nₚₖ counts peaks matched in radius (within\n0.10 R☉) in both proxies — a chain in space.',size=7.4,linespacing=1.18)
    save(f,'fig10_train_sketch.pdf')
if __name__=='__main__':main()
