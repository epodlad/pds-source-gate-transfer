"""The fixed-seed mock image is carried over cell for cell from the source PDF."""
from matplotlib.collections import PolyCollection
from style import *

def main():
    p=fitz.open(DATA/'method_xcross_1col.pdf')[0];ds=p.get_drawings()
    f=sheet(240,249);title(f,4,3,'How is an X-shaped crossing measured?')
    subtitle(f,4,16,'Method sketch  ·  60 min difference in radius and angle')
    captions=['A   Difference image','B   Place the X template','C   Compare side strips','D   Two crossings visible\n      in the same frame']
    axes=[]
    for i in range(4):
        x=[5,126][i%2];y=[33,118][i//2]
        title(f,x,y,captions[i])
        a=axat(f,x+12,y+20,91,43);a.set(xticks=[],yticks=[])
        a.set_xlabel('Δθ',size=7.5,labelpad=.5);a.set_ylabel('r',rotation=0,size=7.5,labelpad=2);axes.append(a)
    a=axes[0];a.set(xlim=(14,102),ylim=(116,60))
    count=0;cellcount=0
    for g in ds:
        if g['type']!='f' or g['items'][0][0]!='re' or g['rect'].x0<13 or g['rect'].x1>103 or g['rect'].y0<59 or g['rect'].y1>117:continue
        vs=[]
        for kind,rect,*rest in g['items']:
            assert kind=='re'
            if rect.height>1:continue
            cellcount+=round(rect.width/1.1)
            vs.append([(rect.x0,rect.y0),(rect.x1,rect.y0),(rect.x1,rect.y1),(rect.x0,rect.y1)])
        count+=len(vs)
        a.add_collection(PolyCollection(vs,facecolors=[g['fill']],edgecolors='face',linewidths=.01,antialiaseds=False))
    assert count==6306 and cellcount==6400
    for a in axes[1:]:a.set(xlim=(-1,1),ylim=(-1,1))
    u=np.array([-1,1]);a=axes[1]
    for sign,ls in [(1,'-'),(-1,'--')]:a.plot(u,sign*u*.92,color=INK,ls=ls)
    a.plot(0,0,'o',mfc='white',mec=INK,ms=4.2)
    a.annotate('rᵥ',(0,0),xytext=(0,5),textcoords='offset points',ha='center',va='bottom',size=7.5)
    label(f,139,107,'r = rᵥ ± s Δθ',size=7.35)
    a=axes[2]
    for off in (-.34,.34):a.plot(u,.90*u+off,color='#92999c',lw=.8)
    a.plot(u,.90*u,color=INK,lw=1.1);a.text(-.92,.38,'arm',size=7.3);a.text(.12,-.79,'side strips',size=7.1)
    a=axes[3]
    for j,c in enumerate([-.43,.43],1):
        for sign,ls in [(1,'-'),(-1,'--')]:a.plot(u,c+sign*.72*u,ls=ls,c=INK,lw=.85)
        a.plot(0,c,'o',ms=4.2,mfc='white',mec=INK);a.text(.10,c-.14,str(j),size=7.3,bbox=dict(fc='white',ec='none',pad=.2))
    label(f,4,201,'Both arms must exceed their side strips in both proxies.\nA maximum at one radius alone does not give an arrival time.\nStationarity requires repeated crossings at the same radii.\nA PDS source would also show brightenings moving away.',size=7.35,linespacing=1.27)
    save(f,'fig11_x_template_sketch.pdf')
if __name__=='__main__':main()
