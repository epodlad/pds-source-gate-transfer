"""COR2 experiment. B and C use the archived peak list. A and D are sketches."""
from datetime import datetime
from matplotlib.patches import Circle,Polygon
from style import *

def main():
    catalog=rows('archived_exposures.csv')
    origin=datetime(2008,1,11,12)
    ts=[datetime.fromisoformat(r['date_obs']) for r in catalog]
    t=np.array([(date-origin).total_seconds()/3600 for date in ts])
    z=np.array([float(r['archived_track_z']) for r in catalog])
    ev=np.array([int(r['strong_id'] or 0) for r in catalog])
    assert len(t)==21 and np.all(np.diff(t)>0)
    np.testing.assert_array_equal(ev[ev>0],np.arange(1,13))
    np.testing.assert_array_equal(ev>0,z>1.25)
    phase=record('archived_phase_summary.json')
    R=phase['phase_vector_R'];pvalue=phase['p_phase_circular_shift'];delay=phase['source_to_3R_delay_min']
    assert (round(R,3),round(pvalue,3),round(delay,1),phase['n_events'])==(.066,.911,107.3,21)
    f=sheet(478,403)
    # A spans the page, so the geometry and its three sampling heights read left to right.
    title(f,6,3,'A   Where are the measurements made?')
    label(f,459,5,'Sketch',size=7.5,ha='right',color=GRAY)
    a=axat(f,7,17,464,48);a.axis('off');a.set(xlim=(0,464),ylim=(0,48));a.set_aspect('equal')
    a.add_patch(Circle((19,22),13,fc='#e3ded2',ec=GRAY,lw=.6))
    a.add_patch(Polygon([(32,19),(75,15),(220,17),(414,12),(414,27),(220,24),(75,28),(32,25)],
                        fc='#e4e6e5',ec='#929a9c',lw=.6))
    a.text(19,22,'Sun',ha='center',va='center',fontsize=7.3)
    for x,head,tail in [(60,'EUVI  ·  1.10–1.20 R☉','periodicity at the base'),
                          (209,'COR1  ·  1.5–3 R☉','X-shaped fronts and motion'),
                          (365,'COR2  ·  3 R☉','times of density peaks')]:
        a.plot([x,x],[13,30],color=INK,lw=1)
        label_height=39 if head.startswith('EUVI') else 32
        a.text(x,label_height,head,ha='center',va='bottom',weight='bold',fontsize=7.5)
        a.text(x,1,tail,ha='center',fontsize=7.5)
    for x in (385,399,413):a.add_patch(Circle((x,20),1.9,fc=GRAY,ec='none'))
    title(f,6,75,'B   When does each density peak reach 3 R☉?')
    subtitle(f,6,87,'Filled: 12 strongest (events 1–12). Open: 9 weaker. Events 9 and 12 have fitted X chains (Fig. 5).')
    b=axat(f,41,102,397,62);frame(b);b.set(xlim=(0,60),ylim=(0,2.85),ylabel='Peak score',yticks=[0,1,2])
    b.axhline(1.25,ls=(0,(3,3)),color=GRAY,lw=.65)
    b.text(60.4,1.25,'1.25',va='center',color=GRAY,size=7.5,clip_on=False)
    offsets={8:(-8,3),9:(-2,17),10:(8,7),11:(6,3),12:(3,8)}
    for h,v,n in zip(t,z,ev):
        col={9:BLUE,12:ORANGE}.get(n,INK if n else GRAY)
        b.vlines(h,0,v,color=col,lw=1.1 if n else .6)
        b.plot(h,v,'o',mfc=col if n else 'white',mec=col,ms=4.2,mew=.8)
        if n:
            dx,dy=offsets.get(n,(0,4))
            b.annotate(str(n),(h,v),xytext=(dx,dy),textcoords='offset points',ha='center',
                       va='bottom',weight='bold' if n in (9,12) else 'normal',size=7.5,color=col,
                       arrowprops=dict(arrowstyle='-',lw=.45,color=col) if dx or dy>8 else None)
    b.set_xticks(np.arange(0,61,12),['11 Jan 12','12 Jan 00','12 Jan 12','13 Jan 00','13 Jan 12','14 Jan 00'])
    label(f,459,179,'UT',size=7.3,ha='right')
    title(f,6,195,'C   What is the interval between neighboring peaks?')
    subtitle(f,6,207,'13 January 2008 (UT)  ·  Arrows give intervals in minutes. Blue shading marks the candidate train.')
    c=axat(f,41,220,397,34);c.set(xlim=(40,58.5),ylim=(-.1,1.5),yticks=[],xticks=[42,46,50,54,58],xticklabels=['06','10','14','18','22'])
    c.spines[['left','right','top']].set_visible(False)
    idx=np.where((t>=40)&(t<=60))[0];tt=t[idx];mins=np.rint(np.diff(tt)*60).astype(int)
    assert list(mins)==[270,120,150,60,90,150,120]
    for h,n in zip(tt,ev[idx]):
        c.plot([h,h],[0,.68],color=GRAY,lw=.7)
        c.plot(h,.69,'o',ms=3.5,mfc=INK if n else 'white',mec=INK,mew=.75)
    for i,(left,right,d) in enumerate(zip(tt,tt[1:],mins)):
        col=BLUE if i in (1,2) else GRAY
        c.annotate('',(right,.92),(left,.92),arrowprops=dict(arrowstyle='<->',color=col,lw=.75,mutation_scale=5,shrinkA=0,shrinkB=0))
        c.text((left+right)/2,1.04,str(d),color=col,ha='center',size=7.5,weight='bold' if i in (1,2) else 'normal')
    c.axvspan(tt[1],tt[3],facecolor='#e8f0f5',zorder=-2)
    title(f,6,275,'D   Do the peaks arrive at a preferred phase of the 80–130 min periodicity at the base?')
    subtitle(f,6,288,'Phase sketches  ·  Each tick is a peak time shifted back by the travel time.')
    for i,(loc,arr,col,text) in enumerate([(39,np.arange(1,6)*90+np.array([2,-3,1,4,-2]),BLUE,'Same phase'),
                                          (255,np.array([62.,128.,231.,262.,301.,447.]),RED,'Random phases')]):
        a=axat(f,loc,314,177,27);a.axis('off')
        x=np.linspace(0,540,1000);a.plot(x,np.cos(2*np.pi*x/90),color=INK,lw=1.0)
        yy=np.cos(2*np.pi*arr/90);a.vlines(arr,-1.6,yy,color=col,lw=.5,linestyles='dotted')
        a.plot(arr,yy,'o',ms=3.3,c=col);a.plot(arr,np.zeros(len(arr))-1.6,'|',c=col);a.set(xlim=(0,540),ylim=(-1.8,1.3))
        lead=2 if i==0 else 4
        a.vlines(arr[lead],-1.6,yy[lead],color=col,lw=1.05)
        a.plot(arr[lead],yy[lead],'o',ms=5.1,mfc='white',mec=col,mew=1.05)
        label(f,loc,301,['Same phase: arrivals cluster','Random phases: no clustering'][i],size=7.5,weight='bold',color=col)
        a.annotate(['near crest','falling side'][i],(arr[lead],yy[lead]),xytext=(7,4 if i==0 else 10),
                   textcoords='offset points',ha='left',size=7.0,color=col,
                   bbox=dict(fc='white',ec='none',pad=.3),arrowprops=dict(arrowstyle='-',lw=.5,color=col))
    label(f,6,353,'Measurement: no preferred phase at the adopted delay',size=7.5)
    b=axat(f,39,375,393,9);b.axis('off');b.set(xlim=(0,1),ylim=(-1,1))
    b.plot([0,1],[0,0],c=GRAY,lw=.7)
    for v in [0,.375,.5,1]:b.plot(v,0,'|',ms=6,color=INK,clip_on=False)
    b.plot(R,0,'o',color=RED,ms=4.4)
    label(f,39,364,f'R = {R:.3f}, p = {pvalue:.3f}  (21 peaks; delay {delay:.1f} min)',size=7.5,color=RED)
    for k,tick,al in [(0,'0  random phases','left'),(.375,'0.375  ·  95% threshold','center'),(1,'1  all phases equal','right')]:
        label(f,39+k*393,387,tick,ha=al,size=7.4)
    save(f,'fig02_experiment.pdf')
if __name__=='__main__':main()
