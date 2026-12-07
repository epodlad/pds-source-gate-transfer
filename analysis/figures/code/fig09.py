"""Registered heatmaps, native-triplet times, and the two archived displayed traces."""
from style import *
def main():
    doc=fitz.open(DATA/'fig08_front_peaks.pdf');p=doc[0]
    infos=[i for i in p.get_image_info(xrefs=True) if i['bbox'][1]>0][:3]
    assert len(infos)==3
    r=record('front_summary.json')['candidates'][0]
    assert r['times']['tb']==r['times']['pb'] and round(r['projected_speed']['tb'],3)==19.325
    times=[t[11:16] for t in r['times']['tb']];assert times==['18:20','18:50','19:20']
    vals=rows('fig8_displayed_endpoints.csv')
    assert len(vals)==28
    when=[i['utc_minute'][11:16] for i in vals];idx=[when.index(t) for t in times];heights=[2.15,2.2,2.25]
    f=sheet(478,253); loc=[36,256]
    for j,(info,col) in enumerate(zip(infos,[BLUE,ORANGE])):
        x=loc[j];a=axat(f,x,33,178,78);title(f,x-25,3,['A   Total-brightness proxy (tB)','B   Polarized-brightness proxy (pB)'][j])
        subtitle(f,x-25,17,['Selected peak times (UT)','Same sequences and peak numbers'][j],color=col)
        b=fitz.Rect(info['bbox'])
        # Exact native sample times and radius ticks read from the submitted map axes.
        xt=sorted(d['rect'].x0 for d in p.get_drawings() if len(d['items'])==1 and d['rect'].width<.01 and 130<d['rect'].y0<132 and b.x0<d['rect'].x0<b.x1 and 2.9<d['rect'].height<3.2)
        yt=sorted(d['rect'].y0 for d in p.get_drawings() if len(d['items'])==1 and d['rect'].height<.01 and abs(d['rect'].x1-infos[0]['bbox'][0])<.1 and 2.9<d['rect'].width<3.2 and 16<d['rect'].y0<131)
        xp=np.poly1d(np.polyfit(xt,np.arange(0,28,5),1));yp=np.poly1d(np.polyfit(yt,heights[::-1]+[2.10,2.05,2.00],1))
        a.imshow(bitmap(p,info),extent=(xp(b.x0),xp(b.x1),yp(b.y1),yp(b.y0)),origin='upper',aspect='auto',interpolation='nearest')
        for n,(k,v) in enumerate(zip(idx,heights),1):
            a.plot(k,v,'o',mfc='none',mec='white',ms=6.9,mew=1.9);a.plot(k,v,'o',mfc='none',mec=col,ms=6.9,mew=.9)
            a.annotate(f'{n}  {times[n-1]}' if j==0 else str(n),(k,v),xytext=(-5,-1),va='center',ha='right',size=7.5,weight='bold',textcoords='offset points',color=INK,bbox=dict(fc='white',ec='none',pad=.3))
        a.set(yticks=[2.,2.05,2.1,2.15,2.2,2.25],xticks=[0,10,20,25],xticklabels=[when[i] for i in [0,10,20,25]])
        if j==0:a.set_ylabel('Radius (R☉)')
    inf=infos[2];cb=axat(f,442,33,6,78)
    cb.imshow(bitmap(p,inf),aspect='auto',extent=(0,1,-3,3),origin='upper')
    cb.set(xticks=[],yticks=[-3,0,3]);cb.yaxis.tick_right()
    label(f,238,123,'13 January 2008 (UT)  ·  Color scale: 60 min brightness change / robust temporal scale',ha='center',size=7.4)
    title(f,10,138,'C   How do the selected peaks appear in the two tB time series?')
    for j,(key,n) in enumerate([('tB_2.15_from_vector_plot',1),('tB_2.25_from_vector_plot',3)]):
        a=axat(f,84,159+j*37,371,25);frame(a)
        y=np.array([float(i[key]) for i in vals]);k=idx[n-1]
        assert y[k]>max(y[k-1],y[k+1])
        a.axhline(0,color=GRAY,lw=.5);a.plot(range(28),y,color=BLUE,lw=1,ls='-' if j==0 else '--')
        a.plot(k,y[k],'o',ms=5,mfc='white',mec=BLUE,mew=1)
        a.annotate(f'{n}   {times[n-1]} UT',(k,y[k]),xytext=(-8,5),textcoords='offset points',ha='right',size=7.5,color=BLUE,weight='bold',bbox=dict(fc='white',ec='none',pad=.3),arrowprops=dict(arrowstyle='-',lw=.5,color=BLUE))
        a.set(xlim=(-.5,27.5),ylim=(-3,3),yticks=[-2,0,2],xticks=list(range(0,28,5)),xticklabels=when[::5])
        if j==0:a.tick_params(labelbottom=False)
        label(f,12,168+j*37,f'{heights[n-1]:.2f} R☉',size=7.5,weight='bold')
    label(f,243,235,'13 January 2008 (UT)',size=7.5,ha='center')
    save(f,'fig09_front_peaks.pdf')
if __name__=='__main__':main()
