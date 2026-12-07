"""Two series on the native frame grid; positive values and maxima from the CSV."""
from style import *
def main():
    data=rows('x_series.csv');f=sheet(240,201)
    title(f,3,2,'When is each node brightest in X contrast?')
    subtitle(f,3,15,'Event 9  ·  28 native COR1 frames  ·  13 January 2008')
    for j,(rv,n) in enumerate([(2.125,2),(2.500,3)]):
        col=BLUE
        sub=[r for r in data if r['event']=='9' and float(r['node'])==rv]
        v=np.array([float(r['statistic']) for r in sub]);t=[r['utc'][11:16] for r in sub]
        datetimes=np.array([r['utc'] for r in sub],dtype='datetime64[ms]')
        elapsed=(datetimes-np.datetime64('2008-01-13T08:50'))/np.timedelta64(15,'m')
        pk=int(np.argmax(v));assert len(t)==28 and t[pk]==['14:20','15:35'][j]
        y=41+72*j
        title(f,5,y-12,f'{"AB"[j]}   Node {n} at {rv:.3f} R☉')
        a=axat(f,39,y+4,192,43);frame(a)
        a.axhline(0,color=GRAY,lw=.65)
        a.plot(elapsed,v,c=col,lw=.84,marker='o',ms=2.7,mfc='white',mec=col,mew=.6)
        a.scatter(elapsed[v>0],v[v>0],s=10,c=col,zorder=3)
        a.plot(elapsed[pk],v[pk],'o',ms=6.2,mfc='none',mec=col,mew=1,zorder=4)
        a.annotate(t[pk]+' UT',(elapsed[pk],v[pk]),xytext=(-9,9),textcoords='offset points',ha='right',va='bottom',size=7.5,color=col,
                   weight='bold',arrowprops=dict(arrowstyle='-',lw=.6,color=col))
        a.set(xlim=(-.5,27.5),ylim=(-.46,.085),yticks=[-.4,-.2,0],ylabel='X contrast')
        a.set_xticks([(k*60-530)/15 for k in range(9,16)],[f'{k:02d}' for k in range(9,16)])
        if j:a.set_xlabel('Time (UT)')
        else:a.tick_params(labelbottom=False)
    label(f,3,190,'Filled: positive in both arms and both proxies. Ring: maximum.',size=7.35)
    save(f,'fig07_native_node_frames.pdf')
if __name__=='__main__':main()
