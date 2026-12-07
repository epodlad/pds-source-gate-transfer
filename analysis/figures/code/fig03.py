"""Use the two original image rasters and the exact two vector sampling paths."""
from style import *

def main():
    doc=fitz.open(DATA/'observing_path.pdf');page=doc[0];ds=page.get_drawings()
    infos=page.get_image_info(xrefs=True)
    paths=[line_points(d) for d in ds if d['type']=='s' and len(d['items']) in (20,58)
           and d['color'] and abs(d['color'][1]-.494)<.01]
    assert len(paths)==2
    f=sheet(478,278)
    for j,(info,pts) in enumerate(zip(infos,paths)):
        x0,y0,x1,y1=info['bbox']
        xt=sorted(d['rect'].x0 for d in ds if len(d['items'])==1 and d['rect'].width<.01 and
                  279<d['rect'].y0<281 and 3.4<d['rect'].height<3.6 and x0<d['rect'].x0<x1)
        yt=sorted([d['rect'].y0 for d in ds if len(d['items'])==1 and d['rect'].height<.01 and
                  abs(d['rect'].x1-x0)<1 and 3.4<d['rect'].width<3.6 and y0-.3<d['rect'].y0<y1+.3],reverse=True)
        tx=np.array([-30,-15,0,15,30]);ty=np.arange(1.05,1.301,.05) if j==0 else np.arange(1.5,3.01,.25)
        assert len(xt)==len(tx) and len(yt)==len(ty)
        xp=np.poly1d(np.polyfit(xt,tx,1));yp=np.poly1d(np.polyfit(yt,ty,1))
        map_width=157
        map_height=map_width*(y1-y0)/(x1-x0)
        a=axat(f,[41,264][j],38,map_width,map_height)
        a.imshow(bitmap(page,info),extent=(xp(x0),xp(x1),yp(y1),yp(y0)),aspect='auto',origin='upper',interpolation='nearest')
        a.plot(xp(pts[:,0]),yp(pts[:,1]),color='white',lw=2.8)
        a.plot(xp(pts[:,0]),yp(pts[:,1]),color=BLUE,lw=1.5)
        a.set(xlim=(xp(x0),xp(x1)),ylim=(yp(y1),yp(y0)),xticks=tx,yticks=ty,xlabel='Angle north of due east (°)')
        if j==0:
            a.set_ylabel('Radius (R☉)')
            a.annotate('Sampling path',xy=(xp(pts[11,0]),yp(pts[11,1])),xytext=(-29,1.215),size=7.5,
                       bbox=dict(fc='white',ec='none',pad=1.2),arrowprops=dict(arrowstyle='-',lw=.7,color=BLUE))
        else:
            assert abs(yp(pts[-1,1])-3)<.001
            a.annotate('COR2 timing at 3 R☉',(xp(pts[-1,0]),3),xytext=(.99,1.023),textcoords='axes fraction',
                       ha='right',va='bottom',fontsize=7.5,color=INK,arrowprops=dict(arrowstyle='-',color=INK,lw=.6))
        title(f,[8,245][j],3,['A   Where is the EUVI base sampled?','B   Where does COR1 trace the streamer?'][j])
        subtitle(f,[8,245][j],15,['171 Å  ·  358 exposures','Total-brightness proxy  ·  240 L0/seq triplets'][j])
    c=axat(f,438,38,6,map_height);c.imshow(bitmap(page,infos[2]),extent=(0,1,-2,2),aspect='auto',origin='upper')
    c.set(xticks=[],yticks=[-2,-1,0,1,2]);c.yaxis.tick_right()
    label(f,239,267,'Grayscale: angular contrast at each radius, in standard deviations.',size=7.5,ha='center')
    save(f,'fig03_sampling_path.pdf')
if __name__=='__main__':main()
