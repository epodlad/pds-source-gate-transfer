"""Preserve detector imagery and archived edge fits; plot medians in solar coordinates."""
from matplotlib.patches import Circle
from style import *

def main():
    doc=fitz.open(DATA/'wispr_camera_images.pdf');page=doc[0];ds=page.get_drawings()
    infos=page.get_image_info(xrefs=True);metrics=record('wispr_e7_vertex_metrics.json')
    f=sheet(478,398)
    title(f,5,3,'A   How does a jet respond at the nozzle lip?')
    label(f,459,5,'Gas-dynamic sketches',ha='right',size=7.5,color=GRAY)
    for j,(shift,head,tail) in enumerate([(0,'Underexpanded  (pₑ > pₐ)','Expansion fan'),(298.8,'Mildly overexpanded  (pₑ < pₐ)','Oblique shock')]):
        x=24+j*234
        label(f,x,18,head,weight='bold',size=7.5)
        a=axat(f,x,30,192,42);a.set(xlim=(74,212),ylim=(100,20));a.axis('off')
        for d in ds:
            r=d['rect']
            if d['type']=='s' and len(d['items'])==1 and d['items'][0][0]=='l' and r.y0>18 and r.y1<97 and r.width>28 and 74+shift<r.x0<208+shift:
                v=line_points(d);a.plot(v[:,0]-shift,v[:,1],c=GRAY if r.y1>50 else INK,lw=.8)
        a.text(127,41,'lip',ha='right',size=7)
        a.annotate('',(118,62),(85,62),arrowprops=dict(arrowstyle='->',color=GRAY,lw=.7))
        a.text(84,79,'flow',size=7);a.text(84,98,tail,size=7.1)
    title(f,5,81,'B   Which ray edges can be traced in the WISPR-I images?')
    subtitle(f,5,93,'Separate event: 18 January 2021  ·  WISPR-I Level 3  ·  Dashed lines trace the fitted edges.')
    times=['00:00:28','02:00:28','04:00:28'];xloc=[36,190,344]
    for j,(info,rec,x) in enumerate(zip(infos,metrics,xloc)):
        a=axat(f,x,117,107,98);b=fitz.Rect(info['bbox'])
        # Use the detector ticks already registered to the archived image, including their half-pixel origin.
        xt=sorted(d['rect'].x0 for d in ds if len(d['items'])==1 and d['rect'].width<.01 and
                  b.x0-.5<d['rect'].x0<b.x1 and 256<d['rect'].y0<257 and 3.4<d['rect'].height<3.6)
        xp=np.poly1d(np.polyfit(xt,[0,400,800],1))
        yt=sorted(d['rect'].y0 for d in ds if len(d['items'])==1 and d['rect'].height<.01 and
                  abs(d['rect'].x1-44.85313)<.1 and 112<d['rect'].y0<257 and 3.4<d['rect'].width<3.6)
        yp=np.poly1d(np.polyfit(yt,[800,400,0],1))
        a.imshow(bitmap(page,info),extent=(xp(b.x0),xp(b.x1),yp(b.y1),yp(b.y0)),origin='upper',aspect='equal',interpolation='nearest')
        fits=[line_points(d) for d in ds if d['type']=='s' and d['color'] and abs(d['color'][1]-.8784)<.005 and b.contains(d['rect']) and len(d['items'])==1]
        assert len(fits)==rec['n_rays']==[8,7,8][j]
        for v in fits:
            a.plot(xp(v[:,0]),yp(v[:,1]),color='#9be3f0',ls=(0,(3,1.4)),lw=.83)
        a.set(xticks=[0,400,800],yticks=[0,400,800]);a.set_title(f'{times[j]} UT  ·  {len(fits)} rays',size=7.5,pad=2)
        if j==0:
            a.set_ylabel('Detector y (px)')
            a.set_xlabel('Detector x (px)',size=7.2,labelpad=1.4)
        else:a.tick_params(labelleft=False)
    bar=axat(f,218,239,179,4.2);inf=infos[3];b=fitz.Rect(inf['bbox'])
    bar.imshow(bitmap(page,inf),aspect='auto',extent=((b.x0-156.063263)/351.25,(b.x1-156.063263)/351.25,0,1))
    bar.set(yticks=[],xticks=[0,.2,.4,.6,.8]);bar.tick_params(axis='x',labelsize=6.8,pad=.5)
    label(f,307.5,228.5,'Brightness (10⁻¹² mean solar brightness)',size=7.2,ha='center')
    title(f,5,262,'C   Where do the fitted rays intersect in projection?')
    for j,(rec,x) in enumerate(zip(metrics,xloc)):
        a=axat(f,x,280,102,77)
        hits=np.array([[h['x'],h['y']] for h in rec['pair_intersections']])
        median=np.median(hits,axis=0);np.testing.assert_allclose(median,rec['median_intersection_pixel'])
        xy=(hits-rec['sun_pixel'])/rec['solar_radius_pix_mean']
        cen=(median-rec['sun_pixel'])/rec['solar_radius_pix_mean'];dist=np.linalg.norm(cen)
        off=int(np.sum(np.max(np.abs(xy),axis=1)>6));assert off==[1,3,5][j]
        assert round(dist,2)==[.16,1.10,1.53][j]
        a.scatter(xy[:,0],xy[:,1],s=4,fc=GRAY,ec='none')
        a.add_patch(Circle((0,0),1,fill=False,ec=INK,lw=.67))
        a.plot(*cen,marker='x',mew=1.3,ms=5.8,c=RED)
        a.axhline(0,color='#c2c7ca',lw=.45,zorder=-1);a.axvline(0,color='#c2c7ca',lw=.45,zorder=-1)
        a.set(xlim=(-6,6),ylim=(-6,6),aspect='equal',xticks=[-4,0,4],yticks=[-4,0,4])
        if j==0:a.set_ylabel('y / R☉')
        else:a.tick_params(labelleft=False)
        label(f,x+51,371,f'Median {dist:.2f} R☉  ·  {off} off scale',size=7.2,ha='center')
    label(f,6,387,'Offsets from Sun center (x, y in R☉). Circle: limb. Cross: median of all archived intersections.',size=7.35)
    save(f,'fig08_wispr_rays.pdf')
if __name__=='__main__':main()
