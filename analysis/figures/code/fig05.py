"""Reproduce the two event maps and the radial X-contrast profiles.
Run from any directory with Python 3, NumPy, Matplotlib and PyMuPDF installed.
"""
import csv
import io
import pymupdf
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

from style import title, subtitle
from x_contrast import expanding_x_response, pa_offsets

BASE = Path(__file__).resolve().parents[1]
BLUE, ORANGE = '#245f8c', '#ad4c23'
INK, GRAY = '#20282d', '#58636a'
OFFSETS = np.arange(-0.075, 0.0751, 0.025)
PRODUCTS = ('total_b', 'pb')
EVENTS = ('event9', 'event12')
plt.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':7.2, 'text.color':INK,
    'axes.labelcolor':INK, 'axes.edgecolor':'#86909a', 'axes.linewidth':.55,
    'xtick.color':INK, 'ytick.color':INK, 'xtick.major.size':2,
    'ytick.major.size':2, 'xtick.major.width':.5, 'ytick.major.width':.5,
    'xtick.major.pad':2, 'ytick.major.pad':2, 'pdf.fonttype':42,
    'pdf.compression':9, 'axes.unicode_minus':True, 'mathtext.default':'regular',
    'svg.fonttype':'none',
})

def get_profiles(grid, radii, event, fit):
    maps={key:grid[f'{event}_base60_{key}'] for key in PRODUCTS}
    area={key:np.asarray(value) if isinstance(value,list) else value
          for key,value in fit['_area'].items()}
    output=[]
    for number,geom in enumerate(fit['geometries'], start=1):
        center=geom['nominal_radius_rsun']
        vertices=center+OFFSETS
        best=int(np.argmin(abs(vertices-geom['vertex_radius_rsun'])))
        assert np.isclose(vertices[best],geom['vertex_radius_rsun'],rtol=0,atol=1e-12)
        scores=[expanding_x_response(maps,radii,{**geom,'vertex_radius_rsun':r},area)[0]
                for r in vertices]
        for product,field in zip(PRODUCTS,('tb_x_response','pb_x_response')):
            curve=np.array([s[product] for s in scores])
            np.testing.assert_allclose(curve[best],geom[field],rtol=0,atol=2e-12)
            for i,(r,score) in enumerate(zip(vertices,curve)):
                peak=0<i<len(curve)-1 and score>0 and score>curve[i-1] and score>curve[i+1]
                output.append(dict(event=event, proxy=product,node=number,nominal_rsun=center,
                    slope_rsun_per_degree=geom['absolute_slope_rsun_per_degree'],
                    trial_vertex_rsun=r,x_contrast=score,
                    is_archived_joint_fit=int(i==best),positive_interior_local_max=int(peak)))
    return output

def main():
    (BASE/'checks').mkdir(exist_ok=True)
    dataset=np.load(BASE.parents[1]/'data/two_event_maps.npz',allow_pickle=False)
    radii,pa=dataset['radii'],dataset['pa_offsets']
    np.testing.assert_array_equal(pa,pa_offsets)
    records=json.loads((BASE.parents[1]/'data/spatial_expanding_results.json').read_text())['events']['measured']
    fits={event:records[event]['base60'] for event in EVENTS}
    profiles=sum([get_profiles(dataset,radii,e,fits[e]) for e in EVENTS],[])
    with (BASE/'checks/radial_x_profiles.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=profiles[0].keys());writer.writeheader();writer.writerows(profiles)

    W,H=496,354
    fig=plt.figure(figsize=(W/72,H/72),facecolor='white')
    def axis(x,y,w,h):
        return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
    def text(x,y,s,**kwargs):
        fig.text(x/W,1-y/H,s,va='top',**kwargs)
    title(fig,29,4,'Where do the COR1 maps show X-shaped contrast?')
    subtitle(fig,29,17,'60-min brightness differences  ·  model-aligned event maps')
    cols=[33,190,347]
    width=137
    titles=['A   Total brightness (tB)','B   Same tB map + fitted arms','C   Polarized (pB) + fitted arms']
    for x,heading in zip(cols,titles):
        title(fig,x,33,heading)
    ylo=np.floor(min(v['x_contrast'] for v in profiles)*10)/10
    yhi=np.ceil(max(v['x_contrast'] for v in profiles)*10)/10
    xticks=[1.6,2.,2.5,3.]
    for event,y,number in zip(EVENTS,[52,198],[9,12]):
        geos=fits[event]['geometries']
        text(cols[0],y-8,f'Event {number}',fontsize=7.5,weight='bold',color=BLUE if number==9 else ORANGE)
        for col,x in enumerate(cols):
            product='pb' if col==2 else 'total_b'
            color=ORANGE if col==2 else BLUE
            arr=dataset[f'{event}_base60_{product}']
            limit=max(abs(np.percentile(arr,[2,98])))
            ax=axis(x,y+3,width,53)
            ax.pcolormesh(radii,pa,arr.T,shading='nearest',cmap='RdBu_r',
                          vmin=-limit,vmax=limit,linewidth=.01,edgecolors='face')
            ax.set(xlim=(radii[0],radii[-1]),ylim=(-12,12),yticks=[-10,0,10],xticks=[])
            if col==0:
                ax.set_ylabel('PA offset (°)',fontsize=7,labelpad=2)
            else:
                ax.tick_params(labelleft=False)
                # Fitted arm segments use 2–8 degrees on each side in the score.
                # Draw each fitted line across the field as in the published map.
                for k,g in enumerate(geos):
                    v,s=g['vertex_radius_rsun'],g['absolute_slope_rsun_per_degree']
                    for sign in (-1,1):
                        ax.plot(v+sign*s*pa,pa,color='#15242d',lw=.53,alpha=.90)
                    ax.plot(g['nominal_radius_rsun'],0,marker='o',ms=4.8,mfc='white',mec=INK,mew=.58)
                    ax.annotate(str(k+1),(g['nominal_radius_rsun'],0),xytext=(0,4.0),
                                textcoords='offset points',ha='center',va='bottom',fontsize=7,
                                bbox=dict(boxstyle='round,pad=0.07',fc='white',ec='none',alpha=.92))
            # The two tB views have exactly the same scale. The pB maps use their own.
            if col:
                cax=axis(x+width-45,y+61,24,2.4)
                cm=plt.get_cmap('RdBu_r')
                xx=np.linspace(-limit,limit,81)
                cax.pcolormesh(xx,[0,1],((xx[1:]+xx[:-1])*.5)[None,:],
                               shading='flat',cmap=cm,norm=Normalize(-limit,limit),edgecolors='face',lw=.02)
                cax.set_axis_off()
                text(x+width-47,y+58.2,f'−{limit:.1f}',fontsize=7,ha='right',color=GRAY)
                text(x+width-19,y+58.2,f'+{limit:.1f}',fontsize=7,ha='left',color=GRAY)
            if col==0:
                text(x,y+58.4,'Normalized map contrast',color=GRAY,fontsize=7)
            profile=axis(x,y+78,width,32)
            profile.set(xlim=(radii[0],radii[-1]),ylim=(ylo,yhi),xticks=xticks)
            ticks=[tick for tick in [-.6,-.4,-.2,0,.2,.4,.6] if ylo-.001<=tick<=yhi+.001]
            profile.set_yticks(ticks)
            profile.set_yticklabels([('0' if t==0 else f'{t:.1f}').replace('-','−') for t in ticks])
            profile.spines[['right','top']].set_visible(False)
            if col==0:profile.set_ylabel('X contrast',fontsize=7,labelpad=2)
            else:profile.tick_params(labelleft=False)
            profile.axhline(0,color='#737c83',lw=.48,ls=(0,(2,2)),zorder=1)
            for k,g in enumerate(geos,1):
                rows=[r for r in profiles if r['event']==event and r['proxy']==product and r['node']==k]
                rgrid=np.array([r['trial_vertex_rsun'] for r in rows])
                curve=np.array([r['x_contrast'] for r in rows])
                peak=np.array([bool(r['positive_interior_local_max']) for r in rows])
                profile.axvspan(rgrid[0],rgrid[-1],color='#eef1f3',lw=0,zorder=0)
                profile.plot(rgrid,curve,color=color,lw=1.05,solid_capstyle='round',zorder=3)
                profile.plot(rgrid[peak],curve[peak],ls='none',marker='o',ms=4,mfc='white',
                             mec=color,mew=.95,zorder=4)
                profile.text(g['nominal_radius_rsun'],1.035,str(k),ha='center',
                             va='bottom',transform=profile.get_xaxis_transform(),fontsize=7,color=INK)
            profile.set_xlabel('Radius (R☉)',fontsize=7.4,labelpad=1.8)
    text(33,330,'Map circles and numbers mark nominal node radii. Shading shows the ±0.075 R☉ search windows.',fontsize=7.3)
    text(33,341,'Profile circles mark positive local maxima inside a window. Each profile uses the slope fitted to that node.',fontsize=7.3)
    stream=io.BytesIO()
    fig.savefig(stream,format='pdf',metadata={'Creator':None,'Producer':None,'CreationDate':None})
    doc=pymupdf.open(stream=stream.getvalue(),filetype='pdf')
    doc.set_metadata({})
    doc.del_xml_metadata()
    doc.save(BASE/'figures/fig05_event_maps_profiles.pdf',garbage=4,deflate=True,use_objstms=1,no_new_id=True)
    doc.close()
    plt.close(fig)

if __name__=='__main__':
    main()
