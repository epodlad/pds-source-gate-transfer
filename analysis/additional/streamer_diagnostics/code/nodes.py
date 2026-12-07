"""Extend archived propagation-aligned coherent X-template curves. Run from x41."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'work/replica'))
import analyze_node_activation_order_20080113 as node
x=node.x2d
x.CUBE_FILE=base/'input/cor1a_level0_fitpol_sector_15min.npz'
x.MAPS_FILE=base/'input/maps.npz'

def contrasts(images, radii, target, indices):
    def sample(pos):
        lo=np.clip(np.searchsorted(radii,pos,side='right')-1,0,len(radii)-2)
        weight=(pos-radii[lo])/(radii[lo+1]-radii[lo])
        result=images[:,lo,indices]*(1-weight)+images[:,lo+1,indices]*weight
        result[:,(pos<radii[0])|(pos>radii[-1])]=np.nan
        return result
    v=sample(target)-0.5*(sample(target+x.SIDEBAND_RSUN)+sample(target-x.SIDEBAND_RSUN))
    ok=np.isfinite(v).sum(axis=1)
    return np.divide(np.nansum(v,axis=1),ok,out=np.full(len(ok),np.nan),where=ok>=x.MIN_ARM_SAMPLES)

def projectors(t,periods):
    baseline=np.column_stack((np.ones(len(t)),t))
    q=np.linalg.qr(baseline)[0]
    result=[]
    for period in periods:
        phase=2*np.pi*t/period
        basis=np.column_stack((np.cos(phase),np.sin(phase)))
        u,s,_=np.linalg.svd(basis-q@(q.T@basis),full_matrices=False)
        result.append(u[:,s>1.e-8])
    return q,result

def main():
    grid,radii,anchors,products=node.prepare_inputs()
    archive=np.load(base/'input/pds_20080113_node_activation_curves.npz')
    offsets=np.arange(-210,211,15)
    delta=np.arange(len(offsets))-14
    periods=np.r_[30.,np.arange(38,53,.25),np.arange(76,105,.25),np.arange(105,136,.25)]
    q,project=projectors(offsets,periods)
    arms=np.flatnonzero(x.ARM_MASK)
    summaries=[]; curves=[]
    for event,settings in node.CANDIDATES.items():
        anchor=anchors[settings['event_index']]
        model=node.phase.model_from_dict(settings['model'],radii)
        centers=np.arange(np.ceil((grid[0]-anchor)/15),np.floor((grid[-1]-anchor)/15)+1)*15+anchor
        ei=np.argmin(abs(centers-anchor))
        for rep,product in products.items():
            aligned={k:np.array([x.aligned_slice(im,grid,t,model.tau) for t in centers]) for k,im in product.items()}
            for n,r in enumerate(settings['nodes']):
                templates=[]
                for vertex in r+x.VERTEX_OFFSETS:
                    for slope in x.SLOPES:
                        waves=[contrasts(im,radii,vertex+sign*slope*x.PA_OFFSETS[arms],arms) for im in aligned.values() for sign in [-1,1]]
                        templates.append(np.minimum.reduce(waves))
                templates=np.asarray(templates)
                uses=[]; series=[]
                for idx in range(14,len(centers)-14):
                    if not np.isfinite(templates[:,idx]).any():continue
                    best=np.nanargmax(templates[:,idx])
                    y=templates[best,idx+delta]
                    if np.all(np.isfinite(y)):
                        uses.append(idx);series.append(y)
                iy=uses.index(ei)
                ys=np.array(series)
                y=ys[iy]
                orig=archive[f'{event}_{rep}_coherent'][n]
                err=np.max(abs(y[11:18]-orig))
                if err>1.e-6: raise RuntimeError((event,rep,r,err))
                for dt,val in zip(offsets,y):curves.append((event,rep,r,dt,val))
                ys-=ys@q@q.T
                power=np.stack([np.sum((ys@p)**2,axis=1)/np.sum(ys**2,axis=1) for p in project],axis=1)
                # Exclude any control window that overlaps the target window, also use the same template optimization at every center.
                ctrl=abs(centers[np.array(uses)]-anchor)>420
                for pl,ph in [(30,30),(38,52.75),(76,104.75),(105,135.75)]:
                    mask=(periods>=pl)&(periods<=ph)
                    score=power[:,mask].max(axis=1)
                    best=periods[mask][power[iy,mask].argmax()]
                    k=int(np.sum(score[ctrl]>=score[iy]));N=int(ctrl.sum())
                    summaries.append((event,rep,r,pl,ph,best,score[iy],k,N,(k+1)/(N+1),err))
    out=base/'results'
    df=pd.DataFrame(summaries,columns='event rep radius lo hi best_period_min partial_R2 k N p_rank central_max_abs_err'.split())
    df['p_bonferroni']=np.minimum(1,df.p_rank*len(df))
    df.to_csv(out/'node_spectra.csv',index=False)
    pd.DataFrame(curves,columns='event rep radius offset_min coherent_contrast'.split()).to_csv(out/'extended_nodes.csv',index=False)
if __name__=='__main__':main()
