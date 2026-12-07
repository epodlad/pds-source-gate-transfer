"""STEREO-A/S1 two-filter colour temperature on the common archived 171 path."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.io import readsav
base=Path(__file__).resolve().parents[1]; dat=base/'input'; out=base/'results'
def readflat(wave):
    raw=(dat/f'20060823_wav{wave}_fCeuA.fts').read_bytes()
    for off in range(0,len(raw),80):
        if raw[off:off+8].strip()==b'END':break
    if b'BSCALE' in raw[:off] or b'BZERO' in raw[:off]:raise ValueError('Unexpected flat scaling')
    flat=np.frombuffer(raw,offset=(off+80+2879)//2880*2880,count=2150**2,dtype='>i2').reshape(2150,2150)
    return flat[:2048,50:2098].T[::-1,::-1]
def intensity(w,trace,half_width=2.5):
    a=np.load(dat/f'euvi{w}_east_limb_diagnostic.npz')
    rad=a['radius_rsun']; use=(rad>=1.10-1e-7)&(rad<=1.20+1e-7);rad=rad[use]
    pa=a['archived_code_angle_deg']; path=np.interp(rad,trace[:,0],trace[:,1])
    # Mean on identical +/-2.5 degree ribbon on the native 0.5 degree angular grid.
    # Include only native cube samples whose center falls inside the requested strip.
    keep=abs(pa[None,:]-path[:,None])<=half_width+1e-9
    ii,jj=np.where(keep); angle=np.deg2rad(90-pa[jj])
    flats=readflat(w);stack=a['intensity_dn_per_s'][:,use,:]
    vals=[]; times=[]
    for i,n in enumerate(a['filename']):
        h=json.loads((dat/'headers'/(n+'.json')).read_text())
        assert h['FILTER']=='S1' and int(h['NMISSING'])==0 and int(h['RECTROTA'])==6
        assert all(float(h[k])==1 for k in ['IPSUM','SUMMED','N_IMAGES'])
        s=h['IP_00_19'].rjust(60)
        ops=[int(s[k:k+3]) for k in range(0,60,3)]
        assert set(ops)<={0,1,41,76,95,106} and ops.count(1)==int(h['DIV2CORR']=='T')
        scale=np.pi/648000
        rho=rad[ii]*float(h['RSUN'])*scale
        lon=rho*np.sin(angle);lat=rho*np.cos(angle)
        uv=np.array([np.tan(lon)/scale/float(h['CDELT1']),np.tan(lat)/np.cos(lon)/scale/float(h['CDELT2'])])
        pc=np.array([[float(h[f'PC{j}_{k}']) for k in [1,2]] for j in [1,2]])
        x,y=np.linalg.solve(pc,uv)+np.array([[float(h['CRPIX1'])-1],[float(h['CRPIX2'])-1]])
        # Test all four pixels that contributed to each bilinear sample.
        for dx in [0,1]:
            for dy in [0,1]:
                if not np.all(flats[y.astype(int)+dy,x.astype(int)+dx]==1):
                    raise ValueError('Flat varies within ribbon: use native FITS')
        dn=stack[i].astype(float)-float(h['BIASMEAN'])/float(h['EXPTIME'])
        row=np.array([np.mean(v[m]) for v,m in zip(dn,keep)])
        vals.append(row);times.append(a['time_utc'][i])
    return np.array(vals),np.array(times,dtype='datetime64[ms]'),rad
def main():
    trace=np.loadtxt(dat/'path_171.csv',delimiter=',',skiprows=1)
    a,t,r=intensity(171,trace);b,u,r2=intensity(195,trace)
    delta=(u[None,:]-t[:,None])/np.timedelta64(1,'s')
    ix=np.argmin(abs(delta),axis=1);dt=delta[np.arange(len(ix)),ix]
    good=abs(dt)<=300
    assert len(set(ix[good]))==sum(good)
    ratio=b[ix[good]]/a[good]
    assert np.all(a[good]>0) and np.all(b[ix[good]]>0)
    details=pd.DataFrame(dict(time_171=np.repeat(t[good],len(r)),time_195=np.repeat(u[ix[good]],len(r)),radius=np.tile(r,sum(good)),ratio=ratio.ravel()))
    rows=[]
    for f in sorted(dat.glob('ahead_sre_chianti*_003.geny')):
        d=readsav(str(f)).p0[0]
        assert d.WAVELNTH[0,1]==171 and d.WAVELNTH[1,1]==195 and d.FILTER[0,1]==b'S1'
        temp=d.TEMP.astype(float)/1e6
        resp=d.ELEC[1,1].astype(float)/d.ELEC[0,1]
        use=(temp>=.88)&(temp<=2.01)
        x=resp[use]; y=np.log(temp[use])
        if not np.all(np.diff(x)>0):raise ValueError('Ambiguous selected response branch')
        T=np.exp(np.interp(np.log(ratio),np.log(x),y,left=np.nan,right=np.nan))
        tag=f.stem.replace('ahead_sre_','').replace('_chianti_003','')
        details[tag]=T.ravel()
        quant=lambda z:np.nanpercentile(z,[16,50,84]).tolist()
        rmed=np.nanmedian(T,axis=0)
        crossings=sum(((ratio>=min(a,b))&(ratio<max(a,b))).astype(int) for a,b in zip(resp,resp[1:]))
        rows.append((tag,sum(good),len(r),np.max(abs(dt[good])),np.nanmedian(ratio),*quant(T),*quant(np.nanmedian(T,axis=1)),np.min(rmed),np.max(rmed),np.isfinite(T).mean(),np.mean(crossings>1)))
    pd.DataFrame(rows,columns='model pairs radii max_pair_s ratio_median T16 T50 T84 tmedian16 tmedian50 tmedian84 rmedian_min rmedian_max valid_fraction multiple_roots_full_grid'.split()).to_csv(out/'temperature_summary.csv',index=False)
    details.to_csv(out/'temperature_samples.csv',index=False)
if __name__=='__main__':main()
