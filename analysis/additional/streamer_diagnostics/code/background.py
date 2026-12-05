"""LOS sensitivity: subtract the mean of two displaced strips before forming the ratio."""
from temperature import intensity,dat,out
from scipy.io import readsav
import numpy as np
import pandas as pd
trace=np.loadtxt(dat/'path_171.csv',delimiter=',',skiprows=1)
res={}
for w in (171,195):
    strips=[]
    for shift in (-7.5,0,7.5):
        tr=trace.copy();tr[:,1]+=shift
        y,t,r=intensity(w,tr,2.5);strips.append(y)
    res[w]=(strips[1]-(strips[0]+strips[2])/2,t)
a,t=res[171];b,u=res[195];j=np.argmin(abs(t[:,None]-u[None,:]),axis=1)
ok=(a>0)&(b[j]>0)
ratio=np.divide(b[j],a,out=np.full_like(a,np.nan),where=ok)
d=readsav(str(dat/'ahead_sre_chianti2_fludra_chianti_003.geny')).p0[0]
temp=d.TEMP.astype(float)/1e6;use=(temp>.88)&(temp<2.01);response=(d.ELEC[1,1]/d.ELEC[0,1])[use]
T=np.exp(np.interp(np.log(ratio),np.log(response),np.log(temp[use]),left=np.nan,right=np.nan))
pd.DataFrame([dict(n=ok.size,both_positive=ok.sum(),valid_T=np.isfinite(T).sum(),T16=np.nanpercentile(T,16),T50=np.nanmedian(T),T84=np.nanpercentile(T,84))]).to_csv(out/'background_sensitivity.csv',index=False)
# Resample synchronous time blocks across radii and treatments. Intervals measure
# sampling variation of the median within the 60 h observation.
total=pd.read_csv(out/'temperature_samples.csv').chianti2_fludra.to_numpy().reshape(len(t),len(r))
rnd=np.random.default_rng(80409)
boots={}
for block in (12,24):
    count=int(np.ceil(len(t)/block))
    starts=rnd.integers(0,len(t)-block+1,(5000,count))
    boots[block]=(starts[:,:,None]+np.arange(block)).reshape(-1,count*block)[:,:len(t)]
rows=[]
for target in (1.10,1.15,1.20):
    j=np.argmin(abs(r-target))
    for label,series in [('total',total[:,j]),('flank_subtracted',T[:,j])]:
        lo,median,hi=np.nanpercentile(series,[16,50,84])
        bounds=[]
        for block,indices in boots.items():
            medians=np.nanmedian(series[indices],axis=1)
            bounds.extend(np.nanpercentile(medians,[2.5,97.5]))
        mask=np.isfinite(T[:,j])
        rows.append([target,label,len(t),int(np.isfinite(series).sum()),int(ok[:,j].sum()),lo,median,hi,*bounds,np.nanmedian(total[mask,j])])
pd.DataFrame(rows,columns='radius treatment N n_valid n_flank_positive T16 T50 T84 boot95low_2h boot95high_2h boot95low_4h boot95high_4h T50_total_same_subset'.split()).to_csv(out/'temperature_by_radius.csv',index=False)
