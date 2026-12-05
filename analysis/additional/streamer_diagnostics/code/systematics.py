"""Sensitivity of temperature to a common-aperture change and an assumed relative-response scaling."""
from temperature import intensity,base,dat,out
from scipy.io import readsav
import numpy as np
import pandas as pd
tr=np.loadtxt(dat/'path_171.csv',delimiter=',',skiprows=1)
s=readsav(str(dat/'ahead_sre_chianti2_fludra_chianti_003.geny')).p0[0]
temp=s.TEMP.astype(float)/1e6;use=(temp>=.88)&(temp<=2.01);resp=(s.ELEC[1,1]/s.ELEC[0,1])[use]
rows=[]
for width in (1.5,2.5,3.5):
    a,t,r=intensity(171,tr,width);b,u,r2=intensity(195,tr,width)
    ix=np.argmin(abs(t[:,None]-u[None,:]),axis=1)
    for factor in ([.8,1,1.2] if width==2.5 else [1]):
        ratio=b[ix]/a/factor
        T=np.exp(np.interp(np.log(ratio),np.log(resp),np.log(temp[use]),left=np.nan,right=np.nan))
        rows.append((width,factor,*np.nanpercentile(T,[16,50,84]),np.isfinite(T).mean()))
pd.DataFrame(rows,columns='halfwidth_deg response_ratio_factor T16 T50 T84 valid'.split()).to_csv(out/'temperature_sensitivity.csv',index=False)
