import numpy as np,sys
exec(open('phase_test.py').read().split("rng=np.random")[0])
rng=np.random.default_rng(2)
for rref in [3.0,3.2]:
    i=np.argmin(abs(r-rref)); x=detrend(S[:,i])
    for band in [(70,140)]:
        ph=band_phase(x,*band); st=Rstat(ph,ev,np.array([0,-15,15]))
        print(rref,band,[round(s[0],3) for s in st])
        null=[Rstat(np.roll(ph,rng.integers(24,n-24)),ev,np.array([0]))[0][0] for _ in range(2000)]
        print(' p at 0:',(1+(np.array(null)>=st[0][0]).sum())/2001)
