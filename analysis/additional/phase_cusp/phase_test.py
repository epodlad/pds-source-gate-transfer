import numpy as np, sys, json
z=np.load(sys.argv[1]); tb=z['total_b'].astype(float); m=z['minutes']; r=z['radii']; pa=z['pa']
ev_utc=['2008-01-11T14:37:30Z','2008-01-12T05:07:30Z','2008-01-12T11:37:30Z','2008-01-12T22:07:30Z','2008-01-13T01:07:30Z','2008-01-13T05:37:30Z','2008-01-13T10:07:30Z','2008-01-13T14:37:30Z','2008-01-13T15:37:30Z','2008-01-13T17:07:30Z','2008-01-13T19:37:30Z','2008-01-13T21:37:30Z']
def tmin(s):
    d=int(s[8:10]);h=int(s[11:13]);mi=int(s[14:16]);se=int(s[17:19]); return (d-11)*1440+h*60+mi+se/60
ev=np.array([tmin(s) for s in ev_utc])
sel=(pa>=177)&(pa<=183)
S=np.nanmean(tb[:,:,sel],2)          # t x r
dt=15.0; n=len(m)
def detrend(x,win=360):
    k=int(win/dt); k+= (k+1)%2
    pad=np.pad(x,k//2,mode='reflect'); rm=np.convolve(pad,np.ones(k)/k,'valid')
    return x/rm-1
def band_phase(x,pmin,pmax):
    X=np.fft.rfft(x*np.hanning(len(x))); f=np.fft.rfftfreq(len(x),dt)
    keep=(f>=1/pmax)&(f<=1/pmin); X[~keep]=0
    a=np.fft.irfft(X,len(x)); # analytic signal
    Xa=np.fft.fft(a); h=np.zeros(len(a)); h[0]=1; h[1:len(a)//2]=2; 
    if len(a)%2==0: h[len(a)//2]=1
    an=np.fft.ifft(Xa*h); return np.angle(an)
def Rstat(ph,times,delays):
    out=[]
    for D in delays:
        tt=times-D; ok=(tt>m[0]+60)&(tt<m[-1]-60)
        idx=np.interp(tt[ok],m,np.arange(n))
        p=np.angle(np.exp(1j*ph))[np.round(idx).astype(int)]
        out.append((abs(np.mean(np.exp(1j*p))),ok.sum()))
    return out
rng=np.random.default_rng(1)
delays=np.arange(0,361,15)
res={}
for rref in [1.80,2.00,2.25,2.50,2.75]:
    i=np.argmin(abs(r-rref)); x=detrend(S[:,i])
    for band in [(70,140),(80,130)]:
        ph=band_phase(x,*band)
        st=Rstat(ph,ev,delays); Rs=np.array([s[0] for s in st]); j=int(np.argmax(Rs))
        # surrogates: circular shift of the reference series by random offsets >= 6h
        null=[]
        for _ in range(2000):
            sh=rng.integers(24,n-24); phs=np.roll(ph,sh)
            null.append(max(s[0] for s in Rstat(phs,ev,delays)))
        null=np.array(null); p=(1+(null>=Rs[j]).sum())/(1+len(null))
        # local p at physically expected delay window
        res[f'{rref}_{band}']=dict(Rmax=round(float(Rs[j]),3),best_delay_min=int(delays[j]),n=int(st[j][1]),p_global=round(float(p),3),R_curve=[round(float(v),2) for v in Rs])
        print(rref,band,'Rmax',round(Rs[j],3),'delay',delays[j],'p_global',round(p,3))
out = sys.argv[2] if len(sys.argv) > 2 else 'results.json'
json.dump(res,open(out,'w'),indent=1)
