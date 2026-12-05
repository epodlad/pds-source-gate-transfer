"""Exploratory EUVI smooth-background peak test. See README.md for statistical conventions."""
import os
for thread_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[thread_var] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import fft, signal, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

from exploratory_task1 import verified_inputs, geometry, extract, holm

N, LONG, DT = 360, 1440, 10.0       # cadence in minutes
FS = 1000/(DT*60)                   # samples per second * 1000, i.e. mHz
FIT = np.arange(3, N//2)            # omit DC, first two bins, and real Nyquist
SEARCH = (FIT >= 20) & (FIT <= 120) # inclusive 30–180 min
TARGETS = (45, 88, 128)
SCALES = np.unique(np.round(np.r_[30*2**(np.arange(32)/12), 30, 45, 88, 128, 180],8))
SCALES = SCALES[(SCALES >= 30) & (SCALES <= 180)]
CONFIGS = list(product(("Hann","Tukey25"), (1,2)))
KFREQ = np.maximum(1.,np.arange(LONG//2+1)*N/LONG)   # flat below one cycle per record
SEED = 804091382
RESULT_LABEL = "exploratory"
BANDS = [np.flatnonzero((FIT >= a)&(FIT < b)) for a,b in
         zip([3,7,13,20,29,44,65,91,121,150],[7,13,20,29,44,65,91,121,150,180])]


def projection(mask, degree):
    # Map a complete underlying series through the observed gap mask and polynomial removal.
    G = np.eye(N)
    for i in np.flatnonzero(~mask):
        if i in (0,N-1) or not(mask[i-1] and mask[i+1]):
            raise ValueError("This reconstruction assumes isolated internal gaps")
        G[i] = 0
        G[i,[i-1,i+1]] = .5
    basis = np.polynomial.legendre.legvander(np.linspace(-1,1,N), degree)
    q = np.linalg.qr(basis)[0]
    return (np.eye(N) - q@q.T) @ G


def folded_operator(rows):
    # Expected |linear functional|² for a real stationary Gaussian process.
    spec = abs(fft.fft(rows,n=LONG,axis=-1))**2 / LONG
    out = spec[..., :LONG//2+1].copy()
    out[..., 1:-1] += spec[..., :LONG//2:-1]
    return out


def wavelet_kernels():
    omega = 2*np.pi*fft.fftfreq(2*N)
    factor = 4*np.pi/(6+np.sqrt(2+6**2))
    kernels, masks = [], []
    for period in SCALES:
        s = period/DT/factor
        daughter = np.where(omega>0, np.exp(-.5*(s*omega-6)**2), 0)
        daughter /= np.sqrt(np.mean(daughter**2))
        kernels.append(daughter)
        masks.append(np.minimum(np.arange(N), N-1-np.arange(N)) >= np.sqrt(2)*s)
    return np.array(kernels),np.array(masks)


def wavelet_fold(P, kernels, masks):
    # Coefficient operator for zero-padded data. Use only samples outside the cone of influence.
    lag = (np.arange(N)[:,None]-np.arange(N)[None,:]) % (2*N)
    out = []
    for kernel, m in zip(kernels,masks):
        op = fft.ifft(kernel)[lag[m]] @ P
        out.append(folded_operator(op).mean(axis=0))
    return np.array(out)


def wavelet_power(x, kernels, masks):
    transformed = fft.fft(x, n=2*N,axis=-1)
    result = np.empty((len(x),len(kernels)))
    for i,(kernel,mask) in enumerate(zip(kernels,masks)):
        coeff = fft.ifft(transformed*kernel,axis=-1)[:, :N][:,mask]
        result[:,i] = (coeff.real**2+coeff.imag**2).mean(axis=1)
    return result


class Background:
    """Profiled exponential Whittle fit. Fixed fine parameter grid, same fit for each draw."""
    def __init__(self, K, wave_K):
        # f is in native-bin units. The free positive normalization is fitted continuously.
        slopes = np.round(np.arange(.2,6.001,.10),2)
        knees = np.round(np.arange(-1,3.201,.10),2) # log10 crossover frequency, bin units
        ar, ap, self.labels = [0.], [1.], [("white", 0., np.nan)]
        idx = [0]
        for j, slope in enumerate(slopes):
            for knee in knees:
                ar.append(10**(slope*knee)); ap.append(1.)
                idx.append(j); self.labels.append(("mixed",slope,knee))
            ar.append(1.); ap.append(0.)
            idx.append(j); self.labels.append(("red",slope,np.nan))
        self.red = np.array(ar); self.white = np.array(ap); idx=np.array(idx)
        red_intrinsic = KFREQ[None,:]**(-slopes[:,None])
        def bank(K):
            red_folded = red_intrinsic @ K.T
            return self.red[:,None]*red_folded[idx] + self.white[:,None]*K.sum(axis=1)
        self.fourier, self.wave = bank(K),bank(wave_K)
        self.loggm = np.log(self.fourier).mean(axis=1)
        self.invnorm = np.ascontiguousarray((np.exp(self.loggm[:,None])/self.fourier).T)
        self.K = K

    def fit(self, power):
        # The profiled NLL is n * [1 + log(mean(I/B)) + mean(log(B))].
        like = power @ self.invnorm
        index = np.argmin(like,axis=1)
        scale = np.mean(power/self.fourier[index],axis=1)
        return index,scale

    def generation_spectrum(self,index,scale):
        _,slope,_ = self.labels[index]
        return scale * (self.white[index] + self.red[index]*KFREQ**-slope)

    def verify_grid(self,index,scale,power):
        # Independent continuous observed-data fit as a numerical resolution check only.
        mode,alpha,knee = self.labels[index]
        def fun(z):
            a,c = z
            shape = self.K @ (1 + (KFREQ/(10**c))**(-a))
            return np.log(np.mean(power/shape)) + np.log(shape).mean()
        start = (alpha if alpha else 2, knee if np.isfinite(knee) else (3.2 if mode=="red" else -1))
        ans = optimize.minimize(fun,start,method="L-BFGS-B",bounds=[(.05,7),(-3,5)])
        grid = np.log(scale)+self.loggm[index]
        return max(0.,float(grid-ans.fun))


def window_width(win):
    # FWHM of the squared spectral window in mHz; interpolate its first half-power crossing.
    padded = 256*N
    line = abs(fft.rfft(win,n=padded))**2 / win.sum()**2
    i = np.flatnonzero(line <= .5)[0]
    crossing = i-1 + (.5-line[i-1])/(line[i]-line[i-1])
    return 2*crossing*FS/padded


def periodogram(x,win):
    return abs(fft.rfft(x*win,axis=-1)[...,FIT])**2 * (2/(FS*np.sum(win**2)))


def peak_index(ratio, bins):
    # Search for an actual two-sided local maximum, not merely the edge of a sub-band.
    peaks = signal.find_peaks(ratio)[0]
    candidates = np.intersect1d(bins,peaks)
    if not len(candidates):
        return None
    return candidates[np.argmax(ratio[candidates])]


def half_excess_width(ratio,index):
    # Interpolate nearest crossings of the half-excess level in frequency.
    if ratio[index] <= 1:
        return (np.nan,)*3
    h=(1+ratio[index])/2
    low = np.flatnonzero(ratio[:index] <= h)
    high = np.flatnonzero(ratio[index+1:] <= h)
    if not(len(low) and len(high)):
        return (np.nan,)*3
    l,r=low[-1], high[0]+index+1
    k1=FIT[l]+(h-ratio[l])/(ratio[l+1]-ratio[l])
    k2=FIT[r-1]+(h-ratio[r-1])/(ratio[r]-ratio[r-1])
    return ((k2-k1)*1000/(N*DT*60), N*DT/k2,N*DT/k1)


def tail(null,observed):
    return (1+np.count_nonzero(null >= observed))/(len(null)+1)


def gof(r):
    # Broad mismatch diagnostic; calibrated with exactly the same fit and binning.
    return np.max(np.abs(np.stack([np.log(r[...,b].mean(axis=-1)) for b in BANDS])),axis=0)


def build_common(mask):
    freqs=np.exp(-2j*np.pi*FIT[:,None]*np.arange(N)/N)
    kernels,masks=wavelet_kernels()
    configs={}
    for degree in (1,2):
        proj=projection(mask,degree)
        wave_K=wavelet_fold(proj,kernels,masks)
        for window in ("Hann","Tukey25"):
            win = signal.windows.hann(N,sym=False) if window=="Hann" else signal.windows.tukey(N,.25,sym=False)
            K=folded_operator((freqs*win)@proj) * (2/(FS*np.sum(win**2)))
            configs[window,degree] = proj,win,Background(K,wave_K)
    return configs,kernels,masks


def init_worker(mask):
    global COMMON
    COMMON=build_common(mask)


def case(job):
    (wave,radius,path),item,count = job
    configs,kernels,masks = COMMON
    rows, curves, waves, diagnostics=[],[],[],[]
    for windex,(window,degree) in enumerate(CONFIGS):
        P,win,model = configs[window,degree]
        detrended = item["raw"][None,:]@P.T
        obs=periodogram(detrended,win)[0]
        ids,scales = model.fit(obs[None,:])
        m,scale = ids[0],scales[0]
        bg=model.fourier[m]*scale
        ratio=obs/bg
        wobs=wavelet_power(detrended,kernels,masks)[0]
        wbg=scale*model.wave[m]
        wratio=wobs/wbg
        rng=np.random.default_rng([SEED,wave,round(radius*100),int(path!="streamer"),windex])
        generator=np.sqrt(model.generation_spectrum(m,scale))
        simrat=np.empty((count,len(FIT)))
        simwave=np.empty((count,len(SCALES)))
        for start in range(0,count,96):
            end=min(start+96,count)
            white=rng.normal(size=(end-start,LONG))
            underlying=fft.irfft(fft.rfft(white,axis=-1)*generator,axis=-1)[:,:N]
            series=underlying@P.T
            periodograms=periodogram(series,win)
            ids,ss=model.fit(periodograms)
            simrat[start:end]=periodograms/(ss[:,None]*model.fourier[ids])
            simwave[start:end]=wavelet_power(series,kernels,masks)/(ss[:,None]*model.wave[ids])
        smax=simrat[:,SEARCH].max(axis=1)
        wmax=simwave.max(axis=1)
        f95,f99=np.quantile(smax,[.95,.99],method="higher")
        w95,w99=np.quantile(wmax,[.95,.99],method="higher")
        key=dict(label=RESULT_LABEL,channel_A=wave,path=path,height_Rsun=radius,window=window,trend_degree=degree)
        mode, alpha, knee=model.labels[m]
        diagnostics.append(dict(**key,mode=mode,alpha=alpha,knee_bin=(10**knee if mode=='mixed' else np.nan),
                                scale=scale,fit_gof_p=tail(gof(simrat),gof(ratio)),max_search_global_p=tail(smax,ratio[SEARCH].max()),
                                grid_nll_loss_per_bin=model.verify_grid(m,scale,obs),
                                global95_ratio=f95,global99_ratio=f99,wave_global95_ratio=w95,wave_global99_ratio=w99))
        for j,k in enumerate(FIT):
            curves.append(dict(**key,bin=k,period_min=N*DT/k,power=obs[j],background=bg[j],
                               global95=bg[j]*f95,global99=bg[j]*f99))
        for j,p in enumerate(SCALES):
            waves.append(dict(**key,period_min=p,power=wobs[j],background=wbg[j],ratio=wratio[j],
                              global95_ratio=w95,global99_ratio=w99,p_scale=tail(simwave[:,j],wratio[j]),p_global=tail(wmax,wratio[j])))
        for t in TARGETS:
            fi=np.flatnonzero((FIT/(N*DT/t)>=.90)&(FIT/(N*DT/t)<=1.10))
            wi=np.flatnonzero((t/SCALES>=.90)&(t/SCALES<=1.10))
            j=peak_index(ratio,fi)
            # If none, retain the strongest bin as a descriptive band value but flag it explicitly.
            is_peak=j is not None
            if not is_peak:
                j=fi[np.argmax(ratio[fi])]
            u=wi[np.argmax(wratio[wi])]
            width,short,long = half_excess_width(ratio,j) if is_peak else (np.nan,)*3
            exact = np.argmin(abs(FIT-N*DT/t))
            resolution = window_width(win)
            rows.append(dict(**key,target_min=t,is_local_peak=is_peak,selected_bin=FIT[j],
                             peak_bin=(FIT[j] if is_peak else np.nan),
                             peak_period_min=(N*DT/FIT[j] if is_peak else np.nan),
                             selected_bin_period_min=N*DT/FIT[j],
                             power_background=ratio[j],p_local=tail(simrat[:,j],ratio[j]),
                             p_target_band=tail(simrat[:,fi].max(axis=1),ratio[j]),p_global=tail(smax,ratio[j]),
                             global95_ratio=f95,global99_ratio=f99,FWHM_excess_mHz=width,
                             halfmax_short_min=short,halfmax_long_min=long,width_min=long-short,
                             window_FWHM_mHz=resolution,
                             width_vs_window=("below_resolution" if width<resolution else "at_or_above_resolution") if np.isfinite(width) else "unavailable",
                             nominal_bin_period_min=N*DT/FIT[exact],nominal_power_background=ratio[exact],
                             nominal_p_local=tail(simrat[:,exact],ratio[exact]),nominal_p_global=tail(smax,ratio[exact]),
                             n_simulations=count,
                             wavelet_max_period_min=SCALES[u],wavelet_ratio=wratio[u],
                             wavelet_global_p=tail(wmax,wratio[u]),wavelet_global95_ratio=w95,
                             wavelet_global99_ratio=w99,fit_gof_p=diagnostics[-1]['fit_gof_p']))
    return rows,curves,waves,diagnostics


def summarize(rows):
    df=pd.DataFrame(rows)
    keys=["channel_A","path","height_Rsun","target_min"]
    grouped=df.groupby(keys)
    checks=grouped.agg(p_all_four=("p_global","max"),bin_min=("peak_bin","min"),
                       bin_max=("peak_bin","max"),four_local_peaks=("is_local_peak","all"),
                       wavelet_p_all_four=("wavelet_global_p","max")).reset_index()
    checks["same_peak_within_two_bins"]=checks.bin_max-checks.bin_min <= 2
    checks["p_all_four_holm36"]=holm(checks.p_all_four)
    matches=checks.four_local_peaks & checks.same_peak_within_two_bins
    checks["stable95"]=np.where(matches & (checks.p_all_four<=.05),"yes","no")
    checks["stable99"]=np.where(matches & (checks.p_all_four<=.01),"yes","no")
    checks["stable95_family36"]=np.where(matches & (checks.p_all_four_holm36<=.05),"yes","no")
    return df.merge(checks,on=keys,validate="many_to_one")


def plot_spectra(curves,waves,table,out):
    reference=curves[(curves.window=="Hann")&(curves.trend_degree==1)]
    refwave=waves[(waves.window=="Hann")&(waves.trend_degree==1)]
    refpeaks=table[(table.window=="Hann")&(table.trend_degree==1)]
    for_print = [(1.15,'streamer'),(1.15,'outside_north'),(1.20,'streamer'),(1.20,'outside_north')]
    colors={"power":"#265875","background":"#242a2d","global95":"#aa551a","global99":"#933c72"}
    with PdfPages(out/"exploratory_peak_spectra.pdf") as pdf:
        for wave, kind in product((171,195),("Fourier","Morlet")):
            fig,axs=plt.subplots(2,2,figsize=(11.7,8.3),sharex=True,sharey="row")
            fig.subplots_adjust(left=.085,right=.97,bottom=.15,top=.81,hspace=.27,wspace=.10)
            fig.suptitle(f"{kind} power at 1.15 and 1.20 solar radii  ·  EUVI {wave} Å",
                         x=.085,y=.97,ha="left",fontsize=18,fontweight="bold")
            fig.text(.085,.903,"EXPLORATORY    |    STEREO-A, 11–14 January 2008    |    "+(
                "Hann window, whole-record linear trend removed" if kind=="Fourier"
                else "Time-averaged Morlet power outside the cone of influence, linear trend removed"),fontsize=10,color="#495662")
            for ax,(r,path) in zip(axs.ravel(),for_print):
                dataset=reference if kind=="Fourier" else refwave
                sub=dataset[(dataset.channel_A==wave)&(dataset.height_Rsun==r)&(dataset.path==path)&
                            dataset.period_min.between(30,180)].sort_values("period_min")
                for t in TARGETS:
                    ax.axvspan(t/1.1,t/.9,color="#efece2",lw=0)
                ax.semilogy(sub.period_min, sub.power,color=colors["power"],lw=1.35)
                ax.semilogy(sub.period_min,sub.background,color=colors["background"],lw=1.55)
                for c,patt in [("global95","--"),("global99",":")]:
                    y=sub[c] if kind=="Fourier" else sub.background*sub[c+"_ratio"]
                    ax.semilogy(sub.period_min,y,patt,color=colors[c],lw=1.7)
                if kind=="Fourier":
                    pk=refpeaks[(refpeaks.channel_A==wave)&(refpeaks.height_Rsun==r)&(refpeaks.path==path)&refpeaks.is_local_peak]
                    pts=sub[sub.bin.isin(pk.peak_bin)]
                    ax.scatter(pts.period_min,pts.power,facecolor="white",edgecolor=colors["power"],zorder=4,s=23)
                ax.set_title(("Streamer" if path=="streamer" else "Outside, north")+f"    ·    {r:.2f} "+r"$R_\odot$",loc="left",fontsize=12)
                ax.set_xlim(30,180);ax.set_xticks([30,45,65,88,105,128,150,180]);ax.grid(axis="y",alpha=.18)
            for ax in axs[-1]: ax.set_xlabel("Period [min]")
            for ax in axs[:,0]: ax.set_ylabel(r"PSD [(DN/s)$^2$/mHz]" if kind=="Fourier" else r"Average power [(DN/s)$^2$]")
            fig.legend([Line2D([],[],color=colors[c],ls=s,lw=2) for c,s in zip(colors,["-","-","--",":"])],
                       ["Measured","Fitted background","95% global","99% global"],
                       bbox_to_anchor=(.08,.88),loc="upper left",frameon=False,ncol=4,fontsize=10)
            fig.text(.085,.05,("Shading: candidate bands. Circles: local maxima selected within each band. " if kind=="Fourier"
                    else "Shading: candidate bands. Wavelet scales and adjacent time samples are correlated. ")+
                    "Thresholds allow for the complete 30–180 min search.",fontsize=9)
            pdf.savefig(fig);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,default=Path("inputs"))
    parser.add_argument("--out",type=Path,default=Path("exploratory_results"))
    parser.add_argument("--simulations",type=int,default=4095)
    parser.add_argument("--jobs",type=int,default=2)
    args=parser.parse_args()
    if args.simulations < 999: parser.error("Use at least 999 draws")
    verified_inputs(args.inputs)
    geom=geometry(args.inputs); series=extract(args.inputs,geom)
    args.out.mkdir(exist_ok=True,parents=True)
    mask=next(iter(series.values()))['measured']
    assert all(np.array_equal(item['measured'],mask) for item in series.values())
    jobs=[(key,val,args.simulations) for key,val in series.items()]
    import time
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.jobs,initializer=init_worker,initargs=(mask,)) as pool:
        results=[]
        for job,result in zip(jobs,pool.map(case,jobs)):
            results.append(result)
            print("Finished",job[0],f"({time.monotonic()-start:.1f} s)",flush=True)
    rows,curves,waves,diagnostics=[[row for r in results for row in r[i]] for i in range(4)]
    table=summarize(rows);curves=pd.DataFrame(curves); waves=pd.DataFrame(waves); diagnostics=pd.DataFrame(diagnostics)
    for name,dataset in [("exploratory_peak_table",table),("exploratory_fourier_curves",curves),
                         ("exploratory_wavelet_curves",waves),("exploratory_fit_diagnostics",diagnostics)]:
        dataset.to_csv(args.out/(name+".csv"),index=False,float_format="%.11g")
    plot_spectra(curves,waves,table,args.out)


if __name__=="__main__":
    main()
