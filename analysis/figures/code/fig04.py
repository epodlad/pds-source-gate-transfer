"""Preserve submitted cutoff and height-ratio coordinates and archived Fourier bins."""
from style import *
from scipy.constants import Boltzmann, proton_mass

def main():
    f=sheet(478,277)
    title(f,5,3,'A   Where does the cutoff fall?');title(f,250,3,'B   Does the power ratio vary with height?')
    subtitle(f,5,16,'Radial field  ·  1.15 R☉ reference height')
    subtitle(f,278,16,'EUVI 171 Å  ·  wide strip (±2.5°)')
    a=axat(f,32,31,140,73);frame(a);a.set(ylim=(70,140),xlim=(1.10,1.20),yticks=[70,90,110,130],xticks=[1.10,1.15,1.20],ylabel='Period (min)',xlabel='Projected radius (R☉)')
    a.axvline(1.15,color='#b5b8bc',lw=.6)
    # Sample the analytic curves at the vertices retained in the published drawing.
    curves = [(1.0, .0324), (1.37, .0300), (1.57, .0288)]
    for (temperature, step),ls,desc,shift in zip(curves,['--','-',':'],['1.0 MK, ref.','1.37 MK, total','1.57 MK, flank-sub.'],[-2,0,3]):
        xx = np.append(np.arange(1.10, 1.20, step), 1.20)
        gamma = 5 / 3
        sound_speed = np.sqrt(gamma * Boltzmann * temperature * 1e6 / (.6 * proton_mass))
        yy = 4 * np.pi * sound_speed / (gamma * (274 / xx**2)) / 60
        a.plot(xx,yy,ls=ls,c=GRAY,lw=1)
        a.annotate(desc,(xx[-1],yy[-1]),xytext=(3,shift),textcoords='offset points',size=7.0,va='center',color=GRAY,annotation_clip=False)
    for val,col,lab,align,xx in [(87.6,BLUE,'87.6  wide','left',1.101),(128.2,ORANGE,'128.2  narrow','left',1.101)]:
        a.axhline(val,color=col,lw=.75,ls=(0,(3,2)))
        a.text(xx,val+1.4,lab,color=col,ha=align,va='bottom',fontsize=7.2,bbox=dict(fc='white',ec='none',pad=.2))
    label(f,5,134,'Wide and narrow: measured periods in minutes.',size=7.3,color=GRAY)
    b=axat(f,277,31,133,73);frame(b);b.set(xlim=(1.108,1.192),ylim=(0,2.1),xticks=[1.11,1.15,1.19],yticks=[0,1,2],xlabel='Projected radius (R☉)',ylabel='Power ratio P(88–90 min)\n/ P(128.6 min)')
    b.yaxis.label.set_size(7.2)
    b.axhline(1,ls='--',c=GRAY,lw=.6)
    ratios = rows('height_power_ratio.csv')
    xs = [float(row['radius_rsun']) for row in ratios]
    for field,lab,col,marker,dy in zip(['four_segments','whole_series'],['Four 15-h\nsegments','One 60-h\nseries'],[INK,GRAY],['o','s'],[8,-5]):
        values = [float(row[field]) for row in ratios]
        b.plot(xs,values,color=col,ls='-' if marker=='o' else '--',marker=marker,ms=2.6)
        b.annotate(lab,(1.19,values[-1]),xytext=(5,dy),textcoords='offset points',va='center',color=col,fontsize=7.2)
    label(f,250,134,'Dashed horizontal line: equal power.',size=7.3,color=GRAY)
    data=rows('fig3_power_spectra.csv'); archive=rows('stroke_171_spectra.csv')
    pr=np.array([float(r['period_min']) for r in data]); band=(pr>=80)&(pr<=130)
    for i,(tag,col,cap) in enumerate([('strip',BLUE,'C   Wide-strip spectrum'),('narrow',ORANGE,'D   Narrow-path spectrum')]):
        x=32+239*i;a=axat(f,x,181,187,57);frame(a);title(f,5+239*i,149,cap)
        matches=[];sel=(pr>=30)&(pr<=180)
        for k,r in enumerate([q for q in archive if q['method']==tag]):
            y=np.array([float(v[f'{tag}_{k}']) for v in data]);idx=np.flatnonzero(band)[np.argmax(y[band])];assert np.isclose(pr[idx],float(r['peak_min']));matches.append(round(pr[idx],1))
            if k==0:curve=y;imax=idx
        period=pr[imax];assert round(period,1)==[87.6,128.2][i]
        subtitle(f,5+239*i,162,f'{period:.1f} min at {matches.count(round(period,1))} of 9 path positions',color=col)
        a.axvspan(80,130,color=PALE);a.plot(pr[sel],curve[sel],c=col,lw=.95,marker='.',ms=2.3)
        a.plot(period,curve[imax],'o',ms=4.8,mfc='white',mec=col,mew=1.05)
        a.annotate(f'{period:.1f} min',(period,curve[imax]),xytext=(4,13),textcoords='offset points',size=7.5,color=col,weight='bold',arrowprops=dict(arrowstyle='-',lw=.55,color=col))
        a.set(xlim=(30,180),ylim=(0,[30,100][i]),xticks=[40,80,100,130,160],xlabel='Period (min)')
        a.set_yticks([0,10,20,30] if i == 0 else [0,50,100])
        if not i:a.set_ylabel('Power density¹')
    label(f,6,265,'¹ (DN s⁻¹)² min.  Circles: largest Fourier bin inside the shaded 80–130 min band.',size=7.4)
    save(f,'fig04_cutoff_spectra.pdf')
if __name__=='__main__':main()
