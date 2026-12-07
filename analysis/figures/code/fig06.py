"""Weighted timing probabilities and counts from the frozen width-test output."""
from style import *

def main():
    s=json.loads((ROOT.parents[1]/'data/spatial_expanding_results.json').read_text())
    grid=record('sequence_grid.json')
    assert grid['offsets_min']==list(range(-60,61,15)) and grid['anchor_jitter_min']==[-15,0,15]
    assert grid['speed_range_km_s']==[25,300]
    laws=['fixed','spherical','measured']; reps=['bff','base60','nrgf60']
    names=['BFF','base-60','NRGF-60'];pos=[0,1,2,4,5,6];f=sheet(240,308)
    for yy,head,field in [(3,'A   Do nodes brighten in outward order?','p_outward_order'),
            (108,'B   Are all outward speeds 25–300 km s⁻¹?','p_transport_25_300')]:
        title(f,3,yy,head)
        for k,(law,txt) in enumerate(zip(laws,['Fixed','Width ∝ r','Measured'])):
            left=66+k*59
            label(f,left+20,yy+13,txt,ha='center',size=7.3,weight='bold')
            ax=axat(f,left,yy+26,42,52);frame(ax)
            ax.set(xlim=(-.035,1.035),ylim=(6.55,-.55),xticks=[0,.5,1],xticklabels=['0','.5','1'],yticks=[])
            ax.spines['left'].set_visible(False)
            for y in pos:ax.axhline(y,color='#dfe3e5',lw=.48,zorder=0)
            ax.axvline(.5,ls=(0,(2,2)),lw=.55,color='#a4aaad',zorder=0)
            for en,event,col in [(0,'event9',BLUE),(1,'event12',ORANGE)]:
                for j,rep in enumerate(reps):
                    y=pos[en*3+j];v=s['events'][law][event][rep][field];assert 0<=v<=1
                    ax.plot(v,y,'o' if en==0 else 'D',ms=3.6,c=col,mew=.5)
                    if k==0:
                        ax.text(-.09,y,names[j],transform=ax.get_yaxis_transform(),ha='right',va='center',size=7)
            if k==0:
                for en,col in [(0,BLUE),(1,ORANGE)]:
                    label(f,2,yy+27+(en*29.3),f'Event\n{[9,12][en]}',size=7.0,color=col,weight='bold')
        label(f,147,yy+89,'Probability across node-time combinations',ha='center',size=7.2)
    title(f,3,212,'C   How often do shifted pairs match?')
    for k,(law,txt) in enumerate(zip(laws,['Fixed','Width ∝ r','Measured'])):
        left=66+k*59;label(f,left+20,225,txt,ha='center',size=7.3,weight='bold')
        ax=axat(f,left,238,42,38);frame(ax)
        ax.set(xlim=(-.012,.202),ylim=(3.5,-.5),xticks=[0,.1,.2],xticklabels=['0','.1','.2'],yticks=[])
        ax.spines['left'].set_visible(False);ax.axvline(.05,ls=(0,(2,2)),color='#92989b',lw=.55)
        pair=s['pair_null'][law];count=pair['primary_pair_exceedances']
        assert count==[0,0,2][k] and np.isclose(pair['primary_pair_p_raw'],(count+1)/132)
        for j,(nm,v) in enumerate(zip(names+['≥2 of 3'],[pair['representations'][r]['p_raw'] for r in reps]+[pair['primary_pair_p_raw']])):
            ax.axhline(j,lw=.45,c='#dfe3e5',zorder=0)
            ax.plot(v,j,'D' if j==3 else 'o',ms=3.8,mfc=INK if j==3 else 'white',mec=INK,mew=.7)
            if k==0:ax.text(-.09,j,nm,transform=ax.get_yaxis_transform(),ha='right',va='center',size=7)
        label(f,left+20,293,f'{count}/131',ha='center',size=7.5,weight='bold',bbox=dict(boxstyle='round,pad=.2',fc='white',ec=GRAY,lw=.55))
    label(f,4,280,'Raw p',size=7.2);label(f,4,293,'Matched pairs',size=7.1)
    save(f,'fig06_width_tests.pdf')
if __name__=='__main__':main()
