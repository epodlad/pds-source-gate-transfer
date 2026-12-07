"""Plot the measured frames and two separately sourced sets of timing marks."""
from pathlib import Path
import json
import io
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patheffects as effects
import pymupdf

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7.2,"axes.labelsize":7.2,
                     "xtick.labelsize":6.8,"ytick.labelsize":6.8,"pdf.fonttype":42,
                     "axes.linewidth":.55,"xtick.major.size":2.5,"ytick.major.size":2.5})


def draw():
    inputs = HERE/"inputs"
    out = HERE/"results"
    marks = json.loads((inputs/"anchors.json").read_text())
    res = json.loads((out/"result.json").read_text())
    with np.load(inputs/"native_maps.npz") as data:
        utc, radius = data["utc"], data["radius"]
        take = (utc >= np.datetime64(res["first_utc"])) & (utc <= np.datetime64(res["last_utc"]))
        maps = [data[k][take] for k in ("tb","pb")]
        hrs = (utc[take] - np.datetime64("2008-01-13")) / np.timedelta64(1,"h")
    def hour(stamps):
        times = np.asarray([s.removesuffix("Z") for s in stamps],dtype="datetime64[ms]")
        return (times-np.datetime64("2008-01-13"))/np.timedelta64(1,"h")
    radii = np.array(marks["nodes"])
    x1 = hour([m["utc"] for m in marks["native_maxima"]])
    x2 = hour(marks["bff_utc"])
    W,H = 478,314
    fig = plt.figure(figsize=(W/72,H/72),facecolor="white")
    def txt(x,y,text,**kw):
        fig.text(x/W,1-y/H,text,va="top",**kw)
    def axes(x,y,w,h):
        return fig.add_axes((x/W,1-(y+h)/H,w/W,h/H))
    txt(8,4,"Does brightness travel between the nodes of event 9?",size=9)
    txt(8,18,"STEREO-A / COR1  ·  13 January 2008  ·  28 native frames  ·  15 min cadence",size=7,color="#505c63")
    for j,(values,caption) in enumerate(zip(maps,("Total-brightness proxy (tB)","Polarized-brightness proxy (pB)"))):
        y = 41+112*j
        txt(9,y-9,"AB"[j],size=8,weight="bold")
        txt(23,y-9,caption,size=8)
        ax = axes(43,y+4,381,87)
        heat = ax.pcolormesh(hrs,radius,values.T,cmap="RdBu_r",vmin=-3,vmax=3,
                             shading="nearest",rasterized=True)
        for k,r in enumerate(radii):
            ax.axhline(r,color="#202629",alpha=.7,lw=.43,ls=(0,(2.3,2)))
            ax.text(1.012,r,str(k+1),transform=ax.get_yaxis_transform(),ha="left",va="center",size=6.8)
        trial = res["chain"]["joint"]
        start = hrs[0]+trial["start_offset_min"]/60
        ax.plot([start,start+trial["transit_min"]/60],radii[[0,-1]],
                color="#59436f",lw=.85,ls=(0,(4,2)),path_effects=[effects.withStroke(linewidth=1.5,foreground="white")])
        for x,m,col in [(x1,"o","#17202a"),(x2,"D","#135c53")]:
            ax.plot(x,radii,ls="none",marker=m,ms=5.0,mew=1.05,mfc="white",mec=col)
        ax.set(ylim=(radius[0]-.0125,radius[-1]+.0125),yticks=[1.6,2.,2.4,2.8,3.],
               xticks=np.arange(9,16),ylabel="Radius (R☉)")
        ax.tick_params(pad=2)
        if j:ax.set_xlabel("13 January 2008 (UT)",labelpad=2);ax.set_xticklabels([f"{t:02d}:00" for t in range(9,16)])
        else:ax.tick_params(labelbottom=False)
    bar=fig.colorbar(heat,cax=axes(442,45,6,199),ticks=[-3,-2,-1,0,1,2,3],extend="both")
    bar.ax.tick_params(labelsize=6.8,pad=2)
    legend=[Line2D([],[],marker=m,markerfacecolor="white",markeredgecolor=c,linestyle="none",markersize=5)
            for m,c in [("o","#17202a"),("D","#135c53")]]
    legend.append(Line2D([],[],color="#59436f",dashes=(4,2),linewidth=.85))
    fig.legend(legend,["Native-frame X maximum","Frozen BFF time","Best joint trial path"],
               bbox_to_anchor=(.08,.12),loc="center left",ncol=3,fontsize=7.1,frameon=False,
               handlelength=1.75,handletextpad=.45,columnspacing=1.5,borderaxespad=0)
    txt(9,290,"Color: 60 min brightness change / robust temporal scale. Dashed horizontal lines mark nodes 1–4.",size=7)
    txt(9,302,"The inclined line marks the highest-scoring full-chain trial in this window.",size=7,color="#505c63")
    buf=io.BytesIO()
    fig.savefig(buf,format="pdf",dpi=300,metadata={"Creator":None,"Producer":None,"CreationDate":None})
    plt.close(fig)
    with pymupdf.open("pdf",buf.getvalue()) as pdf:
        pdf.set_metadata({});pdf.del_xml_metadata()
        pdf.save(out/"event9_node_passage.pdf",garbage=4,deflate=True,no_new_id=True)


if __name__=="__main__":
    draw()
