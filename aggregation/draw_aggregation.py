"""Render the aggregation panels from the experiment tables."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

root=Path(__file__).resolve().parent / "build"
def read(name):
    with (root/name).open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))
swap={(r["method"],r["population"]):float(r["cases"]) for r in read("swap.csv")}
table={(r["vaccine"], r["D"]+r["W"]+r["G"]):r for r in read("contrasts.csv")
       if r["method"]=="rollout" and r["herd_off"]=="False"}
assert len(table)==24
products=["PCV10-GSK","PCV13","PCV10-SII"]
def values(key,bits):
    return np.array([float(table[p,bits][key]) for p in products])
ink="#172e40"
blue="#176394"
rust="#b34b23"
teal="#087969"
grid="#d6e0e5"
mpl.rcParams.update({"font.family":"Arial","font.size":8,"pdf.fonttype":42,"text.color":ink,
                     "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink})
fig=plt.figure(figsize=(6.50,4.45))
def panel(x,y,title):
    fig.text(x,y,title,fontsize=9.3,weight="bold")
def axis(rect,lim,ticks,label):
    ax=fig.add_axes(rect)
    ax.set_xlim(*lim)
    ax.set_xticks(ticks)
    ax.set_xlabel(label,labelpad=3)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color=grid,lw=.55)
    ax.tick_params(length=0,pad=3,labelsize=7.8)
    return ax
panel(.012,.955,"A   One-month episode predictions")
panel(.525,.955,"B   Full programme (111)")
panel(.012,.445,"C   QALY gain error by mechanism (%)")
panel(.525,.445,"D   Net savings error changes sign")
a=axis([.119,.622,.34,.25],(88,112),[90,95,100,105,110],"Expected episodes per 50,000 children")
a.set_ylim(-.5,2.5)
a.set_yticks([2,1,0],["Joint A","Joint B","Pooled"])
for y,(method,group) in enumerate([("eligible","A"),("structured","B"),("structured","A")]):
    v=swap[method,group]
    a.scatter(v,y,s=28,c=rust if y==0 else blue,marker="D" if y==0 else "o")
    a.text(v+1.05,y,f"{v:.2f}",va="center",fontsize=8)
b=axis([.658,.622,.315,.25],(-11,15),[-10,-5,0,5,10,15],"Relative error (%)")
b.axvline(0,color=ink,lw=.8)
b.set_ylim(-.55,3.55)
b.set_yticks([3,2,1,0],["Episodes","Deaths","QALY gain","Net savings"])
for i,(product,color,marker) in enumerate(zip(products,[blue,teal,rust],["o","s","^"])):
    pts=[float(table[product,"111"][k+"_pct"]) for k in ("cases","deaths","qaly","savings")]
    b.scatter(pts,np.arange(3,-1,-1)+.21*(1-i),color=color,marker=marker,s=17,label=product)
b.legend(loc="lower center",bbox_to_anchor=(.33,1.00),frameon=False,ncol=3,fontsize=7.15,
         columnspacing=.6,handletextpad=.18,handlelength=1,borderaxespad=0)
c=fig.add_axes([.126,.083,.333,.307])
codes=[format(i,"03b") for i in range(8)]
matrix=np.array([values("qaly_pct",bits) for bits in codes])
cmap=LinearSegmentedColormap.from_list("loss",["#114e78","#70b7ca","#f1f5f6"])
c.set(xlim=(-.5,2.5),ylim=(7.5,-.5))
for i,j in np.ndindex(matrix.shape):
    c.add_patch(mpl.patches.Rectangle((j-.5,i-.5),1,1,linewidth=0,facecolor=cmap((matrix[i,j]+8)/8)))
c.set_yticks(range(8),codes)
c.set_xticks(range(3),["10-GSK","13","10-SII"])
c.tick_params(length=0,pad=3,labelsize=7.6)
c.set_ylabel("D W G",labelpad=2)
c.spines[:].set_visible(False)
for i,j in np.ndindex(matrix.shape):
    v=matrix[i,j]
    c.text(j,i,"0.0" if abs(v)<.05 else f"{v:.1f}".replace("-","−"),ha="center",va="center",
           color="white" if v < -5 else ink,fontsize=7.6)
d=axis([.656,.113,.315,.247],(-7.6,4.6),[-6,-4,-2,0,2,4],"Relative error in net savings (%)")
d.axvline(0,color=ink,lw=.8)
d.set_ylim(-.5,2.5)
d.set_yticks([2,1,0],products)
for y,v,u in zip([2,1,0],values("savings_pct","111"),values("savings_pct","110")):
    d.plot([v,u],[y,y],lw=1.35,color="#97acb7",zorder=0.9)
    d.scatter(v,y,c=blue,s=22)
    d.scatter(u,y,c=rust,s=21,marker="D")
    d.text(v-.36,y,f"{v:.1f}".replace("-","−"),va="center",ha="right",fontsize=7.5)
    d.text(u+.36,y,f"+{u:.1f}",va="center",fontsize=7.5)
d.text(.27,1.04,"111",color=blue,weight="bold",transform=d.transAxes)
d.text(.73,1.04,"110",color=rust,weight="bold",transform=d.transAxes)

out=root/"figures"
for ext in ("SVG","PDF","TIFF"):
    (out/ext).mkdir(parents=True,exist_ok=True)
mpl.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"pcv-aggregation"})
opts=dict(bbox_inches="tight",pad_inches=.055)
fig.savefig(out/"PDF"/"Fig3.pdf",metadata={"CreationDate":None},**opts)
fig.savefig(out/"SVG"/"Fig3.svg",metadata={"Date":None},**opts)
fig.savefig(out/"TIFF"/"Fig3.tiff",dpi=600,pil_kwargs={"compression":"tiff_lzw"},**opts)
