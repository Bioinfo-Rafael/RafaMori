"""Make the two manuscript figures from the CSV files produced by analyze.py."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle, Circle, Polygon
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
v = pd.read_csv(BASE/"data/systems.csv", index_col=0)
sites = pd.read_csv(BASE/"data/fixed_sites_5F_minus_4F.csv", index_col=0)
ink, note, hair = "#142f42", "#465e70", "#c4d1d8"
teal, rust, blue, plum = "#006f64", "#ac481c", "#275e9e", "#883b72"
colors = [teal,blue,rust,plum]
markers = ["o","s","^","D"]
available = {f.name for f in fm.fontManager.ttflist}
jp = next(f for f in ["Hiragino Sans W3","Noto Sans CJK JP","Yu Gothic","IPAexGothic"] if f in available)
bold = "Hiragino Sans W6" if "Hiragino Sans W6" in available else jp
mpl.rcParams.update({"font.family":["DejaVu Sans",jp], "font.size":11.5, "text.color":ink,
    "xtick.color":note,"ytick.color":note,"axes.labelcolor":ink,"axes.edgecolor":hair,
    "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.9,
    "mathtext.fontset":"dejavusans","axes.unicode_minus":True,"axes.labelpad":7,
    "xtick.major.size":3.5,"ytick.major.size":3.5,"axes.axisbelow":True})

def heading(fig, x,y,letter,title):
    fig.text(x,y,letter,family="DejaVu Sans",weight="bold",size=18,va="center",color=teal)
    fig.text(x+.033,y,title,size=14,va="center",family=bold)

def canvas(fig,rect,xlim,ylim):
    a=fig.add_axes(rect,xlim=xlim,ylim=ylim)
    a.axis("off")
    return a

def label(ax,x,y,s,size=12,c=ink,align="center",**kwargs):
    return ax.text(x,y,s,ha=align,va="center",size=size,color=c,**kwargs)

def line(ax,x1,y1,x2,y2,c=ink,lw=1.6,ls="-"):
    ax.plot([x1,x2],[y1,y2],color=c,lw=lw,ls=ls,solid_capstyle="round")

def overview():
    fig = plt.figure(figsize=(12.6,8.0))
    heading(fig,.023,.951,"A","求核付加の反応中心と置換位置")
    a = canvas(fig,[.014,.519,.457,.381],(0,10),(-.18,5.1))
    a.set_aspect("equal")
    # Local connectivity diagram, using the canonical IDs.
    center = np.array([7.02,2.49])
    vec = np.array([[np.cos(t),np.sin(t)] for t in np.deg2rad([180,120,60,0,-60,-120])])
    a.add_patch(Polygon(center + 1.26*vec,closed=True,fill=False,ec=ink,lw=1.65))
    a.add_patch(Circle(center,.79,fill=False,ec=ink,lw=1.4))
    for i,dr in enumerate(vec[1:]):
        s,e,t=[center+f*dr for f in (1.26,1.86,2.25)]
        line(a,*s,*e,teal,1.55)
        label(a,*t,"X"+str(i+29),11.6,teal,family="DejaVu Sans",weight="bold")
    line(a,4.64,1.84,5.76,2.49,teal,2.7)
    line(a,2.96,2.31,3.93,1.76,rust,2.7)
    line(a,1.07,1.65,2.25,2.33)
    for x in [2.50,2.67]:
        line(a,x,2.88,x,4.04)
    line(a,2.59,2.23,2.59,.77,blue,1.55,(0,(2,2.4)))
    for x,y,s,c in [(2.59,2.57,"C20",ink),(2.59,4.35,"O21",ink),(.71,1.45,"C13",ink),
                    (4.28,1.61,"O22",ink),(2.59,.46,"N45",blue)]:
        label(a,x,y,s,13,c,family="DejaVu Sans",weight="bold",bbox=dict(fc="white",ec="none",pad=.4))
    label(a,5.50,2.95,"C23",11.5,ink,family="DejaVu Sans",weight="bold")
    label(a,2.04,.46,r"$\mathrm{H_2}$",11.5,blue,"right")
    label(a,3.03,.46,r"$\mathrm{−CH_2CH_2CH_3}$",11.3,blue,"left")
    label(a,.75,.91,"クマリン環",9.6,note)
    label(a,7.02,2.49,"Ph",11.3,note)
    fig.text(.239,.49,"X = H または F　　破線は形成中の C20–N45 結合",ha="center",size=10.8,color=note)
    heading(fig,.023,.423,"C","フッ素の置換位置と電子障壁の変化")
    fig.text(.058,.372,"H を F に置換したときの変化量（5F − 4F）",size=11.4,color=note)
    b=fig.add_axes([.108,.128,.252,.163])
    y=np.array([2,1,0])
    b.set_ylim(-.52,2.52)
    b.set_xlim(-8,8)
    b.axvline(0,c=ink,lw=1)
    b.barh(y,sites.TS_dJ20_22*1000,height=.48,color=rust)
    b.barh(y,sites.TS_dJ22_23*1000,height=.48,color=teal)
    b.spines[["left","bottom"]].set_visible(False)
    b.set_yticks(y,["オルト X29","メタ X30","パラ X31"],fontsize=11)
    b.set_xticks([-8,-4,0,4,8])
    b.tick_params(length=0,pad=4)
    b.grid(axis="x",lw=.7,color="#e0e7e9")
    b.set_xlabel("固定 TS の δJ  (×10⁻³)",size=11.3)
    label(b,-4.35,2.97,"C20–O22",11.2,rust,family="DejaVu Sans",weight="bold")
    label(b,4.32,2.97,"O22–C23",11.2,teal,family="DejaVu Sans",weight="bold")
    label(b,11.65,2.97,r"$\delta\Delta E^{‡}$",12)
    for j,num in zip(y,sites.ddE_kcal_mol):
        label(b,11.65,j,f"−{abs(num):.3f}",11.7)
    label(b,11.65,-1.60,"kcal mol⁻¹",10,note)
    fig.add_artist(plt.Line2D([.477,.477],[.044,.956],transform=fig.transFigure,color=hair,lw=1))
    heading(fig,.503,.951,"B","フッ素置換による遷移状態の早期化と反応促進")
    c=canvas(fig,[.49,.024,.50,.878],(0,10),(0,10))
    def rect(top,bot):
        c.add_patch(Rectangle((.36,bot),9.28,top-bot,fc="#f2f6f8",ec=hair,lw=.9))
    def corr(y1,y2):
        c.annotate("",xy=(5,y1),xytext=(5,y2),arrowprops=dict(arrowstyle="<->",lw=1.35,color=note,shrinkA=1.2,shrinkB=1.2))
    rect(9.97,8.50)
    label(c,5,9.59,"固定骨格でのフッ素置換による電子共有の再分布",12.4,teal,family=bold)
    label(c,5,8.97,r"$J_{\mathrm{C20–O22}}\,\downarrow$      $J_{\mathrm{O22–C23}}\,\uparrow$",16)
    line(c,5,8.50,5,7.60,note,1.5,(0,(2.2,2.6)))
    label(c,5.28,8.05,"力定数への影響は仮説",10.7,note,"left")
    rect(7.60,5.83)
    label(c,5,7.26,"最適化した TS の局所力定数",12.4,ink,family=bold)
    label(c,5,6.75,r"$k_{\phi(\mathrm{O21})}\,\uparrow$    $k_{\phi(\mathrm{N45})}\,\uparrow$    $k_{\phi(\mathrm{C13})}\,\uparrow$     $k_q\,\downarrow$",14.5)
    label(c,5,6.18,"C20–O22 軸まわりのねじれは硬く、四面体化は軟らかい",10.9,note)
    corr(5.83,5.22)
    rect(5.22,3.95)
    label(c,5,4.90,"TS の立体構造（6指標）",12.4,ink,family=bold)
    label(c,5,4.35,"結合角 1 種、二面角 2 種、N45 からの距離 3 種",10.9,note)
    corr(3.95,3.34)
    rect(3.34,2.03)
    label(c,5,3.00,r"$\Delta q\,\uparrow$        $\Delta\tau_4\,\uparrow$",15)
    label(c,5,2.42,"四面体化の早い段階で TS に達する",11.4,ink)
    corr(2.03,1.42)
    c.add_patch(Rectangle((.36,.45),9.28,.97,fc="#dff2ed",ec="#8fbbb4",lw=1))
    label(c,5,.945,r"$W_{\mathrm{C–N}}\,\downarrow$            $\Delta G^{‡}\,\downarrow$",17,teal)
    label(c,5,.08,"両矢印は4分子間の相関を示す。",10.6,note)
    fig.savefig(BASE/"fig1_overview.png",dpi=215,facecolor="white")
    plt.close(fig)


def results():
    fig=plt.figure(figsize=(13.2,8.8))
    heading(fig,.022,.954,"A","TS の立体構造と局所力定数、四面体化、仕事、活性化自由エネルギーの相関")
    fig.text(.974,.951,"Pearson  r     n = 4",ha="right",size=11.5,color=note)
    a=canvas(fig,[.224,.557,.756,.298],(-.5,7.5),(-.5,5.5))
    cols=["k_ester","k_23-22-20-45","k_13-20-22-23","kq","gap","Δtau4","W_CN_atomic","G"]
    rows=["a13_20_22","ester","N_tors","edge13_45","d21_45","d23_45"]
    names=[r"$k_{\phi(\mathrm{O21})}$",r"$k_{\phi(\mathrm{N45})}$",r"$k_{\phi(\mathrm{C13})}$",r"$k_q$",
           r"$\Delta q$",r"$\Delta\tau_4$",r"$W_{\mathrm{C–N}}$",r"$\Delta G^{‡}$"]
    labels=["∠C13–C20–O22",r"$|\phi(\mathrm{O21})|$",r"$|\phi(\mathrm{N45})|$","C13···N45","O21···N45","C23···N45"]
    r_array=v[cols+rows].corr().loc[rows,cols].values
    for j,n in enumerate(names):
        label(a,j,6.08,n,13.4)
    for i,txt in enumerate(labels):
        y=5-i
        label(a,-.66,y,txt,12.3,ink,"right")
        for j,r in enumerate(r_array[i]):
            side=teal if r>0 else rust
            gap=.90 if j in (3,4,5,6) else .97
            a.add_patch(Rectangle((j-gap/2,y-.465),gap,.93,color=side,alpha=.12+.14*abs(r),lw=0))
            label(a,j,y,f"{r:+.3f}".replace("-","−"),12.1,ink)
    line(a,3.5,-.46,3.5,5.46,hair,.8)
    line(a,5.5,-.46,5.5,5.46,hair,.8)
    fig.text(.025,.508,"緑は正、橙は負の相関。",color=note,size=10.9)
    for i, (n,cl,mk) in enumerate(zip(v.index,colors,markers)):
        x=.395+i*.157
        fig.add_artist(plt.Line2D([x],[.516],marker=mk,markersize=8.5,linestyle="none",color=cl,transform=fig.transFigure))
        fig.text(x+.016,.516,n,va="center",size=11.9,color=cl)
    heading(fig,.022,.432,"B","原子仕事の内訳と電子エネルギー上昇")
    heading(fig,.363,.432,"C","四面体化の差と原子仕事")
    heading(fig,.702,.432,"D","原子仕事と自由エネルギー障壁")
    # Stack the two disjoint groups in kcal/mol. The right column compares the
    # integrated total with the independent energy rise over the same IRC span.
    b=fig.add_axes([.090,.115,.175,.226],xlim=(0,5.6),ylim=(-.5,3.5))
    y=np.arange(len(v))[::-1]
    pair,other=v.W_CN_atomic,v.W_all-v.W_CN_atomic
    dark,pale="#24566c","#cfdee4"
    b.barh(y,pair,height=.64,color=dark)
    b.barh(y,other,left=pair,height=.64,color=pale)
    b.set_xticks(range(6))
    b.set_yticks(y,v.index)
    b.set_xlabel("仕事  (kcal mol⁻¹)")
    b.spines["left"].set_visible(False)
    b.grid(axis="x",color="#dde6eb",lw=.7)
    b.tick_params(axis="y",length=0,pad=6,labelsize=10.8)
    b.tick_params(axis="x",labelsize=10.3)
    for x,color,name in [(.026,dark,"C20 ＋ N45"),(.136,pale,"他の55原子")]:
        fig.add_artist(Rectangle((x,.361),.013,.017,fc=color,transform=fig.transFigure))
        fig.text(x+.018,.3695,name,va="center",size=10.4)
    ratio_x=6.92
    label(b,ratio_x,3.99,r"$W_{\mathrm{all}}/\Delta E_{\mathrm{IRC}}$",10.6)
    for yi,w,z,ratio in zip(y,pair,other,100*v.W_all/v.Eirc,strict=True):
        label(b,w/2,yi,f"{w:.3f}",9.6,"white")
        label(b,w+z/2,yi,f"{z:.3f}",9.6)
        label(b,ratio_x,yi,f"{ratio:.2f}%",10.3)
    wname=r"$W_{\mathrm{C–N}}$  (kcal mol$^{-1}$)"
    gname=r"$\Delta G^{‡}$  (kcal mol$^{-1}$)"
    c=fig.add_axes([.427,.115,.218,.259],xlim=(.0314,.0429),ylim=(1.45,2.89))
    d=fig.add_axes([.754,.115,.218,.259],xlim=(1.45,2.89),ylim=(13.55,18.55))
    c.set(xlabel=r"$\Delta q$",ylabel=wname)
    d.set(xlabel=wname,ylabel=gname)
    c.set_xticks([.032,.034,.036,.038,.040,.042])
    c.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    c.set_yticks([1.6,2,2.4,2.8])
    d.set_xticks([1.6,2,2.4,2.8])
    d.set_yticks([14,15,16,17,18])
    for ax,x,y in [(c,"gap","W_CN_atomic"),(d,"W_CN_atomic","G")]:
        ax.tick_params(labelsize=10.7)
        ax.grid(lw=.7,color="#dde6eb")
        for i,(cl,mk) in enumerate(zip(colors,markers)):
            ax.scatter(v[x].iloc[i],v[y].iloc[i],s=92,c=cl,marker=mk,lw=.85,edgecolors="white",zorder=4)
        r=v[x].corr(v[y])
        ax.text(.95 if r<0 else .06,.88,f"r = {r:+.3f}".replace("-","−"),transform=ax.transAxes,
                ha="right" if r<0 else "left",color=ink,size=12)
    fig.savefig(BASE/"fig2_structure_work.png",dpi=215,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    overview()
    results()
