"""Render both figures at a 7 inch print width from analyze.py's CSV files."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Polygon, Rectangle
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
v = pd.read_csv(BASE / "data/systems.csv", index_col=0)
sites = pd.read_csv(BASE / "data/fixed_sites_5F_minus_4F.csv", index_col=0)
ink, grey = "#141414", "#40454b"
blue, orange, green, purple = "#005a9c", "#bf480c", "#007e60", "#83448a"
colors = [green, blue, orange, purple]
markers = ["o", "s", "^", "D"]
available = {f.name for f in fm.fontManager.ttflist}
latin = next(f for f in ["Arial", "Liberation Sans", "DejaVu Sans"] if f in available)
jp = next(f for f in ["Hiragino Sans W3", "Noto Sans CJK JP", "Yu Gothic", "IPAexGothic"] if f in available)
bold = "Hiragino Sans W6" if "Hiragino Sans W6" in available else jp
mpl.rcParams.update({
    "font.family": [latin, jp], "font.size": 8, "text.color": ink,
    "axes.labelcolor": ink, "axes.linewidth": .65, "axes.edgecolor": ink,
    "xtick.color": ink, "ytick.color": ink, "axes.labelpad": 2.3,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "xtick.major.width": .62, "ytick.major.width": .62,
    "mathtext.fontset": "stix", "axes.unicode_minus": True,
    "savefig.dpi": 600, "savefig.facecolor": "white",
})
WIDTH = 504  # dimensions and offsets in typographic points

def sheet(height):
    fig = plt.figure(figsize=(WIDTH / 72, height / 72))
    page = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(height, 0))
    page.axis("off")
    return page

def plot(page, x, top, w, h, **limits):
    height = page.get_ylim()[0]
    return page.figure.add_axes([x / WIDTH, 1-(top+h)/height, w / WIDTH, h/height],
                                **limits)

def label(ax, x, y, text, size=8, c=ink, align="center", **kwargs):
    ax.text(x, y, text, ha=align, va="center", fontsize=size, color=c, **kwargs)

def line(ax, p, q, c=ink, width=.8, style="-"):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=c, lw=width, ls=style,
            solid_capstyle="round", clip_on=False)

def heading(page, x, y, letter, title):
    label(page, x, y, letter, 11.5, align="left", family=latin, weight="bold")
    label(page, x+14, y, title, 8.3, align="left", family=bold)

def save(page, name):
    page.figure.savefig(BASE / name)
    plt.close(page.figure)

def reaction_center(a):
    # The ring vertex bearing O22 is C23. X29 and X33 are ortho to it.
    center = np.array([169., 85.])
    angles = np.deg2rad([180, 240, 300, 0, 60, 120])
    vectors = np.column_stack([np.cos(angles), np.sin(angles)])
    ring = center + 32*vectors
    a.add_patch(Polygon(ring, closed=True, fill=False, ec=ink, lw=.95))
    for i in [0, 2, 4]:
        p, q = center + 26*vectors[[i, i+1]]
        line(a, p, q, width=.9)
    for i, unit in enumerate(vectors[1:]):
        line(a, ring[i+1], center+46*unit, width=.92)
        x, y = center + 54*unit
        label(a, x, y, f"X{i+29}", 8.6)
    label(a, 133, 75, "C23", 8.2)
    label(a, *center, "Ph", 8, grey)
    line(a, (114.5, 98), ring[0], blue, 1.65)
    line(a, (76, 86.4), (96, 98), orange, 1.65)
    line(a, (57, 86.4), (36, 98), width=.95)
    for x in (64.7, 68.3):
        line(a, (x, 74), (x, 49), width=.94)
    line(a, (66.5, 89), (66.5, 124), blue, 1.0, (0, (2.4, 2)))
    for x,y,s in [(26,103,"C13"),(66.5,81,"C20"),(66.5,42,"O21"),(105,103,"O22")]:
        label(a, x, y, s, 9.5)
    label(a, 26, 115, "クマリン環", 6.8, grey)
    label(a, 66.5, 131, "N45", 9.5, blue)
    label(a, 55.5, 131, "H₂", 9.4, blue, "right")
    label(a, 77, 131, "–CH₂CH₂CH₃", 8.0, blue, "left")
    label(a, 120, 153, "X = H または F　　破線は形成中の C20–N45 結合", 7.1)

def mechanism(a):
    x = 376
    def arrow(start, end):
        a.annotate("", (x,end), (x,start), arrowprops=dict(
            arrowstyle="<->", shrinkA=0, shrinkB=0, color=ink, lw=.85,
            mutation_scale=8))
    label(a, x, 32, "原子配置を保ったフッ素置換による電子共有の再分布", 7.7)
    label(a, x-45, 49, r"$J_{\mathrm{C20–O22}}\,\downarrow$", 13, orange)
    label(a, x+45, 49, r"$J_{\mathrm{O22–C23}}\,\uparrow$", 13, blue)
    line(a, (x,60), (x,81), grey, .95, (0,(1.6,1.8)))
    label(a, x+8, 70, "力定数への影響は仮説", 7, grey, "left")
    label(a, x, 92, "最適化した TS の局所力定数", 8, family=bold)
    label(a, x, 109,
          r"$k_{\phi(\mathrm{O21})}\!\uparrow\quad k_{\phi(\mathrm{N45})}\!\uparrow\quad"
          r"k_{\phi(\mathrm{C13})}\!\uparrow\quad k_q\!\downarrow$", 11.4)
    label(a, x, 125, "C20–O22 軸のねじれに硬く、四面体化に軟らかい", 7.4)
    arrow(135,153)
    label(a, x, 164, "TS の立体構造（6指標）", 8, family=bold)
    label(a, x, 178, "結合角 1 種、二面角 2 種、N45 からの距離 3 種", 7.4)
    arrow(188,206)
    label(a, x, 218, r"$\Delta q\,\uparrow\qquad\Delta\tau_4\,\uparrow$", 12)
    label(a, x, 233, "四面体化の早い段階で TS に達する", 7.7)
    arrow(244,262)
    label(a, x, 278, r"$W_{\mathrm{C–N}}\,\downarrow\qquad\Delta G^{‡}\,\downarrow$", 13.6, blue)
    label(a, x, 302, "両矢印は 4 分子間の相関を示す。", 7, grey)

def overview():
    a = sheet(314)
    heading(a, 5, 10, "A", "求核付加の反応中心と置換位置")
    reaction_center(a)
    heading(a, 254, 10, "B", "フッ素置換による遷移状態の早期化と反応促進")
    mechanism(a)
    heading(a, 5, 176, "C", "フッ素の置換位置と電子障壁の変化")
    label(a, 19, 192, "H を F に置換したときの変化量（5F − 4F）", 7.4, align="left")
    b = plot(a, 54, 218, 131, 64, xlim=(-8,8), ylim=(-.5,2.5))
    y = np.arange(3)[::-1]
    b.barh(y, sites.TS_dJ20_22 * 1000, height=.53, color=orange)
    b.barh(y, sites.TS_dJ22_23 * 1000, height=.53, color=blue)
    b.axvline(0, color=ink, lw=.65)
    b.spines[["top","left","right"]].set_visible(False)
    b.set_yticks(y, ["オルト X29", "メタ X30", "パラ X31"], fontsize=7.2)
    b.tick_params(axis="y", length=0, pad=5)
    b.set_xticks([-8,-4,0,4,8])
    b.tick_params(axis="x", labelsize=7.5, pad=2)
    label(a, 112, 304, "固定 TS の", 7.6, align="right")
    label(a, 115, 304, r"$\delta J$  ($\times 10^{-3}$)", 8.7, align="left")
    label(a, 87, 208, "C20–O22", 8.1, orange, weight="bold", family=latin)
    label(a, 153, 208, "O22–C23", 8.1, blue, weight="bold", family=latin)
    label(a, 217, 206, r"$\delta\Delta E^{‡}$", 9.7)
    label(a, 217, 216, r"kcal mol$^{-1}$", 6.8)
    for yi, value in zip(y, sites.ddE_kcal_mol, strict=True):
        label(b, (217-54)*16/131-8, yi, f"{value:.3f}".replace("-", "−"), 8)
    save(a, "fig1_overview.png")


def correlation_matrix(a):
    heading(a, 5, 10, "A", "TS の立体構造と局所力定数、四面体化、仕事、活性化自由エネルギーの相関")
    label(a, 498, 10, r"Pearson $r$    ($n = 4$)", 8.5, align="right")
    cols = ["k_ester", "k_23-22-20-45", "k_13-20-22-23", "kq",
            "gap", "Δtau4", "W_CN_atomic", "G"]
    rows = ["a13_20_22", "ester", "N_tors", "edge13_45", "d21_45", "d23_45"]
    names = [r"$k_{\phi(\mathrm{O21})}$", r"$k_{\phi(\mathrm{N45})}$",
             r"$k_{\phi(\mathrm{C13})}$", r"$k_q$", r"$\Delta q$",
             r"$\Delta\tau_4$", r"$W_{\mathrm{C–N}}$", r"$\Delta G^{‡}$"]
    labels = ["∠C13–C20–O22", r"$|\phi(\mathrm{O21})|$", r"$|\phi(\mathrm{N45})|$",
              "C13···N45", "O21···N45", "C23···N45"]
    r_array = v[cols+rows].corr().loc[rows,cols].values
    xs = [104,155,206,257,310,361,414,465]
    for lo, hi, title in [(0,3,"TS の局所力定数"), (4,5,"四面体化の差"), (6,7,"原子仕事と障壁")]:
        label(a, (xs[lo]+xs[hi])/2, 27, title, 7.5)
        line(a, (xs[lo]-24.7,34), (xs[hi]+24.7,34), width=.52)
    for x, n in zip(xs,names):
        label(a, x, 43, n, 9.7)
    for i, name in enumerate(labels):
        y = 59 + 14.8*i
        label(a, 72, y, name, 8.7 if i in (1,2) else 8, align="right")
        for x, r in zip(xs, r_array[i]):
            # Encode the sign; the printed value gives the exact magnitude.
            side = "#d8e9f7" if r>0 else "#fae3d5"
            a.add_patch(Rectangle((x-25,y-6.9), 50, 13.8, fc=side, ec="none"))
            label(a, x, y, f"{r:+.3f}".replace("-", "−"), 8.1)
    for x, side, name in [(15,"#d8e9f7","正の相関"), (72,"#fae3d5","負の相関")]:
        a.add_patch(Rectangle((x,149),10,7,fc=side,ec="none"))
        label(a, x+14, 152.5, name, 7.1, align="left")
    for i,(name, color, mk) in enumerate(zip(v.index,colors,markers)):
        x = 216 + i*73
        a.plot(x,152.5,marker=mk,ms=5.2,color=color,mew=.45,mec=ink)
        label(a, x+7,152.5,name,7.9,align="left")

def work_distribution(a):
    heading(a, 5, 174, "B", "原子仕事の内訳と電子エネルギー上昇")
    b = plot(a, 44, 207, 103, 87, xlim=(0,5.6), ylim=(-.5,3.5))
    y = np.arange(len(v))[::-1]
    pair, other = v.W_CN_atomic, v.W_all-v.W_CN_atomic
    dark, pale = "#205781", "#c1d9ea"
    b.barh(y, pair, height=.67, color=dark)
    b.barh(y, other, left=pair, height=.67, color=pale)
    b.set_xticks(range(6))
    b.set_yticks(y,v.index)
    b.spines[["top","right"]].set_visible(False)
    b.tick_params(axis="y", length=0, pad=4, labelsize=7.3)
    b.tick_params(axis="x", labelsize=7.2, pad=2)
    label(a, 95,316, r"$W$  (kcal mol$^{-1}$)", 8.5)
    for x, color, text in [(7,dark,"C20 + N45"), (67,pale,"他の55原子")]:
        a.add_patch(Rectangle((x,191),9,6.7,fc=color,ec="none"))
        label(a,x+12,194.3,text,7.1,align="left")
    label(a, 167,194.3,r"$W_{\mathrm{all}}/\Delta E_{\mathrm{IRC}}$",8.1)
    ratio_x = (167 - 44)*5.6/103
    for yi,w,z,ratio in zip(y,pair,other,100*v.W_all/v.Eirc,strict=True):
        label(b,w/2,yi,f"{w:.3f}",7,"white")
        label(b,w+z/2,yi,f"{z:.3f}",7)
        label(b,ratio_x,yi,f"{ratio:.2f}%",7.3)

def correlations(a):
    heading(a, 196,174, "C", "四面体化の差と原子仕事")
    heading(a, 351,174, "D", "原子仕事と自由エネルギー障壁")
    wname = r"$W_{\mathrm{C–N}}$  (kcal mol$^{-1}$)"
    gname = r"$\Delta G^{‡}$  (kcal mol$^{-1}$)"
    c = plot(a, 224,192,113,102, xlim=(.031,.043), ylim=(1.4,2.92))
    d = plot(a, 377,192,115,102, xlim=(1.4,2.92), ylim=(13.4,18.6))
    c.set(xlabel=r"$\Delta q$", ylabel=wname)
    d.set(xlabel=wname, ylabel=gname)
    c.set_xticks([.032,.034,.036,.038,.040,.042])
    c.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    c.set_yticks([1.6,2,2.4,2.8])
    d.set_xticks([1.6,2,2.4,2.8])
    d.set_yticks([14,15,16,17,18])
    for ax,x,y in [(c,"gap","W_CN_atomic"), (d,"W_CN_atomic","G")]:
        ax.tick_params(direction="in", top=True, right=True, labelsize=6.9, pad=3)
        ax.xaxis.label.set_size(9)
        ax.yaxis.label.set_size(8.6)
        for i,(cl,mk) in enumerate(zip(colors,markers)):
            ax.scatter(v[x].iloc[i],v[y].iloc[i],s=34 if mk!="^" else 43,
                       c=cl,marker=mk,lw=.45,edgecolors=ink,zorder=3)
        r = v[x].corr(v[y])
        label(ax, .94 if r<0 else .06,.88, f"$r = {r:+.3f}$",9.2,
              align="right" if r<0 else "left", transform=ax.transAxes)

def results():
    a = sheet(326)
    correlation_matrix(a)
    work_distribution(a)
    correlations(a)
    save(a,"fig2_structure_work.png")

if __name__ == "__main__":
    overview()
    results()
