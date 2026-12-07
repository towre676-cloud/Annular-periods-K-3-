#!/usr/bin/env python3
"""Regenerate the three publication plates from the exact formulas in the paper."""
from pathlib import Path

import json
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
from scipy.special import ellipk, ellipkinc

OUT = Path(__file__).parent/"figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Serif","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"pdf.fonttype":42,"savefig.bbox":"tight",
                     "axes.edgecolor":"#516069","text.color":"#172d3a","axes.labelcolor":"#172d3a"})
BLUE, TEAL, CLAY, GRAY = "#184969","#107775","#ae5539","#64737b"


def save(fig, name):
    fig.savefig(OUT/(name+".pdf"), pad_inches=.09, metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def block_graph():
    fig, ax = plt.subplots(figsize=(7.55,3.55))
    ax.set_xlim(-.55,6.6); ax.set_ylim(-1.72,1.8)
    ax.axis("off")
    nodes = {"P":(0,0), "M":(1.9,.78), "eta":(3.92,1.25), "one":(3.18,-1.25),
             "c1":(1.55,-.45), "c5":(3.92,-.05), "E":(5.95,.2)}
    labels = {"P":r"$P$","M":r"$M$","eta":r"$\eta\oplus\eta$","one":r"$1$",
              "c1":r"$c_1$","c5":r"$c_5$","E":r"$E$"}
    for a,b in [("P","M"),("M","eta"),("P","one"),("P","c1"),("M","c5"),
                ("c1","c5"),("eta","E"),("one","E"),("c5","E")]:
        ax.add_patch(FancyArrowPatch(nodes[a],nodes[b],arrowstyle="-|>",mutation_scale=12,
                                     shrinkA=18,shrinkB=18,lw=1.22,color=GRAY))
    for k,(x,y) in nodes.items():
        tone=BLUE if k in ("M","P","E") else TEAL
        width=.76 if k=="eta" else .58
        ax.add_patch(FancyBboxPatch((x-width/2,y-.22),width,.44,
                  boxstyle="round,pad=.03,rounding_size=.04",edgecolor=tone,facecolor="white",lw=1.5))
        ax.text(x,y,labels[k],ha="center",va="center",color=tone,fontsize=14)
    save(fig,"incidence")


def physical():
    fig,ax=plt.subplots(figsize=(7.15,3.0))
    dist=np.logspace(-9,3.5,750)
    s=4+dist
    mcomp=64/(s*(s+12))
    tau=np.sqrt((s+12)/(3*dist))
    beta=ellipkinc(np.arctan(tau),mcomp)/(2*ellipk(mcomp))
    ax.plot(dist,beta,lw=2.5,color=BLUE)
    ax.axhline(1/6,ls=":",lw=1,color=GRAY)
    ax.set(xscale="log",xlim=(dist[0],dist[-1]),ylim=(.15,.505),xlabel=r"Distance from threshold  $s-4$",ylabel=r"Betti coordinate  $\beta$")
    ax.set_yticks([1/6,.25,1/3,.4,.5],[r"$1/6$",r"$1/4$",r"$1/3$",r"$2/5$",r"$1/2$"])
    ax.grid(axis="y",lw=.4,alpha=.35)
    # The exact quartic and quadratic torsion parameters from the theorem.
    root=float(next(x.real for x in np.roots([1,2,-20,-48,-72]) if abs(x.imag)<1e-9 and 4<x.real<5))
    for x,y,lab,dy in [(root-4,1/3,"order 3",10),(2*np.sqrt(10),.25,"order 4",9)]:
        ax.plot(x,y,"o",color=CLAY,markersize=4.5,zorder=3)
        ax.annotate(lab,(x,y),xytext=(6,dy),textcoords="offset points",color=CLAY,fontsize=8)
    fig.tight_layout()
    save(fig,"physical_chamber")


def ranks():
    fig,ax=plt.subplots(figsize=(7.1,2.95))
    n=np.arange(13)
    a=2*(n//2+1)
    b=a+n+1
    ax.plot(n,b,"o-",color=BLUE,label="moving endpoint",lw=1.65,markersize=4)
    ax.plot(n,a,"s-",color=TEAL,label="fixed branch endpoint",lw=1.65,markersize=3.6)
    ax.set(xlabel="Logarithmic degree",ylabel="Minimal scalar order",xticks=n,
           yticks=[2,5,10,15,20,25],xlim=(-.2,12.3),ylim=(0,29))
    ax.grid(axis="y", lw=.4,alpha=.4)
    ax.legend(loc="upper left",frameon=False,fontsize=9)
    fig.tight_layout()
    save(fig,"moment_orders")



def fricke():
    # Gaussian quadratic order-two isogeny group in the marked upper-half-plane coordinate.
    receipt = json.loads((OUT.parent/"certificates/k3_period_receipt.json").read_text())
    midpoints = [float(x) for x in re.findall(r"\[(-?[0-9.]+) \+/-", receipt["tau"])]
    marked = complex(*midpoints)
    representative = 2-2/marked
    assert abs(abs(representative)-np.sqrt(2)) < 1e-12 and 0 < representative.real < 1
    fig,ax=plt.subplots(figsize=(6.6,3.35))
    x=np.linspace(-1,1,500)
    y=np.sqrt(2-x*x)
    ax.fill_between(x,y,2.25,color="#e5f1f2")
    ax.plot(x,y,color=BLUE,lw=1.8)
    ax.plot([-1,-1],[1,2.25],color=BLUE,lw=1.5)
    ax.plot([1,1],[1,2.25],color=BLUE,lw=1.5)
    ax.scatter([0,1,-1],[np.sqrt(2),1,1],s=22,color=TEAL,zorder=3)
    ax.annotate("order 2",(0,np.sqrt(2)),xytext=(-17,-17),textcoords="offset points",color=TEAL)
    ax.annotate("order 4",(1,1),xytext=(-12,-17),textcoords="offset points",color=TEAL)
    ax.scatter([representative.real],[representative.imag],s=31,color=CLAY,zorder=4)
    ax.annotate("marked K3 period",(representative.real,representative.imag),xytext=(-64,25),
                arrowprops={"arrowstyle":"-","color":CLAY,"lw":.75},textcoords="offset points",color=CLAY)
    ax.set(xlim=(-1.25,1.3),ylim=(.72,2.23),xlabel=r"$\operatorname{Re}\tau$",ylabel=r"$\operatorname{Im}\tau$",
           xticks=[-1,0,1],yticks=[1,np.sqrt(2),2],yticklabels=["1",r"$\sqrt{2}$","2"])
    ax.set_aspect("equal",adjustable="box")
    fig.tight_layout()
    save(fig,"fricke_period")


if __name__ == "__main__":
    block_graph()
    physical()
    ranks()
    fricke()
