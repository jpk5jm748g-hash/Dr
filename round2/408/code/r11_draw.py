"""Pre-FEED revised drawings, vector PDF; not for construction."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,FancyBboxPatch,FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
R=Path(__file__).resolve().parent.parent;D=R/'design';F=R/'figures';ink='#17334a';blue='#176d9c';red='#ad4e31';green='#246650';gray='#526271'
def sheet(title,subtitle):
    fig,ax=plt.subplots(figsize=(11.7,8.3));ax.set(xlim=(0,120),ylim=(0,83),aspect='equal');ax.axis('off');ax.add_patch(Rectangle((1,1),118,81,fill=False,ec=gray));ax.text(4,77,title,fontsize=19,color=ink,weight='bold');ax.text(4,73,subtitle,fontsize=9,color=gray);ax.plot([4,116],[71,71],color=gray,lw=.8);ax.plot([4,116],[8,8],color=gray,lw=.8);ax.text(4,5,'R11 | PRE-FEED CONCEPT | NOT FOR CONSTRUCTION | 2026-12-13',fontsize=9,color=gray);return fig,ax
def node(ax,x,y,w,h,label,c=gray):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.3',fc='white',ec=c,lw=1.4));ax.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=9,color=ink)
def route(ax,pts,c=blue,ls='-'):
    for a,b in zip(pts[:-1],pts[1:]):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=1.8,ls=ls)
    ax.add_patch(FancyArrowPatch(pts[-2],pts[-1],arrowstyle='-|>',mutation_scale=12,color=c,lw=1.3))
def p1():
    fig,ax=sheet('GT-04 | Primary-loop pressure protection','Proposed revisions to GT-01 and GT-03. Normal closure at least 30 s; no rapid isolation under flow.')
    node(ax,9,46,19,11,'P-101 A/B\nVFD + run-down',blue);node(ax,39,46,20,11,'Downleg /\n4 laterals / upleg',blue);node(ax,74,46,17,11,'E-201\nORC heater',red);node(ax,99,46,15,11,'E-103\ntrim cooler',red)
    route(ax,[(28,51),(39,51)]);route(ax,[(59,51),(74,51)]);route(ax,[(91,51),(99,51)]);route(ax,[(114,51),(116,51),(116,39),(7,39),(7,51),(9,51)])
    node(ax,72,27,28,8,'Fail-open bypass (concept)',green);route(ax,[(66,51),(66,31),(72,31)],green);route(ax,[(100,31),(108,31),(108,39)],green)
    node(ax,13,20,24,10,'V-101 expansion\ninitial gas ≥36.14 m³',blue);route(ax,[(25,30),(25,39)],blue);node(ax,40,20,22,10,'Relief / pressure\nmonitoring',red);route(ax,[(51,30),(51,39)],red)
    ax.text(7,66,'Common control: 14 kg/s, 57.144°C return, 550 kW heat limit',fontsize=11,color=ink,weight='bold');ax.text(7,61,'Model pressure: 0.5 MPa abs. nominal; design must address branch imbalance and pump coastdown.',fontsize=9,color=gray)
    ax.text(7,14,'Protection sequence: stop heat addition → preserve open heat-removal path → equalize pressure → slow isolation.',fontsize=9,color=ink);ax.text(7,10.5,'No valve coefficient, relief capacity, vessel certification or actuator reliability inferred from the MOC model.',fontsize=8,color=gray);return fig
def p2():
    fig,ax=sheet('GT-05 | Insulated carrier and jacket','Candidate cross section and derived thermal / pressure acceptance limits. Radii drawn to scale.')
    cx,cy,scale=34,41,100
    for r,c in [(0.265,'#9aa5b1'),(.205,'#fff4d6'),(.155,'#64748b'),(.125,'#dbeafe')]:ax.add_patch(Circle((cx,cy),r*scale,fc=c,ec=gray,lw=.7))
    ax.text(cx,cy,'Water\n250 mm ID',ha='center',va='center',fontsize=12,color=ink)
    for xy,tx,ty,s in [((49.5,41),68,61,'Carrier OD 310 mm'),((54.5,41),68,55,'Vacuum gap 50 mm radial'),((60.5,41),68,49,'Jacket ID / OD 410 / 530 mm')]:ax.annotate(s,xy=xy,xytext=(tx,ty),fontsize=9,color=ink,arrowprops=dict(arrowstyle='-',color=gray))
    ax.text(68,41,'Candidate surface emissivity: 0.01\nRadiative conductance bound: 0.05331 W/(m K)\nOther conductance budget: 0.04669 W/(m K)\nAssuming bridges + gas ≤ 0.04: R ≥ 10.717 K m/W',fontsize=9,color=ink,va='top',linespacing=1.6)
    ax.text(68,23,'Jacket pressure differential 25 MPa:\nideal Lamé stress screen passes.\n53 MPa differential: does not pass.\nCollapse, ovality, fatigue and seals: OPEN.',fontsize=9,color=red,va='top',linespacing=1.5)
    ax.text(7,10.5,'The jacket and coating are design targets. No material procurement or external-pressure qualification has been performed.',fontsize=8,color=gray);return fig
with PdfPages(D/'R11_Blueprints.pdf') as pdf:
    for n,f in enumerate([p1,p2],4):
        fig=f();pdf.savefig(fig);fig.savefig(F/f'r11_drawing{n}.pdf');plt.close(fig)
