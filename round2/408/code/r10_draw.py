"""Vector concept drawings, not issued-for-construction P&IDs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyBboxPatch,Circle, FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
R=Path(__file__).resolve().parent.parent; F=R/'figures'; D=R/'design'; F.mkdir(exist_ok=True)
blue='#176d9c'; red='#ad4e31'; green='#246650'; gray='#425569'; dark='#142838'
def setup(title,sub):
 fig,ax=plt.subplots(figsize=(11.7,8.3));fig.patch.set_facecolor('white');ax.set(xlim=(0,120),ylim=(0,83));ax.set_aspect('equal');ax.axis('off');ax.add_patch(Rectangle((1,1),118,81,fill=False,lw=1,edgecolor=gray));ax.text(4,77,title,fontsize=19,weight='bold',color=dark);ax.text(4,73,sub,fontsize=10,color=gray);ax.plot([4,116],[71,71],color=gray,lw=.9);ax.plot([4,116],[8,8],color=gray,lw=.9);ax.text(4,5,'R10  |  CONCEPT / PRE-FEED  |  NOT FOR CONSTRUCTION  |  dimensions in metres unless noted',fontsize=9,color=gray);return fig,ax
def node(ax,x,y,w,h,label,c=gray):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.3',facecolor='white',edgecolor=c,lw=1.6));ax.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=9,color=dark)
def route(ax,pts,c=gray,ls='-',arrow=True):
 for i in range(len(pts)-1):
  a,b=pts[i:i+2];ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=1.9,ls=ls)
 if arrow:ax.add_patch(FancyArrowPatch(pts[-2],pts[-1],arrowstyle='-|>',mutation_scale=12,color=c,lw=1.3))
def p1():
 fig,ax=setup('GT-01  |  Integrated process flow','Two sealed circuits; water below ground, isolated R600a above ground. Flow direction shown by arrows.')
 ax.add_patch(Rectangle((4,10),112,21,facecolor='#e9dfca',edgecolor='none',alpha=.55));ax.text(6,28,'SUBSURFACE',fontsize=9,weight='bold',color=gray);ax.text(6,69,'PRIMARY WATER',fontsize=10,weight='bold',color=blue);ax.text(73,69,'ORGANIC RANKINE CIRCUIT',fontsize=10,weight='bold',color=green)
 node(ax,7,53,18,8,'P-101 A/B\nVFD water pump',blue);node(ax,34,53,18,8,'E-103 trim /\nheat delivery',blue);node(ax,59,48,16,13,'E-201\npreheat / evap.',red);node(ax,86,53,23,8,'T-201 / G-201\n30 kW gross',green);node(ax,86,33,23,8,'E-202 condenser\n250 m²',green);node(ax,64,33,15,8,'P-201 A/B\nfeed pump',green);node(ax,39,37,14,8,'V-101\nexpansion',blue);node(ax,86,12,23,9,'V-201 receiver\nrelief / recovery',green)
 route(ax,[(59,56),(52,56)],blue);route(ax,[(34,56),(25,56)],blue);route(ax,[(7,57),(5,57),(5,20),(16,20)],blue);route(ax,[(16,20),(25,20)],blue)
 for j in range(4):
  y=12+j*4;route(ax,[(25,20),(25,y),(55,y),(55,20)],red,arrow=False)
 route(ax,[(55,20),(60,20),(60,48)],red);ax.text(40,24,'4 x 2 km laterals',ha='center',fontsize=9,color=dark);ax.text(7,33,'2 km downleg',rotation=90,fontsize=8,color=blue);ax.text(61,24,'2 km upleg',rotation=90,fontsize=8,color=red)
 route(ax,[(46,45),(46,53)],blue,arrow=False);route(ax,[(75,56),(86,56)],green);route(ax,[(109,57),(113,57),(113,37),(109,37)],green);route(ax,[(86,37),(79,37)],green);route(ax,[(64,37),(57,37),(57,51),(59,51)],green);route(ax,[(98,33),(98,21)],green,ls='--',arrow=False)
 ax.text(73,65,'Separate pressure boundaries',fontsize=8,color=gray);ax.text(5,10.5,'Primary loop is sealed; downhole headers and isolation detailed by licensed well engineer.',fontsize=8,color=gray)
 return fig

def p2():
 fig,ax=setup('GT-02  |  Well field geometry','Plan and vertical section: schematic routing and spacing, not a surveyed drilling trajectory.')
 ax.text(5,67,'PLAN VIEW — 2,000 m horizontal laterals',fontsize=12,weight='bold',color=dark)
 for i,y in enumerate([59,53,47,41]):
  route(ax,[(20,y),(99,y)],red,arrow=True);ax.text(8,y,f'L-101{chr(65+i)}',va='center',fontsize=9,color=dark)
 ax.plot([20,20],[41,59],lw=3,color=blue);ax.plot([99,99],[41,59],lw=3,color=red);ax.text(15,62,'M-101',fontsize=9,color=blue);ax.text(97,62,'M-102',fontsize=9,color=red)
 ax.annotate('',xy=(99,64),xytext=(20,64),arrowprops=dict(arrowstyle='<->',color=gray));ax.text(59.5,65,'2,000 m',ha='center',fontsize=9);ax.annotate('',xy=(105,59),xytext=(105,53),arrowprops=dict(arrowstyle='<->',color=gray));ax.text(107,56,'100 m',fontsize=8,va='center');ax.text(20,37,'600 m equivalent header allowance; final 3D junction trajectories and spacing to be surveyed.',fontsize=9,color=gray)
 ax.text(5,32,'VERTICAL SECTION — 2,000 m depth',fontsize=12,weight='bold',color=dark);ax.plot([6,114],[26,26],color=gray,lw=1.1);ax.text(7,27,'Ground level',fontsize=9);route(ax,[(20,26),(20,14),(99,14),(99,26)],blue);ax.text(50,11,'75°C virgin rock at assumed 30 K/km',fontsize=9,color=red);ax.annotate('',xy=(14,26),xytext=(14,14),arrowprops=dict(arrowstyle='<->',color=gray));ax.text(7,19,'2 km',fontsize=9);ax.text(22,23,'250 mm ID / 310 mm OD\ninsulated pressure carrier',fontsize=8,color=dark);ax.text(78,23,'180 mm ID / 230 mm OD\nconductive laterals',fontsize=8,color=dark)
 return fig

def p3():
 fig,ax=setup('GT-03  |  Pipe section and control architecture','Pressure carrier geometry and safety permissives; actual casing, vacuum jacket and SIS require vendor engineering.')
 ax.text(6,66,'LATERAL CROSS SECTION (nominal)',fontsize=12,weight='bold',color=dark)
 for r,c in [(18,'#d1b98e'),(13.8,'#64748b'),(10.8,'#dbeafe')]:ax.add_patch(Circle((30,43),r,fc=c,ec=gray,lw=.7))
 ax.text(30,43,'Water\nID 180 mm',ha='center',va='center',fontsize=11,color=dark);ax.annotate('Steel OD 230 mm\n25 mm nominal wall',xy=(41.5,49),xytext=(48,60),arrowprops=dict(arrowstyle='-',color=gray),fontsize=9);ax.annotate('Bore diameter 300 mm\nConductive grout\n3 W/(m K) target',xy=(43,33),xytext=(49,30),arrowprops=dict(arrowstyle='-',color=gray),fontsize=9);ax.text(9,20,'2 mm corrosion allowance used in stress screen.\nNo buried twist insert; removable trial only.',fontsize=9,color=gray)
 node(ax,75,58,35,8,'Independent permissives\n8 monitored conditions',gray);node(ax,75,44,35,8,'SIS-001 / trip latch\nmanual reset',red);node(ax,75,29,35,8,'Safe isolation and heat stop\nmaintain residual heat removal',red);node(ax,75,15,35,8,'Normal PLC / VFD dispatch\n550 kW surface heat cap',green);route(ax,[(92.5,58),(92.5,52)],red);route(ax,[(92.5,44),(92.5,37)],red);route(ax,[(92.5,29),(92.5,23)],gray,ls='--',arrow=False);ax.text(7,12,'Safety functions require independent sensors, proof tests, hazard study, and code approval.',fontsize=9,color=gray)
 return fig
with PdfPages(D/'R10_Blueprints.pdf') as p:
 for i,fn in enumerate([p1,p2,p3],1):
  fig=fn();p.savefig(fig);fig.savefig(F/f'r10_drawing{i}.pdf');plt.close(fig)
