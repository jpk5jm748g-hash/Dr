from pathlib import Path
import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
ROOT=Path(__file__).resolve().parents[1]; B=json.load(open(ROOT/'design/r12_basis.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
navy='#193c59'; blue='#247aa3'; orange='#bd6a2b'; grey='#75818c'
def sheet(title,tag):
 f=plt.figure(figsize=(11.69,8.27)); a=f.add_axes([.06,.10,.88,.78]);a.set_xlim(0,100);a.set_ylim(0,65);a.axis('off');f.text(.06,.94,title,size=21,weight='bold',color=navy);f.text(.06,.91,'R12 | PRE-FEED CANDIDATE | NOT FOR CONSTRUCTION',size=10,color=grey);f.text(.06,.045,'GT-'+tag+'  |  Rev 12  |  14 Dec 2026  |  Dimensions in m unless noted',size=10,color=navy);f.text(.94,.045,'Research schematic',ha='right',size=9,color=grey);return f,a
def box(a,x,y,w,h,t):
 a.add_patch(Rectangle((x,y),w,h,fill=False,lw=1.6,edgecolor=navy));a.text(x+w/2,y+h/2,t,ha='center',va='center',size=10)
def arrow(a,x,y,X,Y,c=blue):a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=12,color=c,lw=1.5))
with PdfPages(ROOT/'design/R12_Blueprints.pdf') as pdf:
 f,a=sheet('Four-branch hydraulic network and shutdown interfaces','06');box(a,1,53,17,9,'P-101 / head\nboundary');box(a,79,53,19,9,'Return / flow\nboundary');arrow(a,18,57.5,30,57.5);arrow(a,70,57.5,79,57.5);a.plot([30,30],[9,57.5],color=blue,lw=2.5);a.plot([70,70],[9,57.5],color=orange,lw=2.5)
 for i,y in enumerate([12,22,32,42]):
  arrow(a,30,y,70,y,orange);a.text(49,y+1.8,f'L{i+1}: 2000 m, ID 0.18',ha='center');a.plot([62,64],[y-1,y+1],color=navy,lw=2);a.text(64,y-3.4,'K'+str(i+1),size=8)
 a.text(27,49,'Down 2300 m',ha='right');a.text(73,49,'Up 2300 m');a.text(1,46,'Absolute pressure\nreference: 0.5 MPa\nScreen: 40 kPa',va='top');a.text(77,44,'Branch obstruction\nrepresented by K(t).\nNo installed valve\nclaim.',va='top');a.text(1,3,'Normal isolation ramp >= 30 s (candidate); bypass must remain available.\nActual pump curve, accumulator, relief, two-phase cavitation and actuator dynamics are hold points.',size=10,color=navy);pdf.savefig(f);plt.close(f)
 f,a=sheet('Illustrative 53 MPa uniform differential alternative','07');a.set_aspect('equal');
 for cx,cy,rs,labels in [(23,38,[.09,.14,.18],['Water','Steel','Grout']),(71,38,[.125,.19,.24,.36],['Water','Carrier','Vacuum','Jacket'])]:
  maxr=rs[-1]; sc=15/maxr
  for j,r in reversed(list(enumerate(rs))):a.add_patch(Circle((cx,cy),r*sc,facecolor=['#c5e2f5','#8597a6','#efdfb9','#5f7182'][j],edgecolor=navy,lw=1.2))
  a.text(cx,cy,'Water',ha='center',va='center',size=9)
 a.text(23,58,'Lateral (OD 0.280)',ha='center',weight='bold');a.text(23,19,'ID 0.180 | bore diameter 0.360\n40 mm radial grout',ha='center');a.text(71,58,'Vertical jacket (OD 0.720)',ha='center',weight='bold');a.text(71,19,'Carrier ID/OD 0.250/0.380\nJacket ID 0.480 | 50 mm gap\nMinimum candidate bore diameter 0.820',ha='center');a.text(2,4,'Alternative is not a mandatory site load. Larger hole and jacket require revised drilling costs,\ncement support, pressure-collapse, fatigue and connection qualification. Retain R11 unless justified.',color=navy);pdf.savefig(f);plt.close(f)
