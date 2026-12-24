"""Na candidates at fixed pressure: variable-cell relaxation, 80 Ry PBE/PAW, same settings as study 10.4."""
import numpy as np,sys,subprocess,re,json
from ase.spacegroup import crystal
from ase.build import bulk
ph,P=sys.argv[1],float(sys.argv[2])
# starting volume per atom (A^3) by pressure
V0={0:36.,50:14.,100:10.6,150:8.95,200:8.2}[int(P)]
if ph in('bcc','fcc'):at=bulk('Na',ph,a=1.);k=8
elif ph=='cI16':at=crystal('Na',basis=[(.044,.044,.044)],spacegroup=220,cellpar=[1,1,1,90,90,90],primitive_cell=True);k=4
else:at=crystal(['Na','Na'],basis=[(0,0,0),(1/3,2/3,3/4)],spacegroup=194,cellpar=[1,1,1.414,90,90,120]);k=6
n=len(at);at.set_cell(at.cell.array*(V0*n/at.get_volume())**(1/3),scale_atoms=True)
L='\n'.join(' '.join(f'{y:.12f}' for y in x) for x in at.cell.array);X='\n'.join('Na '+' '.join(f'{y:.12f}' for y in x) for x in at.get_scaled_positions())
open('r.in','w').write(f"""&CONTROL
calculation='vc-relax',prefix='na',outdir='./s',pseudo_dir='./',tstress=.true.,tprnfor=.true.,nstep=40,etot_conv_thr=1.0d-5,forc_conv_thr=2.0d-4
/
&SYSTEM
ibrav=0,nat={n},ntyp=1,ecutwfc=80,ecutrho=640,occupations='smearing',smearing='fd',degauss=0.02,nbnd={(9*n+1)//2+4}
/
&ELECTRONS
conv_thr={n*1e-7:.6e},mixing_beta=0.2,electron_maxstep=150,diagonalization='cg'
/
&IONS
/
&CELL
press={10*P},press_conv_thr=1.0,cell_dofree='all'
/
ATOMIC_SPECIES
Na 22.989769 Na.pbe-spn-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
{X}
CELL_PARAMETERS angstrom
{L}
K_POINTS automatic
{k} {k} {k} 0 0 0
""")
with open('r.out','w') as h:subprocess.run('mpirun --oversubscribe -np 4 pw.x -nk 4 -in r.in',shell=True,stdout=h,stderr=subprocess.STDOUT)
t=open('r.out').read()
for l in t.splitlines():
    if re.search(r'!    total|P=|Final enth|bfgs conv|new unit-cell|JOB DONE|enthalpy|smearing contrib|Error|highest occupied|Fermi en',l):print(l)
i=t.rfind('Begin final coordinates');print(t[i:i+1800])
E=re.findall(r'!    total energy\s+=\s+(\S+)',t);Ps=re.findall(r'P=\s*(\S+)',t);V=re.findall(r'new unit-cell volume =\s+(\S+)',t);H=re.findall(r'Final enthalpy =\s+(\S+)',t)
print('RESULT',json.dumps(dict(phase=ph,P_GPa=P,nat=n,H_Ry=H,E_last=E[-3:],P_kbar=Ps[-3:],V_bohr3=V[-3:],converged='bfgs converged' in t)))
