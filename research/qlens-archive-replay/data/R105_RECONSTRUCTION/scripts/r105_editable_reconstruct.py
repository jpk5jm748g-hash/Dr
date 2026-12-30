"""Recover editable, native TeX text runs from the 19 authoritative PDF pages.
No OCR, no original font export, no full-page facsimile; only non-text PDF graphics retained.
Reconstruction is layout-oriented, not the lost semantic author source.
"""
from pathlib import Path
import re,sys,json,subprocess,collections
import numpy as np
from pypdf import PdfReader,PdfWriter
from pypdf.generic import ContentStream,NameObject
import fitz
BASE=Path(__file__).resolve().parents[2]; O=BASE/'R105_RECONSTRUCTION/editable_tex'; O.mkdir(exist_ok=True)
source=BASE/'R103_AUDIT/VERBATIM_PDF_FACSIMILES/QLENS_R95_R100_19PAGE_VERBATIM_SUPPLEMENT.pdf'
if not source.exists():source=Path(sys.argv[1])
reader=PdfReader(source);offset=490 if len(reader.pages)==509 else 0
assert len(reader.pages) in (19,509)
encdir=Path('/usr/share/texmf/fonts/enc/dvips/lm')
def enc(n):
 s=(encdir/f'lm-{n}.enc').read_text(); s='\n'.join(t.split('%')[0] for t in s.splitlines());return re.findall(r'/([^\s/\[\]]+)',s.split('[',1)[1].split(']',1)[0])
encs={n:enc(n) for n in ['ec','rm','rmtt','mathit','mathsy','mathex','ts1']}
fontcache={}
def resolve(ob):
 # All fonts used in the authoritative PDF are standard Latin Modern/AMS/RSFS.
 key=(str(ob.get('/BaseFont')),str(ob.get('/Encoding')))
 if key in fontcache:return fontcache[key]
 name=key[0].split('+')[-1]; m=re.fullmatch(r'LM(Roman|MathItalic|MathSymbols|MathExtension|Mono|Sans)(\d+)-(Regular|Bold|Italic)',name)
 if m:
  fam,n,sty=m.groups()
  stem={'Roman':{'Regular':'lmr','Bold':'lmbx','Italic':'lmri'},'MathItalic':{'Regular':'lmmi'},'MathSymbols':{'Regular':'lmsy'},'MathExtension':{'Regular':'lmex'},'Mono':{'Regular':'lmtt'},'Sans':{'Regular':'lmss'}}[fam][sty]+n
  choices={'MathItalic':['mathit'],'MathSymbols':['mathsy'],'MathExtension':['mathex'],'Mono':['ec','rmtt'],'Roman':['ec','rm','ts1'],'Sans':['ec','rm']}[fam]
  diff={};k=0
  for e in ob.get('/Encoding',{}).get('/Differences',[]):
   if isinstance(e,int):k=e
   else:diff[k]=str(e)[1:];k+=1
  assert diff,name
  def equiv(a,b):return a==b or {a,b}=={'phi','phi1'} or {a,b}=={'epsilon','epsilon1'} or {a,b}=={'mu','mu1'}
  # Match PDF glyph names, then prefer identical byte positions.
  options=[]
  for en in choices:
   e=encs[en]; mp={};missing=[];changes=0
   for k,g in diff.items():
    if k<len(e) and equiv(e[k],g):mp[k]=k
    elif g in e:mp[k]=e.index(g);changes+=1
    else:missing.append((k,g))
   options.append((len(missing),changes,en,mp,missing))
  nmiss,changes,en,mp,missing=min(options,key=lambda t:t[:2]);assert nmiss==0,(name,missing)
  tfm=stem if fam.startswith('Math') else en+'-'+stem
 else:
  assert name in ['MSBM7','rsfs10'],name;tfm=name.lower();mp={i:i for i in range(256)};en='native';diff={}
 out=(tfm,mp,diff,en);fontcache[key]=out;return out

def mat(a):
 a,b,c,d,e,f=map(float,a);return np.array([[a,c,e],[b,d,f],[0,0,1.]])
I=np.eye(3)
def raw(x):return bytes(x.original_bytes) if hasattr(x,'original_bytes') else bytes(x)
def texchar(c):
 # Native font bytes; ordinary ASCII words remain readable/editable.
 return chr(c) if 33<=c<=126 and chr(c) not in '#$%&\\^_{}~' else r'\char'+str(c)+'{}'

def code_string(bs,mp):return ''.join(texchar(mp[k]) for k in bs)

def rebuild_page(page):
 ops=ContentStream(page['/Contents'],reader).operations;ctm=I.copy();st=[];tm=I.copy();lm=I.copy();fs=0;ob=None;inside=False;commands=[];graphic=[];count=0;bytescount=0;rgb=(0.,0.,0.);cstack=[]
 for args,op in ops:
  if op==b'BT':inside=True;tm=I.copy();lm=I.copy();continue
  if op==b'ET':inside=False;continue
  if not inside:
   graphic.append((args,op))
   if op==b'q':st.append(ctm.copy());cstack.append(rgb)
   elif op==b'Q':ctm=st.pop();rgb=cstack.pop()
   elif op==b'cm':ctm=ctm@mat(args)
   elif op==b'g':rgb=(float(args[0]),)*3
   elif op==b'rg':rgb=tuple(map(float,args))
   continue
  if op==b'Tf':ob=page['/Resources']['/Font'][args[0]].get_object();fs=float(args[1]);tfm,mp,gn,en=resolve(ob);first=int(ob['/FirstChar']);width=[float(x) for x in ob['/Widths']]
  elif op==b'Tm':tm=mat(args);lm=tm.copy()
  elif op==b'Td':lm=lm@mat([1,0,0,1,*args]);tm=lm.copy()
  elif op==b'TJ':
   for token in args[0]:
    if isinstance(token,(int,float)) or token.__class__.__name__ in ['NumberObject','FloatObject']:
     tm=tm@mat([1,0,0,1,-float(token)*fs/1000,0]);continue
    bs=raw(token)
    if not bs:continue
    transform=ctm@tm; assert abs(transform[0,1])<1e-8 and abs(transform[1,0])<1e-8
    x,y=transform[:2,2];sx,sy=transform[0,0],transform[1,1];assert sx>0 and sy>0
    w=sum(width[b-first] for b in bs)*fs/1000
    # Width is the original PDF advance, not an empirical fitted value.
    txt=code_string(bs,mp)
    # Include an editable glyph-name comment for mathematical and ligature bytes.
    note=' '.join(gn.get(b,chr(b) if 32<=b<127 else str(b)) for b in bs if not 32<=b<127)
    commands.append(f'\\RecoveredRun{{{tfm}}}{{{fs:.7f}}}{{{x:.7f}}}{{{y:.7f}}}{{{sx:.8f}}}{{{sy:.8f}}}{{{w:.7f}}}{{{txt}}}{{{','.join(map(str,rgb))}}}'+(' % glyphs: '+note if note else ''))
    tm=tm@mat([1,0,0,1,w,0]);count+=1;bytescount+=len(bs)
  elif op in [b'g',b'G',b'rg',b'RG']:
   # All scientific text is black; graphic colors outside BT are preserved.
   if op==b'g':rgb=(float(args[0]),)*3
   if op==b'rg':rgb=tuple(map(float,args))
  else:raise RuntimeError(op)
 assert not st
 return commands,graphic,count,bytescount

preamble=r'''% Reconstructed native typeset text from original PDF; not the lost author TeX.
% All displayed text and mathematical glyphs are editable. Positions preserve source layout.
% Only source figures and vector rules are in the non-text graphics layer.
\documentclass[a4paper,10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,graphicx,eso-pic,xcolor}
\usepackage[margin=0pt]{geometry}
\pagestyle{empty}
\setlength{\unitlength}{1bp}
\pdfgentounicode=1
\input glyphtounicode
\newcommand{\RecoveredRun}[9]{\put(#3,#4){\scalebox{#5}[#6]{\begingroup\color[rgb]{#9}\font\recoveredfont=#1 at #2bp\relax\recoveredfont\ifdim#7bp>0pt\resizebox{#7bp}{\height}{\hbox{#8}}\else\hbox{#8}\fi\endgroup}}}
\newcommand{\RecoveredPage}[3]{\clearpage\thispagestyle{empty}\null\AddToShipoutPictureFG*{\AtPageLowerLeft{\setlength{\unitlength}{1bp}\begin{picture}(0,0)\put(0,0){\includegraphics[page=#2,width=\paperwidth,height=\paperheight]{#1}}#3\end{picture}}}\clearpage}
\begin{document}
'''
# resizebox on negative-depth glyphs can distort their vertical dimensions: use scale preserving height.
# Use PDF native widths only to position subsequent chunks; each chunk retains its native font height.
preamble=preamble.replace(r'\ifdim#7bp>0pt\resizebox{#7bp}{\height}{\hbox{#8}}\else\hbox{#8}\fi',r'\hbox{#8}')
report=[]
for version,lo,hi in [(95,0,3),(96,3,6),(97,6,9),(98,9,14),(99,14,16),(100,16,19)]:
 folder=O/f'R{version}';folder.mkdir(exist_ok=True);w=PdfWriter(); lines=[preamble];runs=0;chars=0
 for j in range(lo,hi):
  page=reader.pages[offset+j];cmd,graph,c,n=rebuild_page(page);runs+=c;chars+=n;dest=w.add_page(page)
  stream=ContentStream(None,w);stream.operations=graph;dest.replace_contents(stream)
  # Remove the unused original text fonts from the graphics-only layer.
  res=dest['/Resources'].get_object();res.pop(NameObject('/Font'),None)
  lines+=[f'\\RecoveredPage{{R{version}_GRAPHICS_ONLY.pdf}}{{{j-lo+1}}}{{%',*cmd,'}']
 with (folder/f'R{version}_GRAPHICS_ONLY.pdf').open('wb') as f:w.write(f)
 gg=fitz.open(folder/f'R{version}_GRAPHICS_ONLY.pdf');assert all(not p.get_text().strip() for p in gg);gg.close()
 tex=folder/f'R{version}_EDITABLE_LAYOUT.tex';tex.write_text('\n'.join(lines+[r'\end{document}'])+'\n')
 report.append({'version':version,'pages':hi-lo,'native_text_runs':runs,'original_glyph_bytes':chars,'graphics_layer_has_no_text':True,'source_file':str(tex.relative_to(BASE))})
 print(report[-1],flush=True)
(O/'R105_EDITABLE_SOURCE_INVENTORY.json').write_text(json.dumps(report,indent=2))
