"""Refine R7's 13-bit SECDED decoder by exact 4-bit syndrome equations.
Generate only binary-semantics-equivalent replacement; no EDA performed here.
"""
from pathlib import Path
D=(3,5,6,7,9,10,11,12)
s=Path('fgnra_r7.sv').read_text()
start=s.index(' function automatic [8:0] dec(');end=s.index(' function automatic [15:0] plus(',start)
fast=''' function automatic [8:0] dec(input [12:0] r);
   reg [3:0] s;reg odd;reg [7:0] d;reg bad;
   begin
    odd=^r;
'''
for k in range(4):
 fast+=f'    s[{k}]='+' ^ '.join(f'r[{i-1}]' for i in range(1,13) if i&(1<<k))+';\n'
fast+="    bad=(!odd && s!=4'd0) || (odd && s>4'd12);\n"
for j,i in enumerate(D):fast+=f"    d[{j}]=r[{i-1}] ^ (odd && s==4'd{i});\n"
fast+='    dec={bad,d};\n   end\n endfunction\n'
s=s[:start]+fast+s[end:];s=s.replace('module fgnra_r7 #','module fgnra_r8 #',1)
Path('fgnra_r8.sv').write_text(s)
t=Path('fgnra_r7_tb.sv').read_text().replace('fgnra_r7_tb','fgnra_r8_tb').replace('fgnra_r7 #','fgnra_r8 #').replace('R7 PASS','R8 PASS')
Path('fgnra_r8_tb.sv').write_text(t)
