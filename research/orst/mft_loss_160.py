#!/usr/bin/env python3
"""ORST 15.3 / S20: exact check of condition (270)' at e=160 with A=6, C4(e)=e,
gamma=243/250, p0=81/100; the loss is decreasing in e for e>21, so this covers [160,230]."""
from fractions import Fraction as F
p=F(157,50); g=F(243,250); p0=F(81,100); e=F(160); A=6
m=F(1,2)-A/(4*p*p)
z=e*(1-p0)/2-3          # exp(3-e(1-p0)/2)=1/exp(z)
t=F(1);T=F(1)
for n in range(1,81): t=t*z/n; T+=t   # T<=exp(z)
loss=7*e/(16*p**4)*16*e/(1-g)/T
assert e*(1-p0)/2>3+2 and loss<m
print('OK loss/m <=',float(loss/m),'margin',float(m))
