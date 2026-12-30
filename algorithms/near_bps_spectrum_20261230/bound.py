"""Check of the bound sqrt(E_j) <= ||Q_v - Q_w|| for the J lowest levels of a pair, J the number of extra zero modes at w:  bound.py <prefix> Y0 Y1"""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from spectrum import Block, coupling, pairs
from loci import on, vec, NAMES
B=Block(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])); worst={}
for i in range(1,9):
    cp=coupling(i); E,_,_=pairs(B,cp)
    for name in NAMES:
        w=on(name,0); ph=np.vdot(vec(w),vec(cp)); ph/=abs(ph); w=tuple(ph*x for x in w); F,_,_=pairs(B,w,1e-10)      # common phase chosen for the smallest distance
        for Y in E:
            J=len(E[Y])-len(F[Y])
            if J: a=B.Q[Y]; n=np.linalg.norm(sum((x-y)*m for x,y,m in zip(cp,w,a)),2); r=np.sqrt(18*E[Y][J-1])/n; assert r<=1+1e-9; worst[name]=max(worst.get(name,0),r)
print("bound holds; largest ratio of the two sides",{k:round(float(v),3) for k,v in worst.items()})
