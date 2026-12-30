"""Operators projected to the BPS states:  projected.py <spectrum prefix> <operator prefix> Y first last <out.npz>
The operators count the letters f, phi_3, psi_3 and the differentiated letters."""
import sys, numpy as np
from scipy.linalg import solve_triangular, eigh
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from spectrum import Block, coupling
pre,opre,Y,a,b,out=sys.argv[1:7]; Y,a,b=map(int,(Y,a,b)); B=Block(pre,Y-1,Y+1); D={}
f=open(f"{opre}_O{Y}",'rb'); n=int(np.fromfile(f,'u8',1)[0]); O=[]
G1=open(f"{pre}_G{Y}",'rb').read(1<<20); assert G1==open(f"{opre}_G{Y}",'rb').read(1<<20)      # same words
for t in range(4):
    M=np.fromfile(f,'f8',n*n).reshape(n,n)[np.ix_(B.sel[Y],B.sel[Y])]; M=solve_triangular(B.L[Y],solve_triangular(B.L[Y],M,lower=True).T,lower=True); O.append((M+M.T)/2)
for i in range(a,b+1):
    cp=coupling(i); u=B.q(Y,*cp); d=B.q(Y-1,*cp); H=u.conj().T@u; H+=d@d.conj().T; w,V=eigh(H,subset_by_index=[0,39],driver="evr",overwrite_a=True); k=int(np.sum(w<1e-11*w[-1].clip(1))); V=V[:,:k]
    P=np.array([V.conj().T@(o@V) for o in O]); D[f"P{i}"]=P; print(i,"zero modes",k,"next",w[k-1:k+1]/18,flush=True); np.savez_compressed(out,**D)
