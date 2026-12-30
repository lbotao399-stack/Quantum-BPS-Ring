"""All couplings on a random line P^1 where the rank of Q drops, found without assuming where they are.  pencil.py <prefix> Y0 Y1 [seed]
Q(z)=Q(a)+z Q'(b) is a pencil. The zeros common to two random square compressions are the rank drops; each is compared with the thirteen lines."""
import sys, os, numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from scipy.linalg import eig
from berry import BBlock
from loci import NORMALS
def drops(B,seed=1):
    g=np.random.default_rng(seed); r=lambda *s:g.normal(size=s)+1j*g.normal(size=s); a,b=r(3),r(3); out={}
    lines=[(n,j,-(m@a)/(m@b)) for n,N in NORMALS.items() for j,m in enumerate(N)]
    for Y in B.Q:
        A0,A1=B.qv(Y,a),B.dq(Y,b); sv=lambda z:np.linalg.svd(A0+z*A1,compute_uv=False); s=sv(.3-.2j); R=int((s>1e-9*s[0]).sum()); E=[]
        if not R: continue
        for t in range(2):
            U=np.linalg.qr(r(A0.shape[0],R))[0]; V=np.linalg.qr(r(A0.shape[1],R))[0]; w=eig(U.conj().T@A0@V,-U.conj().T@A1@V,right=False); E.append(w[np.isfinite(w)&(abs(w)<1e6)])
        found=[]; used=np.zeros(len(E[1]),bool)
        for z in E[0]:
            d=np.where(used,9e9,abs(E[1]-z)); j=np.argmin(d)
            if d[j]<1e-4*(1+abs(z)): used[j]=True; found.append(z)
        q={}
        for z in found:
            n,j,z0=min(lines,key=lambda l:abs(l[2]-z)); key=(n,j) if abs(z0-z)<1e-3*(1+abs(z)) else ("OTHER",complex(np.round(z,4))); q[key]=q.get(key,0)+1
        out[Y+1]=q; print("  into Y=%d rank %d drops %d:"%(Y+1,R,len(found)),{"%s%s"%k:c for k,c in sorted(q.items(),key=str)},[("smallest sv","%.1e %.1e"%tuple(sv(k[1])[R-2:R][::-1])) for k in q if k[0]=="OTHER"])
    return out
if __name__=="__main__": print(sys.argv[1].split('/')[-1]); drops(BBlock(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])),int(sys.argv[4]) if len(sys.argv)>4 else 1)
