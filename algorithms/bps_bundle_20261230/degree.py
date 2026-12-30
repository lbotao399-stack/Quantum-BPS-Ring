"""Sum rule for the BPS bundles on CP^2:  sum_Y (-1)^Y [ deg(BPS_Y) + torsion_Y ] = c1 = Tr (-1)^Y G.
degree.py <prefix> Y0 Y1 nt nphi [line seed]
deg: curvature integrated over a random line P^1 (Gauss-Legendre x trapezoid). torsion_{Y+1}: orders of the zeros of the nonzero singular values of Q_Y on the thirteen lines."""
import sys, os, numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from berry import BBlock, curvature
from loci import NORMALS
def degrees(B,nt,nf,seed):
    g=np.random.default_rng(seed); u,_=np.linalg.qr(g.normal(size=(3,2))+1j*g.normal(size=(3,2))); a,b=u[:,0],u[:,1]; x,wx=np.polynomial.legendre.leggauss(nt); D={}; R={}
    for t,w in zip((x+1)/2,wx/2):
        for f in 2*np.pi*(np.arange(nf)+.5)/nf:
            c,s=np.sqrt(1-t),np.sqrt(t)*np.exp(1j*f); v=c*a+s*b; e=-np.conj(s)*a+c*b
            for Y in B.dim:
                if B.dim[Y] and R.get(Y,1):
                    F,_=curvature(B,Y,v,[e]); R[Y]=max(R.get(Y,0),F.shape[2]); D[Y]=D.get(Y,0)+(w/nf*np.trace(F[0,0]).real if F.shape[2] else 0)
    return D,R
def torsion(B):
    sv=lambda Y,v:np.sort(np.linalg.svd(B.qv(Y,v),compute_uv=False))[::-1]; g=np.random.default_rng(5); r=lambda:g.normal(size=3)+1j*g.normal(size=3); v=r(); v/=np.linalg.norm(v); R={Y:int((sv(Y,v)>1e-9).sum()) for Y in B.Q}; T={}
    for n,N in NORMALS.items():
        for j,m in enumerate(N):
            x=r(); x=x-m.conj()*(m@x); x/=np.linalg.norm(x)
            for Y in B.Q:
                s=[sv(Y,(x+d*m.conj())/np.sqrt(1+d*d))[:R[Y]] for d in (1e-3,1e-4)]; e=np.log10(s[0]/s[1]); e=e[e>.5]; k=np.round(e).astype(int); assert (abs(e-k)<.15).all(),(n,j,Y,e)
                if len(k): T.setdefault(Y+1,{}).setdefault(n,[]).append(sorted(k.tolist()))
    return T
if __name__=="__main__":
    name=os.path.basename(sys.argv[1]); B=BBlock(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])); c1=sum((-1)**Y*int(g.sum()) for Y,g in B.g.items()); rk=sum((-1)**Y*len(g) for Y,g in B.g.items())
    T=torsion(B); t={Y:sum(sum(map(sum,l)) for l in q.values()) for Y,q in T.items()}; D,R=degrees(B,int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]) if len(sys.argv)>6 else 1); d={Y:round(x) for Y,x in D.items() if R[Y]}
    lhs=sum((-1)**Y*(d.get(Y,0)+t.get(Y,0)) for Y in set(d)|set(t)); err=max([abs(D[Y]-d[Y]) for Y in d],default=0); two=sum(l.count(2) for q in T.values() for a in q.values() for l in a)
    print(name,"| ranks",{Y:R[Y] for Y in d},"degrees",d,"(from integers %.0e)"%err,"torsion",t,"double zeros",two,"| sum",lhs,"c1",c1,"OK" if lhs==c1 else "MISMATCH","converged" if err<.02 else "not converged",flush=True)
