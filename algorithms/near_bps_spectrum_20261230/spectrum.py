"""One-loop spectrum of one block:  spectrum.py <prefix> Y0 Y1 first last <out.npz>
Coupling 0 is the N=4 point; couplings i>=1 are uniform on the unit sphere of (kappa, sqrt(5/18) h1, sqrt(5/9) h0) in C^3, seed 100+i.
couplings 1000+i are the same with real entries. Energies are in units of the Konishi value."""
import sys, os, numpy as np
from scipy.linalg import lapack, solve_triangular, svdvals
def coupling(i):
    if i==0: return 1.,0.,0.
    g=np.random.default_rng(100+i%1000); v=g.normal(size=3)+(1j*g.normal(size=3) if i<1000 else 0); v/=np.linalg.norm(v)
    return v[0],v[1]*np.sqrt(18/5),v[2]*np.sqrt(9/5)
class Block:
    def __init__(s,pre,Y0,Y1,tol=1e-8):
        s.L={};s.sel={};s.dim={};s.pre=pre;s.piv={}
        for Y in range(Y0,Y1+1):
            f=open(f"{pre}_G{Y}",'rb'); n=int(np.fromfile(f,'u8',1)[0])
            if n==0: s.dim[Y]=0; continue
            G=np.fromfile(f,'f8',n*n).reshape(n,n,order='F'); c,p,r,_=lapack.dpstrf(G,lower=1,tol=tol,overwrite_a=1)
            s.sel[Y]=p[:r]-1; s.L[Y]=np.asfortranarray(np.tril(c[:r,:r])); s.dim[Y]=int(r); s.piv[Y]=float(np.diag(c)[r-1])
        s.Q={}
        for Y in range(Y0,Y1):
            if not s.dim[Y] or not s.dim[Y+1]: continue
            f=open(f"{pre}_M{Y}",'rb'); m,n=(int(x) for x in np.fromfile(f,'u8',2)); s.Q[Y]=[]
            for t in range(4):
                M=np.fromfile(f,'f8',m*n).reshape(m,n)[np.ix_(s.sel[Y],s.sel[Y+1])]
                s.Q[Y].append(solve_triangular(s.L[Y+1],solve_triangular(s.L[Y],M,lower=True).T,lower=True))
    def q(s,Y,k,h1,h0): a=s.Q[Y]; return k*a[0]+h1*a[1]+h0*a[2]+a[3]        # outgoing index first
def pairs(B,cp,cut=1e-14):   # nonzero eigenvalues E/18 of every pair (Y,Y+1), and the number of zero modes at each Y
    E={Y:np.sort(svdvals(B.q(Y,*cp),overwrite_a=True,check_finite=False)**2)/18 for Y in B.Q}
    gap={Y:(e[e<cut].max(initial=0),e[e>=cut].min(initial=9e9)) for Y,e in E.items()}; E={Y:e[e>=cut] for Y,e in E.items()}
    return E,{Y:B.dim[Y]-len(E.get(Y,[]))-len(E.get(Y-1,[])) for Y in B.dim},gap
if __name__=="__main__":
    pre,Y0,Y1,a,b,out=sys.argv[1:7]; Y0,Y1,a,b=map(int,(Y0,Y1,a,b)); B=Block(pre,Y0,Y1); print("dims",B.dim,"last pivots",{k:float("%.2g"%v) for k,v in B.piv.items()},flush=True); D={}
    for i in range(a,b+1):
        cp=coupling(i); r=np.random.default_rng(i)
        nil=max([np.abs(B.q(Y+1,*cp)@(B.q(Y,*cp)@r.normal(size=B.dim[Y]))).max() for Y in B.Q if Y+1 in B.Q],default=0)
        E,z,gap=pairs(B,cp); print(i,"Q^2 %.1e"%nil,"zero modes",z,"E1",{Y:float("%.4g"%e[0]) for Y,e in E.items() if len(e)},"cut",("%.0e"%max(g[0] for g in gap.values()),"%.1e"%min(g[1] for g in gap.values())),flush=True)
        for Y,e in E.items(): D[f"E{i}_{Y}"]=e
        D[f"Z{i}"]=np.array([[Y,n] for Y,n in z.items()]); D["dims"]=np.array(list(B.dim.items())); np.savez_compressed(out,**D)
