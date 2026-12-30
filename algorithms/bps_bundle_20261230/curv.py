"""Curvature of the BPS bundle at random couplings, large blocks.  curv.py <prefix> Y0 Y1 Y rank first last <out.npz>
Zero modes by block inverse iteration, Green function by Cholesky factorization."""
import sys, os, numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg.blas import zherk
from berry import BBlock, frame
def big(B,Y,v,es,k,ret=False):
    A=B.qv(Y,v) if Y in B.Q else None; d=B.qv(Y-1,v) if Y-1 in B.Q else None; n=B.dim[Y]; H=np.zeros((n,n),complex,order='F')
    if A is not None: A=np.asfortranarray(A); H=zherk(1.,A,beta=0.,c=H,trans=2,lower=1,overwrite_c=1)
    if d is not None: d=np.asfortranarray(d); H=zherk(1.,d,beta=1.,c=H,trans=0,lower=1,overwrite_c=1)
    ix=np.arange(n); H[ix,ix]+=1e-9; c=cho_factor(H,lower=True,overwrite_a=True,check_finite=False); g=np.random.default_rng(1); X=g.normal(size=(n,k+6))+0j
    for _ in range(4): X=np.linalg.qr(cho_solve(c,X,check_finite=False))[0]
    hx=lambda X:(A.conj().T@(A@X) if A is not None else 0)+(d@(d.conj().T@X) if d is not None else 0)
    w,U=np.linalg.eigh(X.conj().T@hx(X)); V=X@U[:,:k]; assert w[k-1]<1e-9 and w[k]>1e-6,(w[k-2:k+2])
    G=V.conj().T@(B.g[Y][:,None]*V); m=len(es); F=np.zeros((m,m,k,k),complex); P=lambda x:x-V@(V.conj().T@x)
    inv=lambda x:P(cho_solve(c,P(x),check_finite=False))
    u=[inv(A.conj().T@(B.dq(Y,e)@V)) if A is not None else np.zeros((n,k)) for e in es]        # Green function times Q^+ dQ
    q=[inv(d@(B.dq(Y-1,e).conj().T@V)) if d is not None else np.zeros((n,k)) for e in es]
    for a in range(m):
        for b in range(m): F[a,b]=(G if a==b else 0)-u[b].conj().T@u[a]+q[a].conj().T@q[b]
    return (F,G,w[k]/18,V) if ret else (F,G,w[k]/18)
if __name__=="__main__":
    B=BBlock(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])); Y,k,a,b=map(int,sys.argv[4:8]); D={}
    for i in range(a,b+1):
        g=np.random.default_rng(900+i); v=g.normal(size=3)+1j*g.normal(size=3); v/=np.linalg.norm(v); f=np.linalg.qr(g.normal(size=(2,2))+1j*g.normal(size=(2,2)))[0]; x,y=frame(v); es=[f[0,0]*x+f[1,0]*y,f[0,1]*x+f[1,1]*y]
        F,G,e=big(B,Y,v,es,k); D[f"F{i}"]=F; D[f"G{i}"]=G; print(i,"tr",np.trace(F[0,0]).real.round(3),"next level %.2e"%e,flush=True); np.savez(sys.argv[8],**D)
