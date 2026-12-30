"""Curvature of the BPS bundle over the conformal manifold CP^2.  berry.py <prefix> Y0 Y1 ncouplings
F(e,e') = P G P - u_e'^+ u_e + w^+ w ; G = -(N_psi+N_f), u = Q^+ dQ P, w = (Q^+)^dagger dQ^dagger P."""
import sys, os, numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from spectrum import Block
from loci import NAMES
S=np.array([1,np.sqrt(3.6),np.sqrt(1.8)])
class BBlock(Block):
    def __init__(s,pre,Y0,Y1):
        super().__init__(pre,Y0,Y1); s.g={Y:np.fromfile(f"{pre}_W{Y}",'i4')[s.sel[Y]] for Y in s.sel}
        s.D={Y:[S[t]*q for t,q in enumerate(M[:3])] for Y,M in s.Q.items()}      # derivative along the unit vectors of C^3 (kappa, h1, h0)
    def qv(s,Y,v): return sum(v[t]*s.D[Y][t] for t in range(3))+s.Q[Y][3]
    def dq(s,Y,e): return sum(e[t]*s.D[Y][t] for t in range(3))
def frame(v): u,_,_=np.linalg.svd(v.reshape(3,1)); return u[:,1],u[:,2]
def fsvd(a,full):
    try: return np.linalg.svd(a,full_matrices=full)
    except np.linalg.LinAlgError:
        from scipy.linalg import svd; return svd(a,full_matrices=full,lapack_driver='gesvd')
def curvature(B,Y,v,es,tol=1e-9):
    n=B.dim[Y]; A=B.qv(Y,v) if Y in B.Q else None; d=B.qv(Y-1,v) if Y-1 in B.Q else None; V=np.eye(n,dtype=complex)
    if A is not None: ua,sa,va=fsvd(A,True); ra=int((sa>tol*sa[0]).sum()); V=va[ra:].conj().T; Ap=lambda x:va[:ra].conj().T@((ua[:,:ra].conj().T@x)/sa[:ra,None])
    if d is not None: ud,sd,vd=fsvd(d,False); rd=int((sd>tol*sd[0]).sum()); I=ud[:,:rd]; m=I.conj().T@V; _,sm,wm=np.linalg.svd(m,full_matrices=True); V=V@wm[int((sm>.5).sum()):].conj().T
    k=V.shape[1]; F=np.zeros((len(es),len(es),k,k),complex); G=V.conj().T@(B.g[Y][:,None]*V)
    u=[Ap(B.dq(Y,e)@V) if A is not None else np.zeros((1,k)) for e in es]
    w=[ (I/sd[:rd])@(vd[:rd]@(B.dq(Y-1,e).conj().T@V)) if d is not None else np.zeros((1,k)) for e in es]
    for a in range(len(es)):
        for b in range(len(es)): F[a,b]=(G if a==b else 0)-u[b].conj().T@u[a]+w[a].conj().T@w[b]
    return F,G
if __name__=="__main__":
    B=BBlock(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])); M=int(sys.argv[4]); rk=sum((-1)**Y*len(g) for Y,g in B.g.items()); c1=sum((-1)**Y*int(g.sum()) for Y,g in B.g.items()); print(sys.argv[1].split('/')[-1],"dims",B.dim,"index rank",rk,"c1",c1)
    g=np.random.default_rng(3); T={}
    for i in range(M):
        v=g.normal(size=3)+1j*g.normal(size=3); v/=np.linalg.norm(v)
        for Y in B.dim:
            if B.dim[Y]==0: continue
            F,G=curvature(B,Y,v,frame(v)); k=F.shape[2]
            if k: T.setdefault(Y,[]).append((np.trace(F[0,0]+F[1,1]).real/2,k,np.trace(G).real))
    for Y,x in T.items(): x=np.array(x); print("  Y",Y,"rank",set(x[:,1].astype(int)),"degree %.3f +- %.3f"%(x[:,0].mean(),x[:,0].std()/np.sqrt(len(x))),"range %.2f..%.2f"%(x[:,0].min(),x[:,0].max()),"tr G %.2f"%x[:,2].mean())
