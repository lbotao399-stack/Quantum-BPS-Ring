"""Explicit vacua on the three kinds of locus: the F-terms a x_{i+1}x_{i+2} + b x_{i+2}x_{i+1} + c x_i^2 vanish on traceless 3x3 matrices."""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import least_squares
from loci import on, NORMALS, w
def F(x,cp): k,h1,h0=cp; a,b,c=h0+k,h0-k,h1; return [a*x[(i+1)%3]@x[(i+2)%3]+b*x[(i+2)%3]@x[(i+1)%3]+c*x[i]@x[i] for i in range(3)]
def inv(x): return np.array([np.trace(a@b) for a in x for b in x]+[np.trace(a@b@c) for a in x for b in x for c in x])
def solve(build,n,cp):     # vanishing F-terms with gauge invariants of unit size (nilpotent solutions are not vacua)
    best=None
    for s in range(8):
        g=np.random.default_rng(s); z0=g.normal(size=2*n)/2; f=lambda z:np.r_[np.ravel(np.array(F(build(z[:n]+1j*z[n:]),cp)).view(float)),np.linalg.norm(inv(build(z[:n]+1j*z[n:])))-1]
        r=least_squares(f,z0,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200); best=r if best is None or r.cost<best.cost else best
        if best.cost<1e-24: break
    z=best.x[:n]+1j*best.x[n:]; x=build(z); return np.sqrt(2*best.cost),max(abs(np.trace(m)) for m in x),x
T=np.diag([1,-.3,-.7]); P=np.roll(np.eye(3),1,axis=0).astype(complex); Q=np.diag([1,w,w*w]); s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
FT=np.array([[w**(i*j) for j in range(3)] for i in range(3)])/np.sqrt(3)
def commuting(z): return [z[i]*T for i in range(3)]
def pauli(z): v=z.reshape(3,3); return [np.pad(np.tensordot(v[i],s,1),((0,1),(0,1))) for i in range(3)]
def clock(z): m=[P,Q,np.linalg.inv(P@Q)]; return [z[i]*m[i] for i in range(3)]
def clockF(z): m=clock(z); return [sum(FT[i,j]*m[j] for j in range(3)) for i in range(3)]           # the same after the discrete Fourier transform of the three fields
tr_=lambda f:(lambda z:[m.T for m in f(z)])                                                  # transposition exchanges a and b
twisted=(clock,clockF,tr_(clock),tr_(clockF))
if __name__=="__main__":
    for name,forms,n in (("diagonal",(commuting,),3),("anti",(pauli,),9),("twisted",twisted,3)):
        for j in range(len(NORMALS[name])):
            cp=on(name,j,j+3); r=min((solve(f,n,cp) for f in forms),key=lambda r:r[0]); assert r[0]<1e-10 and r[1]<1e-12,(name,j,r[0]); print(name,j,"F-terms %.0e"%r[0],"invariants %.2f"%np.linalg.norm(inv(r[2])),flush=True)
    from spectrum import coupling
    print("generic coupling, smallest F-terms at unit invariants:",["%.2f"%min(solve(f,n,coupling(1))[0] for f,n in ((commuting,3),(pauli,9),*((f,3) for f in twisted)))])
