"""Fit of the low levels to the N=2 Schwarzian density:  schwarzian.py <directory>
Pair (Y,Y+1) has mid charge m=Y+1/2-Y*.  E0=(a m)^2, a=pi/(2 sqrt c), density exp(S0) sinh(2 sqrt(c(E-E0)))/(2 pi E), BPS number exp(S0) cos(pi(Y-Y*)) for |Y-Y*|<1/2.
Input: mean number of levels below eight energies in every pair, for the complex couplings. Three parameters per block; the BPS numbers are not used."""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import minimize
from analyse import read, edges, primaries, cplx
def count(Ec,m,a,S):
    E0=(a*m)**2; c=(np.pi/(2*a))**2; out=np.zeros(len(Ec))
    for i,e in enumerate(Ec):
        if e>E0: x=np.linspace(0,np.sqrt(e-E0),200)[1:]; f=np.exp(S)*np.sinh(np.minimum(2*np.sqrt(c)*x,300))/(2*np.pi*(E0+x*x))*2*x; out[i]=f.sum()*(x[1]-x[0])
    return out
def fit(g,nz,top):
    sel=[i for i in g if cplx(i)]; Ys=[Y for Y in g[sel[0]] if all(Y in g[i] for i in sel) and np.mean([len(g[i][Y]) for i in sel])>=20]
    Ec=np.linspace(.2,1,8)*top; dat={}
    for Y in Ys: n=np.array([[np.sum(g[i][Y]<e) for e in Ec] for i in sel],float); dat[Y]=(n.mean(0),n.std(0)/np.sqrt(len(sel)))
    cost=lambda p:sum((((np.sqrt(count(Ec,Y+.5-p[2],abs(p[0]),p[1])+.25)-np.sqrt(d[0]+.25)))**2).sum() for Y,d in dat.items())
    best=min((minimize(cost,(a,S,y),method="Nelder-Mead",options=dict(xatol=1e-4,fatol=1e-6,maxiter=600)) for a in (.2,.35) for S in (0.,2.) for y in np.arange(min(Ys)+1,max(Ys)+.6,.75)),key=lambda r:r.fun)
    a,S,y=best.x; a=abs(a); rms=np.sqrt(best.fun/(8*len(Ys)))
    return a,np.exp(S),y,rms,{Y:float(np.exp(S)*max(0,np.cos(np.pi*(Y-y)))) if abs(Y-y)<.5 else 0. for Y in nz},{Y:(d[0][[3,7]].round(1).tolist(),count(Ec[[3,7]],Y+.5-y,a,S).round(1).tolist()) for Y,d in dat.items()}
if __name__=="__main__":
    S=read(sys.argv[1]); edges(S); primaries(S); tops=[float(x) for x in sys.argv[2:]] or [.15,.3]
    for k,b in sorted(S.items()):
        g=b.get("prim") or b["E"]; z=b.get("zprim") or b["Z"]; i=next(i for i in z if cplx(i)); act={Y:n for Y,n in z[i].items()}
        if max(b["dims"].values())<400 or k[0]>1: continue
        for top in tops:
            a,e,y,r,p,t=fit(g,act,top); print(k,"E<%.2f"%top,"a %.3f exp(S0) %.2f Y* %.2f rms(sqrt n) %.2f"%(a,e,y,r),"BPS",{Y:n for Y,n in act.items() if n},"formula",{Y:round(n,1) for Y,n in p.items() if n},flush=True)
            if top==tops[0]: print("     levels below",(round(top*(.2+.8*3/7),3),top),"data, fit:",t)
