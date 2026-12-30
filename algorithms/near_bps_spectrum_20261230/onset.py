"""Level ratio as a function of the position above zero:  onset.py <directory>"""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from analyse import read, edges, primaries, cplx, ratio
S=read(sys.argv[1]); edges(S); primaries(S); bins=[(0,2),(2,5),(5,10),(10,20),(20,40),(40,80),(80,160)]
def tab(name,keys,sel):
    out=[]
    for a,b in bins:
        x=[]
        for k in keys:
            g=S[k].get("prim") or S[k]["E"]
            for i in g:
                if sel(i): x+=[ratio(e[a:b+2]).mean() for e in g[i].values() if len(e)>3*(b+2)]
        out.append("%d-%d: %.3f+-%.3f"%(a+1,b+2,np.mean(x),np.std(x)/np.sqrt(len(x))) if len(x)>5 else "")
    print(name,"|"," ".join(out))
big=[k for k,b in S.items() if max(b["dims"].values())>1000]; print("blocks",big)
tab("complex",big,cplx); tab("real",big,lambda i:i>=1000)
from scipy.linalg import eigvalsh_tridiagonal
g=np.random.default_rng(0); n=400; i=np.arange(n)   # references without unfolding: soft edge (Gaussian) and hard edge (Wishart, nu=2), tridiagonal forms
def show(name,E): print(name,"|"," ".join("%d-%d: %.3f"%(a+1,b+2,np.mean([ratio(e[a:b+2]).mean() for e in E])) for a,b in bins))
for beta in (2,1):
    show("soft edge beta %d"%beta,[eigvalsh_tridiagonal(g.normal(size=n)*np.sqrt(2),np.sqrt(g.chisquare(beta*(n-1-i[:-1])))) for _ in range(1000)])
    E=[]
    for _ in range(1000): d=g.chisquare(beta*(n+2-i)); u=g.chisquare(beta*(n-1-i[:-1])); E.append(eigvalsh_tridiagonal(d+np.r_[0,u],np.sqrt(d[:-1]*u)))
    show("hard edge beta %d"%beta,E)
