"""Hard-edge test without fitted parameters:  hardedge.py <directory> [out.csv]
Q maps the complement of the exact states at Y (rank R plus b_Y zero modes) to the closed states at Y+1 (R plus b_{Y+1}).
If at most one of the two numbers is nonzero, a random Q of this shape is a Wishart problem R x (R+nu), nu=b_Y+b_{Y+1}.
Near zero its eigenvalues are universal. Ratios of the lowest ones do not depend on the scale, so they test nu directly."""
import sys, os, csv, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from analyse import read, edges, primaries, cplx, full
def ratios(E): return np.array([[e[0]/e[1],e[1]/e[2],e[0]/e[4]] for e in E])
def wishart(nu,beta,n=60,m=3000):   # bidiagonal form of the Wishart ensemble (Dumitriu and Edelman), degrees of freedom beta*(n+nu-i), beta*(n-1-i)
    g=np.random.default_rng(nu+100*beta); i=np.arange(n); d=np.sqrt(g.chisquare(beta*(n+nu-i),size=(m,n))); u=np.sqrt(g.chisquare(beta*(n-1-i[:-1]),size=(m,n-1)))
    B=np.zeros((m,n,n)); B[:,i,i]=d; B[:,i[1:],i[:-1]]=u; return ratios(np.sort(np.linalg.svd(B,compute_uv=False)**2,axis=1)[:,:6])
S=read(sys.argv[1]); edges(S); primaries(S); ref={}; rows=[]; pool={}
for (nd,T,c,p),b in sorted(S.items()):
    g=b.get("prim") or b["E"]; z=b.get("zprim") or b["Z"]; i0=full(b); ok=z[i0]
    for Y in sorted(g[i0]):
        if Y not in ok or Y+1 not in ok or len(g[i0][Y])<60 or min(ok[Y],ok[Y+1])>0: continue
        nu=ok[Y]+ok[Y+1]
        for beta,sel in ((2,cplx),(1,lambda i:i>=1000)):
            I=[i for i in g if sel(i) and i in z and Y in g[i]]
            if len(I)<5: continue
            x=ratios([g[i][Y] for i in I]); r=ref.setdefault((nu,beta),wishart(nu,beta)); pool.setdefault((beta,nu),[]).append(x)
            rows.append([nd,T,c,p,Y,len(g[i0][Y]),nu,beta,len(I)]+[round(float(v),4) for k in range(3) for v in (x[:,k].mean(),x[:,k].std(ddof=1)/np.sqrt(len(I)),r[:,k].mean())])
head="derivatives Theta c parity Y rank nu beta couplings E1/E2 err wishart E2/E3 err wishart E1/E5 err wishart".split()
if len(sys.argv)>2:
    w=csv.writer(open(sys.argv[2],"w",newline="")); w.writerow(head); w.writerows(rows)
else:
    print(*head)
    for r in rows: print(*r)
for (beta,nu),x in sorted(pool.items(),reverse=True):
    x=np.concatenate(x); r=ref[nu,beta]; print("beta",beta,"nu",nu,"samples",len(x)," ".join("%s %.3f +- %.3f (%.3f)"%(n,x[:,k].mean(),x[:,k].std()/np.sqrt(len(x)),r[:,k].mean()) for k,n in enumerate(("E1/E2","E2/E3","E1/E5"))))
