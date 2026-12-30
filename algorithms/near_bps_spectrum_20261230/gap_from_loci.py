"""Lowest level of a pair = min over loci of C * (distance to the locus)^2:  gap_from_loci.py <spectra> <loci directory> [out.csv]
Only loci with extra zero modes in that pair enter (loci.py). The constants are fitted to the complex couplings; the real couplings are predicted.
One real coupling lies within 1e-7 of a locus and is left out, since it would dominate the correlation.
Control: the same number of constants with the loci rotated by random unitary matrices."""
import sys, os, csv, glob, re, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import minimize
from analyse import read, primaries
from spectrum import coupling
from loci import vec, dist2, NORMALS, POINTS, NAMES
S=read(sys.argv[1]); primaries(S); V={i:vec(coupling(i)) for i in list(range(1,41))+list(range(1001,1031))}
def fit(X,y):
    f=lambda p:np.mean(np.minimum((y-np.min(X+p,axis=1))**2,4)); best=min((minimize(f,x0,method="Nelder-Mead",options=dict(maxiter=1500,xatol=1e-3,fatol=1e-6)) for x0 in [np.median(y)-np.median(X,axis=0)+s for s in (0,1.,-1.)]+[np.random.default_rng(s).normal(-1,1.2,X.shape[1]) for s in range(3)]),key=lambda r:r.fun)
    return best.x
g=np.random.default_rng(5); Us=[np.linalg.qr(g.normal(size=(3,3))+1j*g.normal(size=(3,3)))[0] for _ in range(12)]; rows=[]
def jumps(k):    # {locus: {member: {Y: extra zero modes}}}
    f="%s/n%dT%dc%d%s.npz"%((sys.argv[2],)+k)
    if not os.path.exists(f): return None
    d=np.load(f); J={}
    for x in d.files: n,j,_=x.rsplit("_",2); J.setdefault(n,{}).setdefault(int(j),dict(map(tuple,d[x])))
    return J
for k,b in sorted(S.items()):
    J=jumps(k); H=jumps((k[0]-1,)+k[1:]) if k[0] else None
    if J is None: continue
    lv=b.get("prim") or b["E"]
    for Y in sorted(lv[1]):
        ex={n:{j:q.get(Y,0)-((H[n][j] if j in H[n] else next(iter(H[n].values()))).get(Y,0) if H else 0) for j,q in J[n].items()} for n in NAMES}; use=[]     # descendants removed
        for n in NAMES:
            if k[3]!="x": assert len(set(ex[n].values()))==1,(k,Y,n,ex[n]); use+=[(n,None)] if max(ex[n].values())>0 else []
            else: m=[j for j,q in ex[n].items() if q>0]; use+=[(n,m)] if m else []
        I=[i for i in lv if 0<i<1000 and len(lv[i][Y])]; near=lambda i:min(dist2(V[i],n) for n in NAMES)<1e-5; O=[i for i in lv if i>=1000 and len(lv[i][Y]) and not near(i)]
        if not {n for n,_ in use}&{"anti","diagonal","twisted"} or len(I)<30 or len(O)<12: continue
        yi=np.log([lv[i][Y][0] for i in I]); yo=np.log([lv[i][Y][0] for i in O])
        def test(U):
            A,B=(np.log(np.maximum([[dist2(U@V[i],n,m) for n,m in use] for i in L],1e-30)) for L in (I,O)); q=fit(A,yi); m=np.min(A+q,axis=1); n=np.min(B+q,axis=1)
            return np.exp(np.minimum(q,50)),np.corrcoef(m,yi)[0,1],np.sqrt(np.mean((m-yi)**2)),np.corrcoef(n,yo)[0,1],np.sqrt(np.mean((n-yo)**2))
        a=test(np.eye(3)); ctl=np.median([test(U)[3] for U in Us]); rows.append(list(k)+[Y]+["/".join(map(str,sorted(set(ex[n].values())))) for n in NAMES]+[round(float(np.std(yo)),2),round(a[1],3),round(a[2],2),round(a[3],3),round(a[4],2),round(float(ctl),2)]+[" ".join("%s:%.3g"%(n,x) for (n,_),x in zip(use,a[0]))]); print(*rows[-1],flush=True)
if len(sys.argv)>3: w=csv.writer(open(sys.argv[3],"w",newline="")); w.writerow("derivatives Theta c parity Y".split()+["extra_"+n for n in NAMES]+"sd_log r_fit rms_fit r_predicted rms_predicted r_control constants".split()); w.writerows(rows)
r=np.array([x[-4] for x in rows],float); print("pairs",len(rows),"median r predicted %.3f"%np.median(r),"below 0.9:",sum(r<.9),"control median %.2f"%np.median([x[-2] for x in rows]))
