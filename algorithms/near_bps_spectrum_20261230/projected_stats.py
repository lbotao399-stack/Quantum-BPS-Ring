"""Level ratios of projected operators:  projected_stats.py <directory>"""
import sys, os, glob, re, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from analyse import ratio
def ref(k,beta,n=4000):
    g=np.random.default_rng(1); o=[]
    for _ in range(n):
        a=g.normal(size=(k,k))+(1j*g.normal(size=(k,k)) if beta==2 else 0); o.append(ratio(np.linalg.eigvalsh(a+a.conj().T)).mean())
    return np.mean(o)
D={}
for f in sorted(glob.glob(sys.argv[1]+"/proj_*.npz")):
    d=np.load(f); D.setdefault(re.match(r".*proj_(.*)_\d+\.npz",f)[1],{}).update({int(k[1:]):d[k] for k in d.files})
for b,P in D.items():
    k=next(iter(P.values())).shape[1]; print(b,"BPS states",k,"reference GUE %.3f GOE %.3f"%(ref(k,2),ref(k,1)))
    for name,sel in (("complex",lambda i:i<1000),("real",lambda i:i>=1000)):
        I=[i for i in P if sel(i)]
        for t,op in enumerate(("f","phi3","psi3","derivative")):
            x=[ratio(np.linalg.eigvalsh(P[i][t])).mean() for i in I]; s=np.array([np.ptp(np.linalg.eigvalsh(P[i][t])) for i in I])
            if len(x)>1: print("  ",name,op,"<r> %.3f +- %.3f"%(np.mean(x),np.std(x,ddof=1)/np.sqrt(len(x))),"couplings",len(x),"mean spread %.3f"%s.mean())
