"""Level ratio against position divided by J, the number of extra zero modes at the N=4 point:  collapse.py <directory>"""
import sys, os, csv, numpy as np; here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here)
from analyse import read, primaries, cplx, ratio
S=read(sys.argv[1]); primaries(S); R=[]
for q in csv.DictReader(open(here+"/data/gap-from-loci.csv")):
    k=(int(q["derivatives"]),int(q["Theta"]),int(q["c"]),q["parity"]); J=int(q["extra_N4"]); g=S[k].get("prim") or S[k]["E"]; e=[g[i][int(q["Y"])] for i in g if cplx(i) and int(q["Y"]) in g[i]]
    if J>=15: R.append((J,len(e[0]),np.mean([ratio(x) for x in e],axis=0)))
print("pairs with J>=15:",len(R))
for a,b in ((0,.25),(.25,.5),(.5,1),(1,1.5),(1.5,2),(2,3),(3,5)):
    x=[r[int(a*J):int(b*J)].mean() for J,n,r in R if b*J<.8*n and int(b*J)>int(a*J)]; print("position/J %.2f-%.2f: %.3f +- %.3f (%d pairs)"%(a,b,np.mean(x),np.std(x)/np.sqrt(len(x)),len(x)))
