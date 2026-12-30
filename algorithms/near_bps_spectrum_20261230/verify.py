"""Rebuild small blocks from the letters and compare with the stored tables (about a minute).   python3 -I verify.py [threads]"""
import sys, os, csv, gzip, subprocess, tempfile, numpy as np
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here); os.environ.setdefault("OMP_NUM_THREADS",sys.argv[1] if len(sys.argv)>1 else "8")
from count import singlets, blocks
from spectrum import Block, coupling, pairs
from analyse import classical
rows=list(csv.DictReader(open(here+"/data/bps.csv"))); C=classical(); n=0
key=lambda r:(int(r["derivatives"]),int(r["Theta"]),int(r["c"]))
N={nd:singlets(12,T,nd,36) for nd,T in ((0,12),(1,9),(2,7),(3,5))}; D={}; Z={}
for r in rows: k=key(r)+(int(r["Y"]),); D[k]=D.get(k,0)+int(r["dimension"]); Z[k]=Z.get(k,0)+int(r["bps_generic"])
for (nd,T,c,Y),d in D.items():
    assert d==blocks(N[nd],Y,T,0)[c],(nd,T,c,Y,d); n+=1
print("dimensions of",n,"spaces agree with the Weyl integral"); n=0
for (nd,T,c,Y),z in Z.items():
    m=lambda q:C.get((nd,T,q),{}).get(Y,0)
    if T%3: want=m(c)
    elif c: want=m(1)//3                                         # three equivalent shift eigenvalues
    else: want=m(0)-2*(m(1)//3)
    if (nd,T,c) in C: assert z==want,(nd,T,c,Y,z,want); n+=1
print("numbers of zero modes in",n,"spaces agree with the classical cohomology")
L={tuple(int(r[k]) if k!="parity" else r[k] for k in ("derivatives","Theta","c","parity","coupling","Y")):(int(r["number_of_levels"]),np.array(r["lowest_levels"].split(),float)) for r in csv.DictReader(gzip.open(here+"/data/levels.csv.gz","rt"))}
with tempfile.TemporaryDirectory() as t:
    subprocess.run(["g++","-O3","-march=native","-fopenmp","-o",t+"/radial",here+"/radial.cpp"],check=True)
    for nd,T,c,s,par,Y0,Y1 in ((0,6,0,0,1,2,6),(0,7,2,-1,1,3,7),(0,7,2,-1,-1,3,7),(0,8,1,-1,1,4,8),(1,6,0,0,1,3,7),(2,4,2,-1,1,2,6),(3,4,2,-1,-1,2,7)):
        subprocess.run([sys.executable,"-I",here+"/build.py",t+"/radial",t]+[str(x) for x in (nd,T,c,s,par,Y0,Y1)],check=True,stderr=subprocess.DEVNULL); p='pm'[par<0]; B=Block(f"{t}/n{nd}T{T}c{c}{p}",Y0,Y1); err=0
        for i in (0,1,2,1001):
            E,z,g=pairs(B,coupling(i))
            for Y,e in E.items(): k=L[nd,T,c,p,i,Y]; assert len(e)==k[0]; err=max(err,abs(e[:40]-k[1]).max(initial=0))
        assert err<1e-6; print("rebuilt",(nd,T,c,p),"largest change of a level %.0e"%err,flush=True)
