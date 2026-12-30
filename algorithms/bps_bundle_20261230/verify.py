"""Checks of the bundle calculations from the letters, about a minute:  python3 -I verify.py [threads]"""
import sys, os, re, csv, gzip, subprocess, tempfile, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); L=H+'/../near_bps_spectrum_20261230'; sys.path[:0]=[H,L]; os.environ.setdefault("OMP_NUM_THREADS",sys.argv[1] if len(sys.argv)>1 else "8"); os.environ["OPENBLAS_NUM_THREADS"]="2"
from concurrent.futures import ThreadPoolExecutor
from formal import words, matrices
T={(int(r["n_plus"]),int(r["n_minus"]),int(r["Theta"])):(int(r["index"]),int(r["c1"])) for r in csv.DictReader(gzip.open(H+"/data/chern-su3-72.csv.gz","rt"))}
run=lambda *a:subprocess.run(a,check=True,capture_output=True,text=True).stdout
with tempfile.TemporaryDirectory() as t:
    for s,b in ((H+"/radial.cpp","radial"),(H+"/c1.cpp","c1")): run("g++","-O3","-march=native","-fopenmp","-o",f"{t}/{b}",s)
    o=run(t+"/c1","30","128","0.35","0.5").split()[1:]; n=0
    for l in o: a=l.split(","); k=tuple(map(int,a[:3])); assert T[k]==(round(float(a[3])),round(float(a[4]))),k; n+=1
    print("index and Chern number agree with the table in",n,"sectors at other radii")
    B=[(0,6,0,0,-1,2,6),(0,6,1,0,0,3,6),(0,7,2,-1,1,3,7),(0,7,2,-1,-1,3,7),(1,4,2,-1,1,2,6),(1,4,2,-1,-1,2,6),(1,6,1,0,0,3,7)]
    def one(b):
        nd,Th,c,s,p,Y0,Y1=b; run(sys.executable,"-I",L+"/build.py",t+"/radial",t,*map(str,b)); f=f"{t}/n{nd}T{Th}c{c}{'x' if not p else 'pm'[p<0]}"
        return run(sys.executable,"-I",H+"/degree.py",f,str(Y0),str(Y1),"14","18","4") if b!=(1,6,1,0,0,3,7) else run(sys.executable,"-I",H+"/pencil.py",f,str(Y0),str(Y1))
    c={}
    with ThreadPoolExecutor(7) as P:
        for b,o in zip(B,P.map(one,B)):
            print(o.strip())
            if " c1 " in o: assert "MISMATCH" not in o; c[b[:2]]=c.get(b[:2],0)+3*int(re.search(r"c1 (-?\d+)",o)[1])
            else: assert "'cubes1': 1" in o and "OTHER" not in o
    for k in ((0,7),(1,4)): assert c[k]==T[k[0],0,k[1]][1]
    print("sum over blocks equals the colour integral for (0,0,7) and (1,0,4)")
W=[words(1,4,2,Y) for Y in (3,4,5)]; A,B=matrices(W[0],W[1]),matrices(W[1],W[2]); v=[.3+.2j,.5-.4j,-.3+.6j,1]; q=lambda M:sum(x*m for x,m in zip(v,M)); assert abs(q(B)@q(A)).max()<1e-13; print("universal complex: Q^2=0 on",len(W[0]),"words")
