"""Tables from the spectra:  analyse.py <directory with *.npz> [output directory for the tables]"""
import sys, os, re, glob, csv, gzip, numpy as np
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here)
from count import singlets, blocks
def read(dir):
    S={}
    for f in sorted(glob.glob(dir+"/n?T*.npz")):
        nd,T,c,p=re.match(r"n(\d)T(\d+)c(\d)(.)",os.path.basename(f)).groups(); d=np.load(f); b=S.setdefault((int(nd),int(T),int(c),p),{"dims":{},"E":{},"Z":{}})
        b["dims"].update({int(a):int(n) for a,n in d["dims"]})
        for k in d.files:
            if k[0]=='E': i,Y=map(int,k[1:].split('_')); b["E"].setdefault(i,{})[Y]=d[k]
            if k[0]=='Z': b["Z"][int(k[1:])]={int(a):int(n) for a,n in d[k]}
    return {k:b for k,b in S.items() if any(b["Z"])}
def primaries(S):   # remove the translation descendants, which repeat the levels with one derivative less
    for (nd,T,c,p),b in S.items():
        if nd==0: continue
        a=S.get((nd-1,T,c,p)); b["miss"]=0.; b["prim"]={}; b["zprim"]={}
        if a is None: continue
        for i in b["E"]:
            if i not in a["E"]: continue
            b["prim"][i]={}
            for Y,e in b["E"][i].items():
                k=np.ones(len(e),bool)
                for x in a["E"][i].get(Y,[]):
                    j=np.argmin(np.where(k,abs(e-x),9.)); b["miss"]=max(b["miss"],abs(e[j]-x)); k[j]=False
                b["prim"][i][Y]=e[k]
            b["zprim"][i]={Y:n-a["Z"][i].get(Y,0) for Y,n in b["Z"][i].items()}
def ratio(e):
    s=np.diff(e); return np.minimum(s[1:],s[:-1])/np.maximum(s[1:],s[:-1])
def stat(b,sel,nmin=30):   # mean ratio, error from the scatter between couplings, number of ratios
    x=[];n=0
    for i,E in b.items():
        if not sel(i): continue
        r=[ratio(e) for e in E.values() if len(e)>=nmin]
        if r: r=np.concatenate(r); x.append(r.mean()); n+=len(r)
    return "%.4f +- %.4f (%d ratios)"%(np.mean(x),np.std(x,ddof=1)/np.sqrt(len(x)),n) if len(x)>1 else None
def classical():
    C={}
    for r in csv.DictReader(open(here+"/../black_hole_window_20261229/data/sectors.csv")):
        if r["N"]=="3" and r["n_minus"]=="0" and int(r["Y"])>0: C.setdefault((int(r["n_plus"]),int(r["Theta"]),int(r["c"])),{})[int(r["Y"])]=int(r["cohomology"])
    return C
cplx=lambda i:0<i<1000
def edges(S):   # keep the number of zero modes only where both neighbouring spaces were computed or are empty
    N={nd:singlets(12,max([k[1] for k in S if k[0]==nd]+[3]),nd) for nd in {k[0] for k in S}}
    for (nd,T,c,p),b in S.items():
        Ys=[Y for Y,n in b["dims"].items()]; full=lambda Y:Y in Ys or Y>12 or blocks(N[nd],Y,T,0)[c]==0; b["ok"]=[Y for Y in Ys if full(Y-1) and full(Y+1)]
        has=lambda i,Y:Y in b["E"].get(i,{}) or not b["dims"].get(Y) or not b["dims"].get(Y+1)      # both maps next to Y known at this coupling
        for i in b["Z"]: b["Z"][i]={Y:n for Y,n in b["Z"][i].items() if Y in b["ok"] and has(i,Y) and has(i,Y-1)}
full=lambda b:max((i for i in b["Z"] if i),key=lambda i:len(b["Z"][i]))      # a coupling with the largest range of Y
def write(S,out):
    with gzip.open(out+"/levels.csv.gz","wt",newline="") as f:
        w=csv.writer(f); w.writerow("derivatives Theta c parity coupling Y number_of_levels lowest_levels".split())
        for (nd,T,c,p),b in sorted(S.items()):
            for i,E in sorted(b["E"].items()):
                for Y,e in sorted(E.items()): w.writerow([nd,T,c,p,i,Y,len(e)," ".join("%.7g"%x for x in e[:40])])
    with open(out+"/bps.csv","w",newline="") as f:
        w=csv.writer(f); w.writerow("derivatives Theta c parity Y dimension bps_generic primaries_generic bps_N4 complex_couplings real_couplings".split())
        for (nd,T,c,p),b in sorted(S.items()):
            i=full(b)
            for Y in b["ok"]: w.writerow([nd,T,c,p,Y,b["dims"][Y],b["Z"][i][Y],(b.get("zprim",{}).get(i) or b["Z"][i]).get(Y),b["Z"].get(0,{}).get(Y,""),sum(map(cplx,b["E"])),sum(i>=1000 for i in b["E"])])
if __name__=="__main__":
    S=read(sys.argv[1]); edges(S); primaries(S); C=classical()
    if len(sys.argv)>2: write(S,sys.argv[2])
    for key,b in sorted(S.items()):
        g=b.get("prim") or b["E"]; zz=b.get("zprim") or b["Z"]; z=[b["Z"][i] for i in b["Z"] if i]; f=b["Z"][full(b)]; same=all(f[Y]==n for x in z for Y,n in x.items())
        print(key,"dims",b["dims"],"couplings",sum(map(cplx,b["E"])),"real",sum(i>=1000 for i in b["E"]))
        print("   BPS",{Y:n for Y,n in f.items() if n},"same at all couplings:",same,"| primaries",{Y:n for Y,n in zz.get(full(b),f).items() if n},"| N=4",{Y:n for Y,n in b["Z"].get(0,{}).items() if n}, "| descendants matched to %.0e"%b["miss"] if "miss" in b else "")
        print("   <r> complex",stat(g,cplx),"real",stat(g,lambda i:i>=1000))
        print("   mean sqrt(E1)",{Y:round(float(np.mean([np.sqrt(g[i][Y][0]) for i in g if cplx(i) and len(g[i].get(Y,[]))])),3) for Y in b["E"][next(iter(b["E"]))] if any(cplx(i) and len(g[i].get(Y,[])) for i in g)},"N=4",{Y:round(float(np.sqrt(e[0])),3) for Y,e in g.get(0,{}).items() if len(e)})
    # BPS counts summed over blocks against the classical cohomology
    for (nd,T) in sorted({k[:2] for k in S}):
        tot={}
        for (n2,T2,c,p),b in S.items():
            if (n2,T2)!=(nd,T): continue
            z=b["Z"][full(b)]; m=1 if (T%3==0 and c==0) else 8 if T%3==0 else 3
            for Y,n in z.items(): tot[Y]=tot.get(Y,0)+m*n
        ymax=max(tot); cl={}
        for (n2,T2,c),v in C.items():
            if (n2,T2)==(nd,T):
                for Y,n in v.items(): cl[Y]=cl.get(Y,0)+n*(3 if T%3 else 1 if c==0 else 2)
        print("sum over blocks",(nd,T),{Y:n for Y,n in tot.items() if n},"classical",{Y:n for Y,n in cl.items() if n})
