"""Largest pairing of classical Leigh-Strassler classes allowed by q -> q+r, 2J_L -> 2J_L-1 (r>=1) at fixed index charges."""
import csv
from collections import defaultdict
from pathlib import Path
root=str(Path(__file__).resolve().parent/'data')+'/'
S=defaultdict(dict);mult={}
for f in('universal.csv','sectors.csv'):
    for x in csv.DictReader(open(root+f)):
        k=tuple(int(x[c]) for c in('N','n_plus','n_minus','Theta','c')); mult[k]=int(x['multiplicity']); S[k]
        if int(x['Y'])>=0 and int(x['cohomology']): S[k][int(x['Y'])]=int(x['cohomology'])
K=defaultdict(lambda:defaultdict(int))
for x in csv.DictReader(open(root+'cartan_kernel.csv')): K[tuple(int(x[c]) for c in('N','n_plus','n_minus','Theta'))][int(x['Y'])]+=int(x['classes'])
full={}
for k in S:
    if k[3]%3==0 and not((k[:4]+(0,) in S) and (k[:4]+(1,) in S)): continue
    d=full.setdefault(k[:4],defaultdict(int))
    for y,v in S[k].items(): d[y]+=v*mult[k]//(1 if k[1]==k[2] else 2)
for N in (3,4):
  for J in (0,1,2):
    for tot in range(6,16):
        ch=[]
        for q in range(0,tot//3+1):
            k=(N,q+J,q,tot-3*q)
            if k not in full:
                if tot-3*q<=0 : continue
                ch=None;break
            ch.append((q,k,full[k]))
        if not ch: continue
        lev=3*J+2*tot
        # table 2J_L -> q -> count
        t=defaultdict(dict); h=defaultdict(int)
        for q,k,d in ch:
            for y,v in d.items(): s=J+2*q+k[3]-y; t[s][q]=v; h[s]+=v
        T=sum(h.values()); 
        # crude Morse: survivors at s >= h[s]-h[s+1]-h[s-1]; index alternating
        I=abs(sum((-1)**s*v for s,v in h.items()))
        M=sum(max(0,h[s]-h.get(s+1,0)-h.get(s-1,0)) for s in list(h))
        # maximal number of lifted pairs: bipartite flow between (q,s)->(q+r,s-1), r>=1
        import itertools
        nodes=[(q,s,v) for s in t for q,v in t[s].items()]
        # max flow simple
        cap=defaultdict(dict)
        # each node may be source in one lifting and target in another: general matching; states even s vs odd s bipartite
        for q,s,v in nodes:
            if s%2==0: cap['S'][(q,s)]=v
            else: cap[(q,s)]['T']=v
        for (q,s,v) in nodes:
            for (q2,s2,v2) in nodes:
                if s2==s-1 and q2>q:
                    a,b=((q,s),(q2,s2)) if s%2==0 else ((q2,s2),(q,s))
                    cap[a][b]=min(v,v2)
        flow=0
        while True:
            par={'S':None};st=['S']
            while st and 'T' not in par:
                u=st.pop(0)
                for w,c in cap[u].items():
                    if c>0 and w not in par: par[w]=u;st.append(w)
            if 'T' not in par: break
            f=10**9;w='T'
            while par[w] is not None: f=min(f,cap[par[w]][w]);w=par[w]
            w='T'
            while par[w] is not None: cap[par[w]][w]-=f;cap[w][par[w]]=cap[w].get(par[w],0)+f;w=par[w]
            flow+=f
        print(N,"J_R",J,"j",lev,"total",T,"|I4|",I,"largest pairing",2*flow,"protected",T-2*flow,"%.2f"%((T-2*flow)/T),{s:t[s] for s in sorted(t)})
