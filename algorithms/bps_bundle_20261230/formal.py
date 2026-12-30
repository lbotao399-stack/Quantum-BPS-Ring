"""Universal multi-trace complex with letters d^n X/n!, colour number N in the trace part, no trace relations.
formal.py ND Theta c Y out : words at Y-1,Y,Y+1 and the four parts of Q (commutator, h1, h0, gauge) as sparse matrices."""
import sys, numpy as np, scipy.sparse as sp, pickle
from math import factorial, sqrt
N=3
der=lambda l:0 if l<7 else (l-7)//8+1
base=lambda l:l if l<7 else (7 if (l-7)%8==0 else (l-7)%8-1)
let=lambda b,d:b if d==0 else 7+8*(d-1)+(0 if b==7 else b+1)
wt=lambda l:(1,1,1,2,2,2,3,0)[base(l)]
ch=lambda l:(0,1,2,0,2,1,0,0)[base(l)]            # charge mod 3, psi_i opposite to phi_i
fer=lambda l:base(l)==7 or 3<=base(l)<6
def norm2(l): S=(1,1,1,2,2,2,3,0)[base(l)]; d=der(l); return factorial(d+S-1)/factorial(d)
def cyc(w):     # canonical rotation of a trace with sign, 0 if it vanishes
    n=len(w); f=[fer(x) for x in w]; F=sum(f); best=w; sg=1; s=1; cur=list(w); z=False
    for k in range(1,n):
        a=cur.pop(0); cur.append(a)
        if fer(a) and (F-1)%2: s=-s
        t=tuple(cur)
        if t<best: best=t; sg=s
        elif t==w and s<0: return None,0
    return best,sg
def canon(ts):   # multi-trace word: list of traces in the given order
    out=[]; sg=1
    for t in ts:
        if len(t)<2: return None,0
        b,s=cyc(tuple(t));
        if s==0: return None,0
        out.append(b); sg*=s
    par=[sum(map(fer,t))%2 for t in out]
    for i in range(1,len(out)):
        j=i
        while j>0 and out[j-1]>out[j]:
            if par[j] and par[j-1]: sg=-sg
            out[j-1],out[j]=out[j],out[j-1]; par[j-1],par[j]=par[j],par[j-1]; j-=1
    for i in range(1,len(out)):
        if out[i]==out[i-1] and par[i]: return None,0
    return tuple(out),sg
def words(ND,Th,c,Y):
    L=7+8*ND; nk={}
    for n in range(2,Y+1):
        def go(w,th,d):
            r=n-len(w)
            if d>ND or th+max(0,r-(ND-d))>Th: return
            if r==0:
                t=tuple(w); b,s=cyc(t)
                if s and b==t: nk.setdefault(n,[]).append((t,th,d,sum(map(ch,t))%3))
                return
            for l in range(w[0] if w else 0,L): go(w+[l],th+wt(l),d+der(l))
        go([],0,0)
    al=[(n,)+x for n in sorted(nk) for x in nk[n]]; res=[]
    def add(s,ts,y,t,d,q):
        if y==0:
            if t==0 and d==0 and q%3==0:
                w,sg=canon(ts)
                if sg: res.append(w)
            return
        for i in range(s,len(al)):
            n,w,th,dd,k=al[i]
            if n>y: break
            if n==y-1 or th>t or dd>d: continue
            add(i,ts+[w],y-n,t-th,d-dd,q-k)
    add(0,[],Y,Th,ND,c); return sorted(set(res))
def terms(l):    # Q letter = sum coef * X Y ; type
    b,D=base(l),der(l); o=[]
    if b==7:
        for e in range(1,D): o.append((3,let(7,e),let(7,D-e),1.))
        return o
    for e in range(1,D+1): o+= [(3,let(7,e),let(b,D-e),1.),(3,let(b,D-e),let(7,e),1. if 3<=b<6 else -1.)]
    def comm(ty,X,Z,s):
        for e in range(D+1): o.extend([(ty,let(X,e),let(Z,D-e),1.),(ty,let(Z,e),let(X,D-e),s)])
    if 3<=b<6:
        k=b-3; i,j=(k+1)%3,(k+2)%3; comm(0,i,j,-1.); comm(2,i,j,1.); o.extend((1,let(k,e),let(k,D-e),1.) for e in range(D+1))
    elif b==6:
        for k in range(3): comm(3,k,3+k,-1.)
    return o
TM={}
def Qword(w):
    out=[{} for _ in range(4)]; sgn=1
    for ti,t in enumerate(w):
        for p,l in enumerate(t):
            if l not in TM: TM[l]=[(ty,X,Z,v*sqrt(norm2(X)*norm2(Z)/norm2(l))) for ty,X,Z,v in terms(l)]
            for ty,X,Z,v in TM[l]:
                a,s=canon(w[:ti]+(t[:p]+(X,Z)+t[p+1:],)+w[ti+1:])
                if s: out[ty][a]=out[ty].get(a,0)+sgn*s*v
                rest=t[:p]+t[p+1:]
                if len(rest)>=2:   # trace part: (XZ) placed in front of its trace
                    pre=sum(map(fer,t[:p]))%2; pq=(fer(X)+fer(Z))%2; a,s=canon(w[:ti]+((X,Z),rest)+w[ti+1:])
                    if s: out[ty][a]=out[ty].get(a,0)-sgn*s*v/N*(-1 if pre and pq else 1)
            if fer(l): sgn=-sgn
    return out
def matrices(W0,W1):
    ix={w:i for i,w in enumerate(W1)}; R=[([],[],[]) for _ in range(4)]
    for j,w in enumerate(W0):
        for t,o in enumerate(Qword(w)):
            for a,v in o.items():
                if abs(v)>1e-14: R[t][0].append(ix[a]); R[t][1].append(j); R[t][2].append(v)
    return [sp.csr_matrix((r[2],(r[0],r[1])),shape=(len(W1),len(W0))) for r in R]
if __name__=="__main__":
    ND,Th,c,Y=map(int,sys.argv[1:5]); W=[words(ND,Th,c,y) for y in (Y-1,Y,Y+1)]; print("words",[len(w) for w in W],flush=True)
    A=matrices(W[0],W[1]); B=matrices(W[1],W[2]); print("nnz",sum(m.nnz for m in B),flush=True)
    v=[.3+.2j,.5-.4j,-.3+.6j]; q=lambda M:v[0]*M[0]+v[1]*M[1]+v[2]*M[2]+M[3]; print("Q^2",abs(q(B)@q(A)).max()); pickle.dump((W[1],A,B),open(sys.argv[5],"wb"))
