# index of the pure SU(N) vector multiplet: contour integral against sum over the coroot lattice (pq)^{N|b|^2/2+(rho,b)}
import itertools, sys
from collections import defaultdict
def lattice(N,D):
    r=defaultdict(int); R=int((2*D)**.5)+3
    for b in itertools.product(range(-R,R+1),repeat=N-1):
        v=b+(-sum(b),); e2=N*sum(x*x for x in v)+sum((N-1-2*i)*x for i,x in enumerate(v))
        assert e2%2==0
        if e2//2<=D: r[e2//2]+=1
    return dict(sorted(r.items()))
def integral(N,D): # coefficients p^a q^b, a,b<=D, exact Laurent polynomials in N-1 torus variables; prod_alpha (z;p)(1/z... ) with letters: ghost jets (1-1/((1-p)(1-q))) and b (pq/((1-p)(1-q)))
    # single letter f=1-(1-pq)/((1-p)(1-q)) = -sum_{n>=1}(p^n+q^n)
    from functools import reduce
    roots=[(i,j) for i in range(N) for j in range(N) if i!=j]
    P={(0,)*N+(0,0):1}
    def mul(P,w,a,b): # multiply by (1 - z^w p^a q^b)
        Q=defaultdict(int)
        for k,c in P.items():
            Q[k]+=c; e=k[N]+a; g=k[N+1]+b
            if e<=D and g<=D: Q[tuple(x+y for x,y in zip(k[:N],w))+(e,g)]-=c
        return {k:c for k,c in Q.items() if c}
    for n in range(1,D+1):
        for (a,b) in((n,0),(0,n)):
            for _ in range(N-1): P=mul(P,(0,)*N,a,b)
            for i,j in roots: P=mul(P,tuple((k==i)-(k==j) for k in range(N)),a,b)
    # Haar projection: multiply by prod_{i<j}(1-z_i/z_j), take constant term
    for i in range(N):
        for j in range(i+1,N): P=mul(P,tuple((k==i)-(k==j) for k in range(N)),0,0)
    return {k[N:]:c for k,c in P.items() if not any(k[:N])}
if __name__=="__main__":
    for N,D in((2,7),(3,4)):
        I=integral(N,D); L=lattice(N,D); assert I=={(e,e):c for e,c in L.items()}; print("SU(%d): direct projection through p^%d q^%d agrees with lattice sum"%(N,D,D),L)
    for N,D in((2,21),(3,21),(4,16),(5,12)):
        L=lattice(N,D); cl=defaultdict(list)
        for e,c in L.items(): cl[e%N].append("%d x^%d"%(c,e) if c>1 else "x^%d"%e)
        print("SU(%d), x=pq, one-instanton grading mod %d:"%(N,N),dict(sorted(cl.items())))
