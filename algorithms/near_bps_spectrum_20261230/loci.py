"""Couplings where the vacuum moduli space opens, and the number of extra BPS states there.
The F-terms read a x_{i+1}x_{i+2} + b x_{i+2}x_{i+1} + c x_i^2 = trace part, a=h0+kappa, b=h0-kappa, c=h1 (three-dimensional Sklyanin algebra).
usage: loci.py <prefix> Y0 Y1 <out.npz>     zero modes of one block at two generic points of every kind of locus"""
import sys, os, numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
w=np.exp(2j*np.pi/3)
def vec(cp): return np.array([cp[0],cp[1]/np.sqrt(3.6),cp[2]/np.sqrt(1.8)])                     # unit vector on the conformal manifold
def point(a,b,c): v=vec(((a-b)/2,c,(a+b)/2)); return v/np.linalg.norm(v)
def normal(n): m=np.array([n[0]-n[1],n[2]*np.sqrt(3.6),(n[0]+n[1])*np.sqrt(1.8)],complex); return m/np.linalg.norm(m)   # line n.(a,b,c)=0
flex=[point(1,-w**k,0) for k in range(3)]+[point(0,1,-w**k) for k in range(3)]+[point(-w**k,0,1) for k in range(3)]
LINES={"anti":[(1,-1,0)],"diagonal":[(0,0,1)]+[(1,1,w**j) for j in range(3)],"twisted":[(1,0,0),(0,1,0)]+[(1,w**i,w**j) for i in (1,2) for j in range(3)],
 "cubes":[(1,1,0)]+[(1,1,-2*w**j) for j in range(3)]}      # h equivalent to a sum of three cubes: h0=0, h1=w^j h0
NORMALS={k:np.array([normal(n) for n in v]) for k,v in LINES.items()}
corner=[point(0,0,1)]+[point(1,1,w**j) for j in range(3)],[point(1,0,0),point(0,1,0)]+[point(1,w**i,w**j) for i in (1,2) for j in range(3)]      # Fermat cubics; Tr phi1 phi2 phi3 and its images
POINTS={"N4":np.array(flex[:1]),"order3":np.array(flex[1:]),"fermat":np.array(corner[0]),"monomial":np.array(corner[1])}
NAMES=("anti","diagonal","twisted","N4","order3","fermat","monomial")
def dist2(v,k,members=None): m=slice(None) if members is None else members; return (abs(NORMALS[k][m]@v)**2).min() if k in NORMALS else 1-(abs(POINTS[k][m].conj()@v)**2).max()
def on(name,j,seed=0):      # a generic coupling on a locus
    if name in POINTS: v=POINTS[name][j]
    else: g=np.random.default_rng(seed); v=g.normal(size=3)+1j*g.normal(size=3); m=NORMALS[name][j]; v=v-m.conj()*(m@v); v/=np.linalg.norm(v)
    return v[0],v[1]*np.sqrt(3.6),v[2]*np.sqrt(1.8)
if __name__=="__main__":
    from spectrum import Block, coupling, pairs
    B=Block(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])); D={}; E,z,_=pairs(B,coupling(1)); R={Y:len(e) for Y,e in E.items()}; print("generic",z)
    # blocks with a flavour charge (name ends in x) are permuted by the discrete group which maps the members of a locus to each other: compute every member
    size={k:len(NORMALS[k] if k in NORMALS else POINTS[k]) for k in NAMES}
    todo=[(n,j,j) for n in NAMES for j in range(size[n])] if sys.argv[1].endswith("x") else [(n,j,s) for n in NAMES for j,s in {(0,0),(size[n]//2,1)}]
    for name,j,s in todo:
        cp=on(name,j,s); E,z,g=pairs(B,cp,1e-10); D[f"{name}_{j}_{s}"]=np.array([[Y,R[Y]-len(e)] for Y,e in E.items()]); print(name,j,s,"extra zero modes in pairs",{Y:R[Y]-len(e) for Y,e in E.items()},"cut %.0e %.0e"%(max(x[0] for x in g.values()),min(x[1] for x in g.values())),flush=True)
    np.savez(sys.argv[4],**D)
