"""Vacua of the SU(3) theory at a coupling: smallest F- and D-terms over all traceless 3x3 matrices of unit norm, no ansatz.  python3 -I novacuum.py"""
import sys, os, numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from scipy.optimize import least_squares
from vacua import F
from loci import on
from spectrum import coupling
tl=lambda m:m-np.trace(m)/3*np.eye(3)
def smallest(cp,starts=12):
    def f(z): x=[tl(m) for m in (z[:27]+1j*z[27:]).reshape(3,3,3)]; return np.r_[np.array([tl(m) for m in F(x,cp)]).ravel().view(float),np.array(sum(m@m.conj().T-m.conj().T@m for m in x)).ravel().view(float),sum(np.linalg.norm(m)**2 for m in x)-1]
    return min(np.sqrt(2*least_squares(f,np.random.default_rng(s).normal(size=54)/5,max_nfev=300).cost) for s in range(starts))
if __name__=="__main__":
    for n,j in (("anti",0),("diagonal",1),("twisted",3),("cubes",0),("cubes",1)): print(n,j,"%.1e"%smallest(on(n,j,3)),flush=True)
    print("generic coupling %.1e"%smallest(coupling(1)))
