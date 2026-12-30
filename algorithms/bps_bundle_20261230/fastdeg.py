"""Degree of one BPS bundle on a random line with the Cholesky method, for larger blocks:  fastdeg.py <prefix> Y0 Y1 Y rank nt nphi seed processes"""
import sys, os, numpy as np; from multiprocessing import Pool
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from curv import big; from berry import BBlock
def f(a): v,e,w=a; return w*np.trace(big(B,Y,v,[e],k)[0][0,0]).real
if __name__=="__main__":
    Y0,Y1,Y,k,nt,nf,seed,np_=map(int,sys.argv[2:10]); B=BBlock(sys.argv[1],Y0,Y1); g=np.random.default_rng(seed); u,_=np.linalg.qr(g.normal(size=(3,2))+1j*g.normal(size=(3,2))); a,b=u[:,0],u[:,1]; x,wx=np.polynomial.legendre.leggauss(nt); J=[]
    for t,w in zip((x+1)/2,wx/2):
        for p in 2*np.pi*(np.arange(nf)+.5)/nf: c,s=np.sqrt(1-t),np.sqrt(t)*np.exp(1j*p); J.append((c*a+s*b,-np.conj(s)*a+c*b,w/nf))
    with Pool(np_) as P: print(sys.argv[1].split('/')[-1],"Y",Y,"rank",k,"degree %.5f"%sum(P.imap_unordered(f,J,1)),"nodes",nt,nf,"line",seed,flush=True)
