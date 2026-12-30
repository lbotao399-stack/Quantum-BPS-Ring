"""Berry curvature between monotone and fortuitous states.  mix.py <prefix> Y <universal.pkl> <prefix of the overlap file> ncouplings <out.npz> <number of BPS states>"""
import sys, os, pickle, numpy as np; from scipy.linalg import solve_triangular
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../near_bps_spectrum_20261230']
from berry import BBlock, frame; from curv import big
nm,Y,pkl,ev,nc,out=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4],int(sys.argv[5]),sys.argv[6]; S3=np.array([1,np.sqrt(3.6),np.sqrt(1.8)])
B=BBlock(nm,Y-1,Y+1); W,A,Bm=pickle.load(open(pkl,'rb')); f=open(f"{ev}_E{Y}",'rb'); nw,n=map(int,np.fromfile(f,'u8',2)); E=solve_triangular(B.L[Y],np.array(np.memmap(f"{ev}_E{Y}",'f8','r',16,(nw,n))[:,B.sel[Y]]).T,lower=True)
k=int(sys.argv[7]); D={}
def bigV(v,es): return big(B,Y,v,es,k,True)
def kerproj(Q,X):       # component of the columns of X in ker Q, by conjugate gradients on Q Q^+ z = Q X
    QH=Q.conj().T.tocsr(); b=Q@X; z=np.zeros_like(b); r=b.copy(); p=r.copy(); rs=(abs(r)**2).sum(0); r0=rs.copy()+1e-300
    for it in range(6000):
        q=Q@(QH@p); a=rs/np.maximum((p.conj()*q).sum(0).real,1e-300); z+=a*p; r-=a*q; rn=(abs(r)**2).sum(0); p=r+(rn/np.maximum(rs,1e-300))*p; rs=rn
        if (rs<1e-22*r0).all(): break
    return X-QH@z,it
for i in range(1,nc+1):
    g=np.random.default_rng(900+i); v=g.normal(size=3)+1j*g.normal(size=3); v/=np.linalg.norm(v); f=np.linalg.qr(g.normal(size=(2,2))+1j*g.normal(size=(2,2)))[0]; x,y=frame(v); es=[f[0,0]*x+f[1,0]*y,f[0,1]*x+f[1,1]*y]
    F,G,_,V=bigV(v,es); Q=(S3[0]*v[0]*Bm[0]+S3[1]*v[1]*Bm[1]+S3[2]*v[2]*Bm[2]+Bm[3]).tocsr(); R,it=kerproj(Q,E.T.conj()@V+0j); _,s,U=np.linalg.svd(R,full_matrices=False); m=int((s>1e-5).sum()); U=U.conj().T      # first m columns: monotone
    F=np.einsum('ai,mnab,bj->mnij',U.conj(),F,U); G=U.conj().T@G@U; D[f"F{i}"]=F; D[f"G{i}"]=G; D["m"]=m; D[f"s{i}"]=s
    h=F[0,0]; w,u=np.linalg.eigh(-G); w2,u2=np.linalg.eigh(h); tr=lambda a:np.sqrt((abs(a)**2).mean())
    print(i,"mono",m,"of",k,"sv %.1e/%.1e"%(s[m-1],s[m] if m<k else 0),"it",it,"| rms offdiag F: MM %.2f FF %.2f MF %.2f | G MM %.3f FF %.3f MF %.3f"%(tr(h[:m,:m]-np.diag(np.diag(h[:m,:m]))),tr(h[m:,m:]-np.diag(np.diag(h[m:,m:]))),tr(h[:m,m:]),tr(G[:m,:m]-np.diag(np.diag(G[:m,:m]))),tr(G[m:,m:]-np.diag(np.diag(G[m:,m:]))),tr(G[:m,m:])),"\n   N",w.round(2),"mono weight",(abs(u[:m])**2).sum(0).round(2),"\n   F mono weight",(abs(u2[:m])**2).sum(0).round(2),flush=True); np.savez(out,**D)
