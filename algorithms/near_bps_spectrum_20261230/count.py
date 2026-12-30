"""Number of SU(3) singlets with Y letters, weight Theta, Z3 charge c and nd derivatives of one kind, from the Weyl integral."""
import sys, numpy as np
def singlets(Ymax,Tmax,nd=0,M=40):
    a=2*np.pi*np.arange(M)/M; A,B=np.meshgrid(a,a); A,B=A.ravel(),B.ravel(); roots=[A-B,B-A,2*A+B,-2*A-B,A+2*B,-A-2*B]; w=np.exp(1j*np.array(roots+[0*A,0*A]))
    haar=np.abs(np.prod([1-np.exp(1j*r) for r in roots[::2]],axis=0))**2/(6*M*M); om=np.exp(2j*np.pi/3)
    base=[(1,k,0) for k in range(3)]+[(2,-k,1) for k in range(3)]+[(3,0,0)]; let=[(d,t,k,f) for d in range(nd+1) for t,k,f in base]+[(d,0,0,1) for d in range(1,nd+1)]
    out=np.zeros((3,nd+1,Ymax+1,Tmax+1),complex)
    for z in range(2):
        P=np.zeros((M*M,nd+1,Ymax+1,Tmax+1),complex); P[:,0,0,0]=1
        for d,t,k,f in let:
            for m in range(8):
                x=(w[m]*om**(z*k))[:,None,None]; Q=P if not f else P.copy()
                for y in range(1,Ymax+1): Q[:,d:,y,t:]+=x*(P if f else Q)[:,:nd+1-d,y-1,:Tmax+1-t]
                P=Q
        out[z]=np.tensordot(haar,P,axes=(0,0))
    out[2]=out[1].conj(); N=np.array([sum(out[z]*om**(-z*c) for z in range(3))/3 for c in range(3)]); assert abs(N-np.round(N.real)).max()<1e-4
    return np.round(N.real).astype(int)[:,nd]
def blocks(N,Y,T,shift):   # sizes of the (c,s) blocks: shift-symmetric for Theta=0 mod 3, else the c sectors
    n=N[:,Y,T]
    if T%3: return [int(x) for x in n]
    return [int(n[0]-2*n[1]//3), int(n[1]//3), int(n[2]//3)]
if __name__=="__main__":
    for nd,Tm,Ym in ((0,12,11),(1,9,10),(2,7,9),(3,5,8)):
        N=singlets(Ym,Tm,nd)
        for T in range(3,Tm+1): print("derivatives",nd,"Theta",T,{Y:blocks(N,Y,T,0) for Y in range(2,Ym+1)})
