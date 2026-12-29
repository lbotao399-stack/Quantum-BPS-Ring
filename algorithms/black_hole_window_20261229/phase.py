# statistics (-1)^F along the T-charge q (n+- -> n+- + q, theta_i -> theta_i - q, all four index charges fixed) from the five-charge saddle
# S = -NN sum_k (1-t^k)^3/(k (1-p^k)^2) + 2 nu w - i ph Theta , p=e^-w, t=e^{i ph}; stationarity of |chi_5| along q: Re(2w + 3 i ph)=0
import numpy as np
K=np.arange(1,6001)
def S(w,ph,nu,Th,NN):
    t=np.exp(1j*ph*K);p=np.exp(-w*K); return -NN*np.sum((1-t)**3/(K*(1-p)**2))+2*nu*w-1j*ph*Th
def gr(w,ph,NN):
    t=np.exp(1j*ph*K);p=np.exp(-w*K); return np.array([NN*np.sum((1-t)**3*2*p/(1-p)**3), NN*np.sum(3*(1-t)**2*1j*t/(1-p)**2)])
# unknowns: w,ph (complex), Theta (real) ; equations: dS/dw=0, dS/dph=0, Re(2w+3i ph)=0
def solve(nu,NN,x):
    def eq(v):
        w=v[0]+1j*v[1]; ph=v[2]+1j*v[3]; g=gr(w,ph,NN); a=(g[0]+2*nu)/nu; b=(g[1]-1j*v[4])/v[4]; return np.array([a.real,a.imag,b.real,b.imag,(2*w+3j*ph).real])
    v=np.array(x,float)
    for it in range(100):
        f=eq(v); Jm=np.zeros((5,5)); 
        for i in range(5):
            h=1e-6*max(abs(v[i]),1e-2); d=v.copy(); d[i]+=h; Jm[:,i]=(eq(d)-f)/h
        s=np.linalg.solve(Jm,f); lam=min(1,0.2/np.max(abs(s)/np.maximum(abs(v),.05))); v=v-lam*s
        if np.max(abs(f))<1e-9: return v,True
    return v,False
if __name__=="__main__":
    G3=1.45708+1j*1.45708*np.tan(.56063*np.pi/3)
    for N in (2,3,4,5,8):
        NN=N*N-1
        for nu in (1e6,1e5,1e4,3000,1000,300,100,30):
            X=(NN*nu*nu)**(1/3)*G3; w=X/nu
            if nu==1e6: x=[w.real,w.imag,.708*np.pi,2*w.real/3,3.0*NN**(1/3)*nu**(2/3)]
            v,ok=solve(nu,NN,x)
            if not ok:
                x=[w.real,w.imag,x[2],2*w.real/3,x[4]*(nu/xn)**(2/3)]; v,ok=solve(nu,NN,x)
            if ok:
                x=list(v); xn=nu; w=v[0]+1j*v[1]; ph=v[2]+1j*v[3]; st=(2*w+3j*ph).imag/np.pi; eps=abs(st-2); print("N=%d nu=%8.0f Theta=%9.1f j=%10.0f  S5=%8.1f  stat phase/pi per q=%.4f  eps=%.4f  window=%.2f  mean order>=%.2f"%(N,nu,v[4],6*nu+2*v[4],S(w,ph,nu,v[4],NN).real,st,eps,1/eps,2/np.pi/eps))
            else: print(N,nu,"no convergence")
