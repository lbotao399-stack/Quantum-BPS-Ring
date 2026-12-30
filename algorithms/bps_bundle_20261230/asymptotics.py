import numpy as np, sys
from mpmath import polylog, mp
z=complex(polylog(2,np.exp(2j*np.pi/3))); c=32*np.pi**3/243; print("prediction",(8/9)*(3*z-np.pi**2/6)*np.exp(1j*np.pi/3)/(2*c)**(2/3), "ln|W| coefficient",(3*c/(2*c)**(2/3)*np.exp(1j*np.pi/3)*-1j))
def val(j,x0,G):       # saddle in complex x=exp(-s): Newton on d/ds of log integral + j s, exact colour integral
    th=2*np.pi*np.arange(G)/G; d=2*(1-np.cos(th))
    def L(s):
        k=np.arange(1,int(34/(2*s.real))+8); x=np.exp(-s*k); D=1/(1-x**3)**2; g=(1-(1-x**2)**3*D)/k; a=(3*x**4-x**6)*D; C=np.zeros(G,complex); H=np.zeros(G,complex)
        for i in range(0,len(k),400): m=np.cos(np.outer(th,k[i:i+400])); C+=2*m@g[i:i+400]; H+=2*m@a[i:i+400]
        q=C.real.max(); e=np.exp(C-q)*d; f=np.fft.fft(e); fh=np.fft.fft(e*H); z=(f**3).sum(); return np.log(z)+3*q+2*g.sum()-3*np.log(G)-np.log(6),(3*(f**2*fh).sum()+2*a.sum()*z)/z
    s=x0
    for _ in range(12):
        h=1e-3*abs(s.real); p,m,o=L(s+h)[0],L(s-h)[0],L(s)[0]; d1=(p-m)/(2*h)+j; d2=(p+m-2*o)/h**2; s=s-d1/d2
        if abs(d1/d2)<1e-9: break
    return s,L(s)
for j in (10**4,10**5,10**6,10**7):
    w=(2*c/j)**(1/3)*np.exp(-1j*np.pi/6); s,(l,g)=val(j,w-2j*np.pi/3,int(sys.argv[1]) if len(sys.argv)>1 else 512); print(j,"w",s,"<G>/j^(2/3)",g/j**(2/3),"Re(log+js)/j^(2/3) %.4f"%((l+j*s).real/j**(2/3)),flush=True)
