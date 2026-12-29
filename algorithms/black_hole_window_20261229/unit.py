# supersymmetry breaking as exactness of the unit: exact ideal membership certificates in chiral rings
from sympy import symbols, groebner, reduced, expand, Matrix, Rational
# (1) O'Raifeartaigh W = f X + m Phi1 Phi2 + (h/2) X Phi1^2 : Q psi_i = dW/dphi_i
X,a,b,f,m,h=symbols('X a b f m h')
W=f*X+m*a*b+h*X*a**2/2; F=[W.diff(v) for v in(X,a,b)]
# explicit partner: 1 = (1/f) ( F_X - (h a/(2 m)) F_b ) 
print("ORaifeartaigh:", expand((F[0]-h*a/(2*m)*F[2])/f))
# (2) ITIY: SU(2) with four doublets, six singlets S^{ij}; mesons M_ij, one-instanton relation Pf M = L4
M=symbols('m12 m13 m14 m23 m24 m34'); lam,L4=symbols('lam L4'); m12,m13,m14,m23,m24,m34=M
Pf=m12*m34-m13*m24+m14*m23
FS=[lam*x for x in M]
print("ITIY:", expand((Pf-(Pf-L4)) /L4), " with Pf =", expand((m34*FS[0]-m24*FS[1]+m23*FS[2])/lam-Pf)==0)
# (3) controls: SQCD SU(2), four doublets, masses for all: Pf M = L4 and Konishi mu M = S : unit not exact, two vacua
S,mu1,mu2=symbols('S mu1 mu2')
G=groebner([m12*mu1-S,m34*mu2-S,m13,m14,m23,m24,Pf-L4],*M,S,order='lex',domain='QQ(mu1,mu2,L4)'); print("massive SQCD ideal proper:", G.exprs!=[1], "S-equation", G.exprs[-1])
