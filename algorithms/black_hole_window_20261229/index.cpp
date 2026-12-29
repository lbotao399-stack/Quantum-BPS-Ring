// SU(3): exact Tr (-1)^Y [C] at fixed (n+,n-,Theta) by contour integral in long double. args J G out
// C acts on adjoint-valued letters X -> -X^T for the superfield C (ghost); component signs: superfield commutator structure is preserved by C-> -C^T on ghosts
// with graded transpose: matter letters (|S|=1) X->+X^T, |S|=2: -X^T?? sign handled by requiring Q0-equivariance: Q C = C C. For odd C: (CC)^T = -C^T C^T so C->-C^T gives Q ok for the full superfield. Components inherit the SAME sign -1 (theta commute with C op).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long double R; typedef complex<R> C;
int main(int ac,char**av){ int J=atoi(av[1]),G=atoi(av[2]); R rp=atof(av[3]),ru=atof(av[4]); int NP=J/3+1,NU=J/2+1; int PP=1,PU=1; while(PP<NP*2+2)PP*=2; while(PU<NU*3+2)PU*=2; 
 // three angles: p,q,u ; p=q radii
 vector<C> W((size_t)PP*PP*PU),T((size_t)PP*PP*PU); R bin[4]={1,3,3,1};
 #pragma omp parallel for collapse(2) schedule(dynamic,1)
 for(int a=0;a<PP;a++)for(int b=0;b<PP;b++)for(int c=0;c<PU;c++){ C p=polar(rp,2*M_PIl*a/PP),q=polar(rp,2*M_PIl*b/PP),u=polar(ru,2*M_PIl*c/PU);
  // power sums of letters weighted by (-1)^Y and Bose/Fermi: log of  prod_{bos} 1/(1+x z) prod_{fer}(1-x z)... = sum_k z^k/k * s_k , bos: (-x)^k, fer: -(x)^k... fermion factor (1+(-x)z)->sum -(x z)^k/k
  int KM=60; vector<C> s(KM+1); C pk=1,qk=1,uk=1; for(int k=1;k<=KM;k++){pk*=p;qk*=q;uk*=u; C d=1.0L/((1.0L-pk)*(1.0L-qk)); C be=(3.0L*uk+uk*uk*uk)*d, fe=(1.0L+3.0L*uk*uk)*d-1.0L; s[k]=((k&1)?-be:be)-fe; }
  auto lg=[&](C z){C r=0,zk=1;for(int k=1;k<=KM;k++){zk*=z;r+=s[k]*zk/(R)k;}return r;};
  static thread_local vector<C> E,g; E.assign(G,0);g.assign(G,0); for(int e=0;e<G;e++)g[e]=exp(lg(polar(1.0L,2*M_PIl*e/G)));
  for(int e=0;e<G;e++)E[e]=(1.0L-polar(1.0L,2*M_PIl*e/G))*g[e]*(1.0L-polar(1.0L,-2*M_PIl*e/G))*g[(G-e)%G];
  C I=0;for(int i=0;i<G;i++)for(int j=0;j<i;j++)I+=E[i]*E[j]*E[i-j]; I*=2.0L/G/G; C g1=g[0]; W[((size_t)a*PP+b)*PU+c]=I*g1*g1/6.0L;
  // twisted: orbit group. adjoint of SU(3) under g=diag(z,1,1/z) composed with C(antidiagonal transpose): letters X-> -X^T'
  // eigen: odd powers k: tr_adj((gC)^k); even: tr_adj(g'^k). (gC) preserves weights: action on weights alpha -> -w0 alpha: roots e1-e2<->e2-e3 swapped, e1-e3 fixed; cartan: swapped.
  // use generic: (gC)^2 = Ad(h) with h=diag(z^2..): pair (e12,e23): block with square z^1*z^1... each root e12 has weight zeta, e23 zeta, e13 zeta^2 under g.
  // pair contributes only even k: 2*zeta^k (k even); e13: eigenvalue eps13*zeta^2; cartan: eigenvalues +c1,+c2.
  // For automorphism (pinned diagram aut) sigma: e12<->e23, e13->-e13, H: swap -> +1,-1. Here C equals this up to inner (outer class unique). 
  R wsum=0; C It=0; int GG=G; vector<C> A2(GG),A1(GG); 
  // letter generating log for eigenvalue v (phase*zeta^m): lg(v)
  for(int e=0;e<GG;e++){ C z=polar(1.0L,2*M_PIl*e/GG);
    // factors: e13:v=-z^2, e31:v=-z^-2; pair12: sqrt eigenvalues +z,-z ; pair21: +1/z,-1/z; cartan +1,-1
    C L=lg(-z*z)+lg(-1.0L/(z*z))+lg(z)+lg(-z)+lg(1.0L/z)+lg(-1.0L/z)+lg(C(1))+lg(C(-1));
    // twisted Haar: det(1-Ad(g sigma)) on n^+ + n^- : (1+z^2)(1+z^-2)(1-z^2)(1-z^-2) /|W^sigma|=2, normalised
    C h=(1.0L+z*z)*(1.0L+1.0L/(z*z))*(1.0L-z*z)*(1.0L-1.0L/(z*z));
    It+=h*exp(L); wsum+=h.real(); }
  T[((size_t)a*PP+b)*PU+c]=It/wsum; }
 // DFT
 auto dft=[&](vector<C>&X){ 
  vector<C> Y(X.size()); // u
  vector<C> wu(PU),wp(PP); for(int i=0;i<PU;i++)wu[i]=polar(1.0L,-2*M_PIl*i/PU); for(int i=0;i<PP;i++)wp[i]=polar(1.0L,-2*M_PIl*i/PP);
  #pragma omp parallel for
  for(int i=0;i<PP*PP;i++)for(int t=0;t<PU;t++){C s=0;for(int c=0;c<PU;c++)s+=X[(size_t)i*PU+c]*wu[(long)c*t%PU];Y[(size_t)i*PU+t]=s/(R)PU;}
  X=Y;
  #pragma omp parallel for
  for(int i=0;i<PP*PU;i++){int b=i/PU,t=i%PU; for(int n=0;n<PP;n++){C s=0;for(int a=0;a<PP;a++)s+=X[((size_t)a*PP+b)*PU+t]*wp[(long)a*n%PP];Y[((size_t)n*PP+b)*PU+t]=s/(R)PP;}}
  X=Y;
  #pragma omp parallel for
  for(int i=0;i<PP*PU;i++){int a=i/PU,t=i%PU; for(int n=0;n<PP;n++){C s=0;for(int b=0;b<PP;b++)s+=X[((size_t)a*PP+b)*PU+t]*wp[(long)b*n%PP];Y[((size_t)a*PP+n)*PU+t]=s/(R)PP;}}
  X=Y;};
 dft(W);dft(T);
 printf("n,m,Theta,W,Wc\n"); for(int n=0;3*n<=J;n++)for(int m=0;m<=n&&3*(n+m)<=J;m++)for(int t=0;3*(n+m)+2*t<=J;t++){R f=powl(rp,-(n+m))*powl(ru,-t);size_t k=((size_t)n*PP+m)*PU+t; printf("%d,%d,%d,%.4Lf,%.4Lf\n",n,m,t,W[k].real()*f,T[k].real()*f);}
}
