// SU(3): index Tr (-1)^Y and first Chern number c1 = -Tr (-1)^Y (N_psi+N_f) at fixed (n+,n-,Theta), contour integral in long double.
// usage: c1 J G radius_p radius_t ; prints n,m,Theta,W,c1 up to level J
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long double R; typedef complex<R> C;
int main(int ac,char**av){ int J=atoi(av[1]),G=atoi(av[2]); R rp=atof(av[3]),ru=atof(av[4]); int NP=J/3+1,NU=J/2+1; int PP=1,PU=1; while(PP<NP*2+2)PP*=2; while(PU<NU*3+2)PU*=2; 
 // three angles: p,q,u ; p=q radii
 vector<C> W((size_t)PP*PP*PU),T((size_t)PP*PP*PU);
 #pragma omp parallel for collapse(2) schedule(dynamic,1)
 for(int a=0;a<PP;a++)for(int b=0;b<PP;b++)for(int c=0;c<PU;c++){ C p=polar(rp,2*M_PIl*a/PP),q=polar(rp,2*M_PIl*b/PP),u=polar(ru,2*M_PIl*c/PU);
  // power sums of letters weighted by (-1)^Y and Bose/Fermi: log of  prod_{bos} 1/(1+x z) prod_{fer}(1-x z)... = sum_k z^k/k * s_k , bos: (-x)^k, fer: -(x)^k... fermion factor (1+(-x)z)->sum -(x z)^k/k
  int KM=60; vector<C> s(KM+1),ak(KM+1); C pk=1,qk=1,uk=1; for(int k=1;k<=KM;k++){pk*=p;qk*=q;uk*=u; C d=1.0L/((1.0L-pk)*(1.0L-qk)); C be=(3.0L*uk+uk*uk*uk)*d, fe=(1.0L+3.0L*uk*uk)*d-1.0L; s[k]=((k&1)?-be:be)-fe; ak[k]=3.0L*uk*uk*d-((k&1)?-1.0L:1.0L)*uk*uk*uk*d; }
  auto hh=[&](C z){C r=0,zk=1;for(int k=1;k<=KM;k++){zk*=z;r+=ak[k]*zk;}return r;}; vector<C> h1(G); for(int e=0;e<G;e++)h1[e]=hh(polar(1.0L,2*M_PIl*e/G));
  auto lg=[&](C z){C r=0,zk=1;for(int k=1;k<=KM;k++){zk*=z;r+=s[k]*zk/(R)k;}return r;};
  static thread_local vector<C> E,g; E.assign(G,0);g.assign(G,0); for(int e=0;e<G;e++)g[e]=exp(lg(polar(1.0L,2*M_PIl*e/G)));
  for(int e=0;e<G;e++)E[e]=(1.0L-polar(1.0L,2*M_PIl*e/G))*g[e]*(1.0L-polar(1.0L,-2*M_PIl*e/G))*g[(G-e)%G];
  C I=0,I1=0;for(int i=0;i<G;i++)for(int j=0;j<i;j++){C q=E[i]*E[j]*E[i-j];I+=q;I1+=q*(h1[i]+h1[G-i]+h1[j]+h1[(G-j)%G]+h1[i-j]+h1[G-i+j]);} I*=2.0L/G/G; C g1=g[0]; W[((size_t)a*PP+b)*PU+c]=I*g1*g1/6.0L; T[((size_t)a*PP+b)*PU+c]=(I1*2.0L/(R)G/(R)G*g1*g1+I*g1*g1*2.0L*h1[0])/6.0L;
  }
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
 printf("n,m,Theta,W,c1\n"); for(int n=0;3*n<=J;n++)for(int m=0;m<=n&&3*(n+m)<=J;m++)for(int t=0;3*(n+m)+2*t<=J;t++){R f=powl(rp,-(n+m))*powl(ru,-t);size_t k=((size_t)n*PP+m)*PU+t; printf("%d,%d,%d,%.4Lf,%.4Lf\n",n,m,t,W[k].real()*f,T[k].real()*f);}
}
