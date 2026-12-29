// Direct check: classical cohomology of SU(3) theory with W = Tr(XYZ - q XZY)+h/3 Tr(cubes), gauge invariants evaluated on random matrices with Grassmann coefficients.
// usage: direct np nm Theta c Ymin Ymax   ; differential taken from leigh.py `terms` of the repository (independent of the Cartan spectral sequence)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef uint64_t u64; typedef uint32_t u32; typedef long long ll;
static const u64 P=2147483629ULL; u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;} u64 inv(u64 a){return pw(a,P-2);}
struct L{int k,i,j;bool operator<(const L&o)const{return tie(k,i,j)<tie(o.k,o.i,o.j);}bool operator==(const L&o)const{return k==o.k&&i==o.i&&j==o.j;}};
typedef vector<L> W; typedef vector<W> MT; // multitrace
const int deg_[8]={1,1,1,2,2,2,3,0},chg[8]={0,1,2,0,2,1,0,0},fm[8]={0,0,0,1,1,1,0,1};
u64 q_,h_,third;
int oddw(const W&w){int s=0;for(auto&l:w)s^=fm[l.k];return s;}
// one-letter split: returns list (a,b,coef,project)
struct T{L a,b;u64 c;bool pr;}; vector<T> terms(const L&l){vector<T> r; for(int i=0;i<=l.i;i++)for(int j=0;j<=l.j;j++){ L c{7,i,j},rest{l.k,l.i-i,l.j-j}; if(i+j&&(l.k!=7||i+j<l.i+l.j)){r.push_back({c,rest,1,false}); if(l.k!=7)r.push_back({rest,c,fm[l.k]?1:P-1,false});} if(l.k==6)for(int a=0;a<3;a++){r.push_back({{a,i,j},{a+3,l.i-i,l.j-j},1,false});r.push_back({{a+3,i,j},{a,l.i-i,l.j-j},P-1,false});} if(l.k>=3&&l.k<6){int a=(l.k-2)%3,b=(l.k-1)%3,cc=l.k-3; r.push_back({{a,i,j},{b,l.i-i,l.j-j},1,true});r.push_back({{b,i,j},{a,l.i-i,l.j-j},P-q_,true});r.push_back({{cc,i,j},{cc,l.i-i,l.j-j},h_,true});}} return r;}
// NOTE binomials: letters are normalised Taylor coefficients so the split has unit coefficients
int M; // grassmann generators
typedef vector<array<u64,9>> GM; // 2^M components
vector<int> msk; int gs(int a,int b){ if(a&b)return 0; int s=0; for(int t=a>>1;t;t>>=1)s+=__builtin_popcount(t&b); return s&1?-1:1; }
struct Pt{ map<L,GM> v; };
void gmul(const GM&A,const GM&B,GM&C,int n){ for(auto&x:C)x.fill(0); for(int a=0;a<n;a++){bool z=true;for(u64 x:A[a])if(x){z=false;break;}if(z)continue; for(int b=0;b<n;b++){int s=gs(a,b); if(!s)continue; bool zz=true;for(u64 x:B[b])if(x){zz=false;break;}if(zz)continue; auto&D=C[a|b]; for(int i=0;i<3;i++)for(int j=0;j<3;j++){u64 t=0;for(int k=0;k<3;k++)t+=A[a][3*i+k]*B[b][3*k+j]%P; t%=P; D[3*i+j]=(D[3*i+j]+(s>0?t:P-t))%P;}}} }
void tr(const W&w,const Pt&p,vector<u64>&r,int n){ GM A=p.v.at(w[0]),B(n); for(size_t i=1;i<w.size();i++){gmul(A,p.v.at(w[i]),B,n);A.swap(B);} r.assign(n,0); for(int a=0;a<n;a++)r[a]=(A[a][0]+A[a][4]+A[a][8])%P; }
void smul(vector<u64>&a,const vector<u64>&b,int n){vector<u64> c(n,0); for(int x=0;x<n;x++)if(a[x])for(int y=0;y<n;y++)if(b[y]){int s=gs(x,y);if(s){u64 t=a[x]*b[y]%P;c[x|y]=(c[x|y]+(s>0?t:P-t))%P;}} a.swap(c);}
vector<u64> evalmt(const MT&m,const Pt&p,int n){ vector<u64> r(n,0),t;r[0]=1; for(auto&w:m){tr(w,p,t,n);smul(r,t,n);} return r;}
size_t rankm(vector<vector<u64>> A){ size_t r=0; int n=A.empty()?0:A[0].size(); size_t R=A.size(); for(int c=0;c<n&&r<R;c++){ size_t q=r; while(q<R&&!A[q][c])q++; if(q==R)continue; swap(A[q],A[r]); u64 iv=inv(A[r][c]); for(int j=c;j<n;j++)A[r][j]=A[r][j]*iv%P;
   #pragma omp parallel for schedule(static) if((R-r)*(n-c)>50000)
   for(size_t i=r+1;i<R;i++)if(A[i][c]){u64 f=P-A[i][c]; for(int j=c;j<n;j++)A[i][j]=(A[i][j]+f*A[r][j])%P;} r++; } return r; }
int invdim(const W&w){ static const int G=40; static vector<array<double,20>> pw_; static vector<double> hw; static once_flag of; call_once(of,[]{ typedef complex<double> C; for(int a=0;a<G;a++)for(int b=0;b<G;b++){ double x=2*M_PI*a/G,y=2*M_PI*b/G; array<double,20> c; for(int k=0;k<20;k++)c[k]=2+2*cos(k*x)+2*cos(k*y)+2*cos(k*(x+y)); pw_.push_back(c); auto f=[](double t){return 2-2*cos(t);}; hw.push_back(f(x)*f(y)*f(x+y)/6/G/G);} });
  map<L,int> mu; for(auto&l:w)mu[l]++; double tot=0; for(size_t p=0;p<pw_.size();p++){ double v=hw[p]; for(auto&x:mu){ int m=x.second; bool f=fm[x.first.k]; vector<double> e(m+1,0); e[0]=1; for(int r=1;r<=m;r++){double t=0;for(int k=1;k<=r;k++)t+=((f&&k%2==0)?-1:1)*pw_[p][k]*e[r-k]; e[r]=t/r;} v*=e[m];} tot+=v;} return (int)llround(tot); }
int main(int ac,char**av){ int np=atoi(av[1]),nm=atoi(av[2]),Th=atoi(av[3]),cc=atoi(av[4]),Y0=atoi(av[5]),Y1=atoi(av[6]); mt19937_64 rng(777); q_=rng()%P;h_=rng()%P;third=inv(3); double t0=omp_get_wtime();
 map<int,size_t> dim,rk; for(int Y=Y0-1;Y<=Y1;Y++){ if(Y<1)continue;
  // enumerate letter multisets, then random orderings/trace structures
  vector<L> al; for(int k=0;k<8;k++)for(int i=0;i<=np;i++)for(int j=0;j<=nm;j++)if(k!=7||i+j)al.push_back({k,i,j}); vector<W> ms; W cur; int maxodd=0; function<void(size_t,int,int,int,int,int)> rec=[&](size_t s,int a,int b,int th,int c,int y){ if(!y){ if(!a&&!b&&!th&&c%3==cc)ms.push_back(cur); return;} for(size_t x=s;x<al.size();x++){auto&l=al[x]; if(l.i>a||l.j>b||deg_[l.k]>th)continue; cur.push_back(l); rec(x,a-l.i,b-l.j,th-deg_[l.k],c+chg[l.k],y-1); cur.pop_back();} }; rec(0,np,nm,Th,0,Y);
  if(ms.empty()){dim[Y]=0;rk[Y]=0;continue;} for(auto&w:ms){int o=0;for(auto&l:w)o+=fm[l.k];maxodd=max(maxodd,o);} int Mo=maxodd+1; 
  // process per multiset for cochain dimension? all together: need common evaluation points
  size_t dtot=0; // dimension per multiset (invariants of a given multiset are independent of others)
  vector<vector<MT>> basis(ms.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t im=0;im<ms.size();im++){ mt19937_64 r(im*7919+Y); auto&w=ms[im]; int o=0; for(auto&l:w)o+=fm[l.k]; int n=1<<o; set<L> dl(w.begin(),w.end()); // points: generic; use only top Grassmann component
     auto mk=[&](){Pt p; for(auto&l:dl){GM g(n);for(auto&x:g)x.fill(0); auto rm=[&](array<u64,9>&x){for(auto&y:x)y=r()%P; x[8]=(2*P-x[0]-x[4])%P;}; if(fm[l.k])for(int a=0;a<o;a++)rm(g[1<<a]);else rm(g[0]); p.v[l]=g;} return p;};
     vector<Pt> pts; vector<vector<u64>> ech; vector<int> piv; int fail=0; int need=24; for(int t=0;t<need;t++)pts.push_back(mk()); vector<vector<u64>> rows; 
     int target=invdim(w); while((int)basis[im].size()<target&&fail<20000){ W s=w; shuffle(s.begin(),s.end(),r); MT m; int left=Y; size_t pos=0; vector<int> parts; while(left>0){int a=2+r()%min(5,max(1,left-1)); if(a>left||a>6)continue; if(left-a==1)continue; parts.push_back(a);left-=a;} for(int a:parts){m.push_back(W(s.begin()+pos,s.begin()+pos+a));pos+=a;}
        if((int)ech.size()+8>=(int)pts.size()){ // extend evaluation points and recompute
          for(int t=0;t<24;t++)pts.push_back(mk()); ech.clear();piv.clear(); auto bb=basis[im]; for(auto&x:bb){vector<u64> v; for(auto&p:pts)v.push_back(evalmt(x,p,n)[n-1]); for(size_t e=0;e<ech.size();e++)if(v[piv[e]]){u64 f=P-v[piv[e]];for(size_t j=0;j<v.size();j++)v[j]=(v[j]+f*ech[e][j])%P;} size_t q=0;while(q<v.size()&&!v[q])q++; u64 iv=inv(v[q]);for(auto&y:v)y=y*iv%P; ech.push_back(v);piv.push_back(q);} }
        vector<u64> v; for(auto&p:pts)v.push_back(evalmt(m,p,n)[n-1]); for(size_t e=0;e<ech.size();e++)if(v[piv[e]]){u64 f=P-v[piv[e]];for(size_t j=0;j<v.size();j++)v[j]=(v[j]+f*ech[e][j])%P;} size_t q=0;while(q<v.size()&&!v[q])q++; if(q==v.size()){fail++;continue;} fail=0; u64 iv=inv(v[q]);for(auto&y:v)y=y*iv%P; ech.push_back(v);piv.push_back(q);basis[im].push_back(m); } }
  vector<MT> B; for(auto&b:basis)for(auto&m:b)B.push_back(m); dim[Y]=B.size(); printf("Y=%d multisets %zu cochains %zu maxodd %d t=%.1f\n",Y,ms.size(),B.size(),maxodd,omp_get_wtime()-t0); fflush(stdout); if(Y==Y1+1)break;
  // rank of D : evaluate D(word) on points with Mo generators
  int n=1<<Mo; set<L> dl; for(int k=0;k<8;k++)for(int i=0;i<=np;i++)for(int j=0;j<=nm;j++)if(k!=7||i+j)dl.insert({k,i,j}); int R=B.size(); 
  // components with Grassmann degree parity; number of useful comps per point large; choose random subset
  map<int,size_t> dg; { vector<W> m2; vector<L> al2=al; W cu; function<void(size_t,int,int,int,int,int)> r2=[&](size_t s,int a,int b,int th,int c,int y){ if(!y){ if(!a&&!b&&!th&&c%3==cc)m2.push_back(cu); return;} for(size_t x=s;x<al2.size();x++){auto&l=al2[x]; if(l.i>a||l.j>b||deg_[l.k]>th)continue; cu.push_back(l); r2(x,a-l.i,b-l.j,th-deg_[l.k],c+chg[l.k],y-1); cu.pop_back();} }; r2(0,np,nm,Th,0,Y+1); for(auto&w:m2){int o=0;for(auto&l:w)o+=fm[l.k]; dg[o]+=invdim(w);} } auto bin=[](int n,int k){double r=1;for(int i=0;i<k;i++)r=r*(n-i)/(i+1);return (size_t)llround(r);}; size_t need=4; for(auto&x:dg)if(x.first<=Mo)need=max(need,min(x.second,(size_t)R)/bin(Mo,x.first)+4); int npt=need; vector<Pt> pts(npt); for(auto&p:pts)for(auto&l:dl){GM g(n);for(auto&x:g)x.fill(0); auto rm=[&](array<u64,9>&x){for(auto&y:x)y=rng()%P; x[8]=(2*P-x[0]-x[4])%P;}; if(fm[l.k])for(int a=0;a<Mo;a++)rm(g[1<<a]);else rm(g[0]); p.v[l]=g;}
  int nc=R+20;  // random projection of all evaluations to nc numbers: coefficient matrix generated by hash
   
  size_t cols=(size_t)npt*n; vector<int> usec; for(size_t c=0;c<cols;c++)usec.push_back(c);
  vector<vector<u64>> full(R);
  #pragma omp parallel for schedule(dynamic,1)
  for(int b=0;b<R;b++){ vector<u64> out(cols,0); auto&m=B[b]; // expand D
    int e=0; for(size_t t=0;t<m.size();t++){ for(size_t i=0;i<m[t].size();i++){ for(auto&x:terms(m[t][i])){ MT u=m; W w(m[t].begin(),m[t].begin()+i); w.push_back(x.a);w.push_back(x.b);w.insert(w.end(),m[t].begin()+i+1,m[t].end()); u[t]=w; u64 c=e?P-x.c:x.c; for(int p=0;p<npt;p++){auto r=evalmt(u,pts[p],n); for(int z=0;z<n;z++)out[(size_t)p*n+z]=(out[(size_t)p*n+z]+c*r[z])%P;} if(x.pr){ MT u2=m; W w2=m[t]; w2.erase(w2.begin()+i); u2[t]=w2; u2.insert(u2.begin()+t,W{x.a,x.b}); u64 c2=(P-c)*third%P; for(int p=0;p<npt;p++){auto r=evalmt(u2,pts[p],n); for(int z=0;z<n;z++)out[(size_t)p*n+z]=(out[(size_t)p*n+z]+c2*r[z])%P;} } } e^=fm[m[t][i].k]; } }
    full[b]=out; }
  // drop zero columns
  vector<int> keep; for(size_t c=0;c<cols;c++){bool nz=false;for(int b=0;b<R&&!nz;b++)nz=full[b][c]; if(nz)keep.push_back(c);} vector<vector<u64>> X; if((int)keep.size()>R+40){ int K=R+20; vector<vector<pair<int,u64>>> mix(keep.size()); for(auto&m:mix)for(int t=0;t<6;t++)m.push_back({(int)(rng()%K),rng()%P}); X.assign(R,vector<u64>(K,0));
    #pragma omp parallel for
    for(int b=0;b<R;b++)for(size_t c=0;c<keep.size();c++){u64 v=full[b][keep[c]]; if(v)for(auto&y:mix[c])X[b][y.first]=(X[b][y.first]+v*y.second)%P;} } else { X.assign(R,vector<u64>(keep.size())); for(int b=0;b<R;b++)for(size_t c=0;c<keep.size();c++)X[b][c]=full[b][keep[c]]; } rk[Y]=rankm(X); printf("   rank D: %zu (columns %zu) t=%.1f\n",rk[Y],keep.size(),omp_get_wtime()-t0); fflush(stdout); }
 printf("n=(%d,%d) Theta=%d c=%d H:",np,nm,Th,cc); for(int Y=Y0;Y<=Y1;Y++)printf(" Y%d:%ld",Y,(long)dim[Y]-(long)rk[Y]-(long)(rk.count(Y-1)?rk[Y-1]:0)); printf("  t=%.1f\n",omp_get_wtime()-t0); }
