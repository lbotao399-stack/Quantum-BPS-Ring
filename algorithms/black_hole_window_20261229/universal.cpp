// Leigh-Strassler SU(3): spectral-sequence page H(M,delta) and rank of universal (monotone) classes.  usage: lsw J [Jmin]
// A = free supercommutative algebra on N=4 single-trace classes (k>=2); Delta=delta0-(1/3)delta1; Pi: A -> S3-invariant functions on Cartan jets
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef uint64_t u64; typedef uint32_t u32; typedef int64_t i64;
static const u64 P=134217689ULL;
u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;} u64 inv(u64 a){return pw(a,P-2);}
struct Mono{ array<uint16_t,16> v; uint8_t n; Mono():n(0){v.fill(0xffff);} bool operator==(const Mono&o)const{return n==o.n&&v==o.v;} bool operator<(const Mono&o)const{return n!=o.n?n<o.n:v<o.v;} };
struct MH{ size_t operator()(const Mono&m)const{ u64 q[4]; memcpy(q,m.v.data(),32); u64 h=m.n; for(int i=0;i<4;i++){h^=q[i]+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);h*=0xff51afd7ed558ccdULL;h^=h>>33;} return h;} };
typedef unordered_map<Mono,u64,MH> Poly;
template<class F> bool mulm(const Mono&a,const Mono&b,Mono&r,int&sg,F odd){ if(a.n+b.n>16){fprintf(stderr,"len\n");exit(1);} r=Mono(); int i=0,j=0,k=0; int oa=0; for(int t=0;t<a.n;t++)oa+=odd(a.v[t]); int s=0;
  while(i<a.n||j<b.n){ if(j>=b.n||(i<a.n&&a.v[i]<=b.v[j])){ if(j<b.n&&a.v[i]==b.v[j]&&odd(a.v[i]))return false; oa-=odd(a.v[i]); r.v[k++]=a.v[i++]; } else { if(odd(b.v[j]))s+=oa; r.v[k++]=b.v[j++]; } } r.n=k; sg=(s&1)?-1:1; return true; }
void add(Poly&p,const Mono&m,u64 c){ if(!c)return; auto it=p.emplace(m,0).first; it->second=(it->second+c)%P; if(!it->second)p.erase(it); }
template<class F> Poly mul(const Poly&a,const Poly&b,F odd){ Poly r; Mono m;int s; for(auto&x:a)for(auto&y:b)if(mulm(x.first,y.first,m,s,odd)){u64 c=x.second*y.second%P; add(r,m,s>0?c:(P-c)%P);} return r; }
int J;
// ---- single copy letters
struct Let{int a,b,S;}; vector<Let> L; map<array<int,3>,int> Lid; inline bool odd1(int v){return !(__builtin_popcount(L[v].S)&1);} int NG=3,NC=2,AP=99,BP=99; vector<vector<int>> GP; inline bool odd2(int v){return odd1(v/NC);}
bool neutralc(const int*c){ if(NG==3)return (c[0]+2*c[1])%3==0; return (c[0]&1)==(c[1]&1)&&(c[1]&1)==(c[2]&1); }
void img(const Mono&m,const vector<int>&g,Mono&s,int&sg){ int w[16],e=0; for(int i=0;i<m.n;i++)w[i]=(m.v[i]/NC)*NC+g[m.v[i]%NC]; for(int i=1;i<m.n;i++){int x=w[i],j=i;bool o=odd2(x);while(j>0&&w[j-1]>x){if(o&&odd2(w[j-1]))e^=1;w[j]=w[j-1];j--;}w[j]=x;} sg=e?-1:1; s=Mono(); s.n=m.n; for(int i=0;i<m.n;i++)s.v[i]=w[i]; }
bool canonm(const Mono&m){ Mono s;int g; for(auto&p:GP){img(m,p,s,g); if(s<m)return false; if(s==m&&g<0)return false;} return true; }
Poly expandp(const Poly&m){ Poly f; for(auto&x:m)if(x.second)for(auto&p:GP){Mono s;int g; img(x.first,p,s,g); f[s]=g>0?x.second:(P-x.second)%P;} return f; }
typedef array<int,6> Ch; // n+,n-,t1,t2,t3,Y
Ch operator+(const Ch&x,const Ch&y){Ch r;for(int i=0;i<6;i++)r[i]=x[i]+y[i];return r;} Ch operator-(const Ch&x,const Ch&y){Ch r;for(int i=0;i<6;i++)r[i]=x[i]-y[i];return r;}
int lev(const Ch&c){return 3*(c[0]+c[1])+2*(c[2]+c[3]+c[4]);} bool nonneg(const Ch&c){for(int x:c)if(x<0)return false;return true;}
Ch chl(int v){auto&l=L[v];return Ch{l.a,l.b,l.S&1,(l.S>>1)&1,(l.S>>2)&1,1};}
Mono one1(int v){Mono m;m.n=1;m.v[0]=v;return m;}
// echelon space
struct Ech{ vector<Mono> col; unordered_map<Mono,int,MH> idx; vector<vector<u32>> row; vector<int> piv;
  int ci(const Mono&m){auto it=idx.find(m); if(it!=idx.end())return it->second; int k=col.size(); idx.emplace(m,k); col.push_back(m); return k;}
  bool insert(const Poly&p){ for(auto&x:p)ci(x.first); int n=col.size(); vector<u64> v(n,0); for(auto&x:p)v[idx[x.first]]=x.second; for(size_t r=0;r<row.size();r++){u64 c=v[piv[r]]; if(c){c=P-c; auto&R=row[r]; for(size_t j=0;j<R.size();j++)if(R[j])v[j]=(v[j]+c*R[j])%P;}} int q=-1; for(int j=0;j<n;j++)if(v[j]){q=j;break;} if(q<0)return false; u64 iv=inv(v[q]); vector<u32> R(n); for(int j=0;j<n;j++)R[j]=v[j]*iv%P; for(auto&S:row){ if((int)S.size()>q&&S[q]){u64 c=P-S[q]; S.resize(n,0); for(int j=0;j<n;j++)if(R[j])S[j]=(S[j]+c*R[j])%P;} } row.push_back(R);piv.push_back(q); return true; }
  // coordinates (entries at pivots); optional membership check
  vector<u32> coord(const Poly&p,bool check){ vector<u32> c(row.size(),0); for(size_t r=0;r<row.size();r++){auto it=p.find(col[piv[r]]); if(it!=p.end())c[r]=it->second;} if(check){ vector<u64> v(col.size(),0); for(size_t r=0;r<row.size();r++)if(c[r])for(size_t j=0;j<row[r].size();j++)v[j]=(v[j]+(u64)c[r]*row[r][j])%P; for(auto&x:p){auto it=idx.find(x.first); if(it==idx.end()||v[it->second]!=x.second){fprintf(stderr,"not member\n");exit(2);} v[it->second]=0;} for(u64 x:v)if(x){fprintf(stderr,"not member2\n");exit(2);} } return c; }
  Poly poly(int r)const{Poly p; for(size_t j=0;j<row[r].size();j++)if(row[r][j])p.emplace(col[j],row[r][j]); return p;}
};
// ---- superfields: mode map (a,b,S)-> Poly
typedef map<array<int,3>,Poly> SF;
int thsign(int S,int T){ if(S&T)return 0; int s=0; for(int i=0;i<3;i++)if(T>>i&1)for(int j=i+1;j<3;j++)if(S>>j&1)s++; return s&1?-1:1; }
SF der(int A){ SF r; for(size_t v=0;v<L.size();v++){auto l=L[v]; if(A<2){int n=A?l.b:l.a; if(!n)continue; r[{l.a-(A==0),l.b-(A==1),l.S}][one1(v)]=n;} else {int i=A-2; if(!(l.S>>i&1))continue; int s=__builtin_popcount(l.S&((1<<i)-1))&1; r[{l.a,l.b,l.S&~(1<<i)}][one1(v)]=s?P-1:1;}} return r; }
// ---- sparse/dense rank
struct SRow{vector<pair<int,u32>> e;};
size_t drank(vector<vector<u32>>&D,int n){ size_t R=D.size(); size_t rk=0; int c0=0; const int B=96; 
  // blocked: gather panel pivots by eliminating within a window of columns
  vector<char> used(R,0); 
  while(c0<n&&rk<R){ // find up to B pivots
    vector<int> pr,pc; int c=c0; 
    // work on rows lazily: apply panel to column block
    int W=min(n,c0+B); 
    // eliminate column block fully on all unused rows, storing multipliers
    vector<int> rows; for(size_t i=0;i<R;i++)if(!used[i])rows.push_back(i); int m=rows.size(); int w=W-c0; vector<u64> X((size_t)m*w),M; for(int i=0;i<m;i++)for(int j=0;j<w;j++)X[(size_t)i*w+j]=D[rows[i]][c0+j];
    vector<vector<u64>> comb(m); // multipliers w.r.t. chosen pivots (original rows)
    vector<int> pi; vector<vector<u64>> T; // T[k]: reduced pivot k as combination of original pivot rows
    for(;c<W;c++){ int j=c-c0; int q=-1; for(int i=0;i<m;i++)if(X[(size_t)i*w+j]&&find(pi.begin(),pi.end(),i)==pi.end()){q=i;break;} if(q<0)continue; u64 iv=inv(X[(size_t)q*w+j]); int k=pi.size(); 
      #pragma omp parallel for schedule(static) if(m>2000)
      for(int i=0;i<m;i++){ if(i==q)continue; u64 x=X[(size_t)i*w+j]; if(!x)continue; bool isp=find(pi.begin(),pi.end(),i)!=pi.end(); if(isp)continue; u64 f=(P-x*iv%P)%P; for(int t=j;t<w;t++)X[(size_t)i*w+t]=(X[(size_t)i*w+t]+f*X[(size_t)q*w+t])%P; if((int)comb[i].size()<=k)comb[i].resize(k+1,0); comb[i][k]=f; }
      pi.push_back(q); }
    int K=pi.size(); // apply to trailing columns: first pivots sequentially (their own comb), then others
    vector<vector<u64>> PT(K); for(int k=0;k<K;k++){ auto&R0=D[rows[pi[k]]]; vector<u64> a(n-W); for(int j=W;j<n;j++)a[j-W]=R0[j]; auto&cb=comb[pi[k]]; for(int t=0;t<k&&t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t]; for(int j=0;j<n-W;j++)a[j]=(a[j]+f*PT[t][j])%P;} PT[k]=a; used[rows[pi[k]]]=1; }
    vector<vector<u32>> PQ(K,vector<u32>(n-W)); for(int k=0;k<K;k++)for(int j=0;j<n-W;j++)PQ[k][j]=PT[k][j];
    #pragma omp parallel if((long)m*(n-W)*K>2000000)
    { vector<u64> a(n-W);
    #pragma omp for schedule(dynamic,16)
    for(int i=0;i<m;i++){ if(used[rows[i]])continue; auto&cb=comb[i]; bool any=false; for(u64 x:cb)if(x)any=true; if(!any)continue; auto&R0=D[rows[i]]; int z=n-W; for(int j=0;j<z;j++)a[j]=R0[W+j]; int cnt=0; for(int t=0;t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t]; const u32*q=PQ[t].data(); u64*aa=a.data(); for(int j=0;j<z;j++)aa[j]+=f*q[j]; if(++cnt==500){for(int j=0;j<z;j++)aa[j]%=P;cnt=0;}} for(int j=0;j<z;j++)R0[W+j]=a[j]%P; } }
    rk+=K; c0=W; }
  return rk; }
size_t srank(vector<SRow>&M,int n){ // sparse: pivots on leading columns, Schur complement dense
  vector<int> pivrow(n,-1); vector<int> rest; int R=M.size(); for(auto&r:M)sort(r.e.begin(),r.e.end());
  vector<int> ord(R); iota(ord.begin(),ord.end(),0); stable_sort(ord.begin(),ord.end(),[&](int a,int b){return M[a].e.size()<M[b].e.size();});
  for(int i:ord){ if(M[i].e.empty())continue; int c=M[i].e[0].first; if(pivrow[c]<0)pivrow[c]=i; else rest.push_back(i); }
  // second pass: rows whose some column is untouched by any pivot row -> extra pivots
  vector<char> occ(n,0); for(int c=0;c<n;c++)if(pivrow[c]>=0)for(auto&x:M[pivrow[c]].e)occ[x.first]=1; vector<int> rest2; size_t extra=0; vector<char> isextra(n,0);
  // (kept simple) 
  size_t rk=0; vector<int> cm(n,-1); int nc=0; for(int c=0;c<n;c++){ if(pivrow[c]>=0)rk++; else cm[c]=nc++; }
  if(rest.empty()||!nc)return rk; vector<vector<u32>> D(rest.size());
  #pragma omp parallel if(rest.size()>200)
  { vector<u64> v(n);
  #pragma omp for schedule(dynamic,8)
  for(size_t i=0;i<rest.size();i++){ fill(v.begin(),v.end(),0); auto&r=M[rest[i]].e; for(auto&x:r)v[x.first]=x.second; for(int c=r[0].first;c<n;c++){ if(!v[c])continue; v[c]%=P; if(!v[c]||pivrow[c]<0)continue; auto&q=M[pivrow[c]].e; u64 f=(P-v[c])*inv(q[0].second)%P; for(auto&x:q)v[x.first]=(v[x.first]+f*x.second)%P; } D[i].assign(nc,0); for(int c=0;c<n;c++)if(cm[c]>=0)D[i][cm[c]]=v[c]; } }
  return rk+drank(D,nc); }
int main(int ac,char**av){ if(getenv("SUN"))NG=atoi(getenv("SUN")); NC=NG-1; if(NG==3)GP={{0,1},{1,0}}; else GP={{0,1,2},{1,0,2},{2,1,0},{0,2,1},{1,2,0},{2,0,1}}; if(getenv("AP"))AP=atoi(getenv("AP")); if(getenv("BP"))BP=atoi(getenv("BP")); J=atoi(av[1]); int J0=ac>2?atoi(av[2]):0; u64 ha=123457,hb=7654321; double t0=omp_get_wtime(); auto T=[&]{return omp_get_wtime()-t0;};
 for(int a=0;3*a<=J;a++)for(int b=0;3*(a+b)<=J;b++)for(int S=0;S<8;S++){ if((!a&&!b&&!S)||a>AP||b>BP)continue; int e=3*(a+b)+2*__builtin_popcount(S); if(e<=J){Lid[{a,b,S}]=L.size();L.push_back({a,b,S});} }
 int KM=J/2; 
 // single-trace spaces
 map<Ch,Ech> Tk; { vector<SF> D(5); for(int A=0;A<5;A++)D[A]=der(A);
  map<vector<int>,SF> cur; for(int A=0;A<5;A++)cur[{A}]=D[A]; auto ca=[&](const vector<int>&w){Ch c{0,0,0,0,0,(int)w.size()};for(int A:w)c[A]++;return c;};
  for(int k=2;k<=KM;k++){ map<vector<int>,SF> nx; vector<pair<int,const pair<const vector<int>,SF>*>> job; for(auto&w:cur)for(int A=0;A<=w.first[0];A++){ if(A<2&&w.first[0]==A)continue; vector<int> W{A};W.insert(W.end(),w.first.begin(),w.first.end()); if(lev(ca(W))>J||ca(W)[0]>AP||ca(W)[1]>BP)continue; nx[W]; job.push_back({A,&w}); }
   vector<SF*> out; for(auto&jb:job){vector<int> W{jb.first};W.insert(W.end(),jb.second->first.begin(),jb.second->first.end()); out.push_back(&nx[W]);}
   #pragma omp parallel for schedule(dynamic,1)
   for(size_t q=0;q<job.size();q++){ int A=job[q].first; auto&w=*job[q].second; vector<int> W{A};W.insert(W.end(),w.first.begin(),w.first.end()); int base=lev(ca(W)); SF&r=*out[q]; bool podd=A<2; // parity of superfield u_A: odd for +-
     for(auto&x:D[A])for(auto&y:w.second){ int a=x.first[0]+y.first[0],b=x.first[1]+y.first[1]; int s=thsign(x.first[2],y.first[2]); if(!s)continue; int S=x.first[2]|y.first[2]; if(base+3*(a+b)+2*__builtin_popcount(S)>J)continue; if(ca(W)[0]+a>AP||ca(W)[1]+b>BP)continue; bool xo=podd^(__builtin_popcount(x.first[2])&1); if(xo&&(__builtin_popcount(y.first[2])&1))s=-s; Poly&t=r[{a,b,S}]; Mono m;int g; for(auto&X:x.second)for(auto&Y:y.second)if(mulm(X.first,Y.first,m,g,odd1)){u64 c=X.second*Y.second%P; add(t,m,s*g>0?c:P-c);} } }
   for(auto&w:nx){Ch c=ca(w.first); for(auto&x:w.second){ if(x.second.empty())continue; Ch g=c; g[0]+=x.first[0];g[1]+=x.first[1];for(int i=0;i<3;i++)g[2+i]+=x.first[2]>>i&1; Tk[g].insert(x.second);} }
   cur.swap(nx); } }
 // generators of A
 struct Gen{Ch c;int r;bool odd;}; vector<Gen> G; map<Ch,int> g0; for(auto&t:Tk){g0[t.first]=G.size(); int th=t.first[2]+t.first[3]+t.first[4]; for(size_t r=0;r<t.second.row.size();r++)G.push_back({t.first,(int)r,(bool)((th+t.first[5])&1)});}
 { vector<int> cnt(J+1,0),cf(J+1,0); for(auto&g:G)(g.odd?cf:cnt)[lev(g.c)]++; printf("# single-trace bosons:"); for(int x:cnt)printf(" %d",x); printf("\n# fermions:"); for(int x:cf)printf(" %d",x); printf("\n# gens %zu t=%.1f\n",G.size(),T()); }
 auto oddA=[&](int v){return G[v].odd;};
 // h_i mode polynomials (single copy) and as T2 coordinate
 auto phi=[&](int i,int a,int b){return Lid[{a,b,1<<i}];};
 auto hpoly=[&](int i,int a,int b){ Poly p; Mono m;int s; for(int x=0;x<=a;x++)for(int y=0;y<=b;y++){ if(3*(a+b)+4>J||a>AP||b>BP)continue; mulm(one1(phi(i,x,y)),one1(phi(i,a-x,b-y)),m,s,odd1); add(p,m,ha); mulm(one1(phi((i+1)%3,x,y)),one1(phi((i+2)%3,a-x,b-y)),m,s,odd1); add(p,m,2*hb%P);} return p; };
 auto psi=[&](int v,int&i,int&sg){ int S=L[v].S; if(S==6){i=0;sg=1;return true;} if(S==5){i=1;sg=-1;return true;} if(S==3){i=2;sg=1;return true;} return false;};
 vector<Poly> hp(L.size()); for(size_t v=0;v<L.size();v++){int i,s; if(psi(v,i,s)){hp[v]=hpoly(i,L[v].a,L[v].b); if(s<0)for(auto&x:hp[v])x.second=P-x.second;}}
 auto split=[&](const Poly&p){ map<Ch,Poly> r; for(auto&x:p){Ch c{0,0,0,0,0,0}; for(int i=0;i<x.first.n;i++)c=c+chl(x.first.v[i]); r[c].emplace(x.first,x.second);} return r; };
 // delta on generators
 vector<Poly> dG(G.size()); 
 #pragma omp parallel for schedule(dynamic,8)
 for(size_t g=0;g<G.size();g++){ Poly t=Tk.at(G[g].c).poly(G[g].r); Poly d0; map<int,Poly> dv; for(auto&x:t){ int o=0; for(int q=0;q<x.first.n;q++){ int v=x.first.v[q]; int i,s; if(psi(v,i,s)){ Mono rest; int k=0; for(int z=0;z<x.first.n;z++)if(z!=q)rest.v[k++]=x.first.v[z]; rest.n=k; u64 c=(o&1)?P-x.second:x.second; add(dv[v],rest,c); } o+=odd1(v);} }
   for(auto&w:dv){ Poly z=mul(hp[w.first],w.second,odd1); for(auto&x:z)add(d0,x.first,x.second); }
   Poly res; for(auto&w:split(d0)){auto it=Tk.find(w.first); if(it==Tk.end()){fprintf(stderr,"missing target\n");exit(3);} auto c=it->second.coord(w.second,true); for(size_t r=0;r<c.size();r++)if(c[r])add(res,one1(g0[w.first]+r),c[r]);}
   if(G[g].c[5]>2) for(auto&w:dv){ if(w.second.empty())continue; Poly A1,A2; for(auto&z:split(w.second)){auto c=Tk.at(z.first).coord(z.second,true); for(size_t r=0;r<c.size();r++)if(c[r])add(A1,one1(g0[z.first]+r),c[r]);} for(auto&z:split(hp[w.first])){auto c=Tk.at(z.first).coord(z.second,true); for(size_t r=0;r<c.size();r++)if(c[r])add(A2,one1(g0[z.first]+r),c[r]);} Poly z=mul(A2,A1,oddA); for(auto&x:z)add(res,x.first,P-x.second); }
   dG[g]=res; }
 printf("# delta on generators done t=%.1f\n",T()); fflush(stdout);
 // Pi on generators: x->x_u+x_v, keep #u-#v=0 mod 3
 vector<Poly> PG(G.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(size_t g=0;g<G.size();g++){ if(G[g].c[5]>NG)continue; Poly t=Tk.at(G[g].c).poly(G[g].r); for(auto&x:t){int n=x.first.n; int tot=1;for(int i=0;i<n;i++)tot*=NC; for(int b=0;b<tot;b++){int cn[3]={0,0,0},w[8],bb=b; for(int i=0;i<n;i++){w[i]=bb%NC;cn[w[i]]++;bb/=NC;} if(!neutralc(cn))continue; Poly q; q[Mono()]=x.second; for(int i=0;i<n;i++){Poly y; y[one1(NC*x.first.v[i]+w[i])]=1; q=mul(q,y,odd2);} for(auto&y:q)add(PG[g],y.first,y.second);} } }
 // M(beta): echelon spaces for all charges, generated by k=2,3
 vector<int> g23; for(size_t g=0;g<G.size();g++)if(G[g].c[5]<=NG)g23.push_back(g);
 vector<vector<Ch>> byl(J+1); { set<Ch> all; vector<Ch> gc; for(auto&t:Tk)if(t.first[5]<=NG)gc.push_back(t.first); vector<Ch> fr{Ch{0,0,0,0,0,0}}; all.insert(fr[0]); while(!fr.empty()){vector<Ch> nf; for(auto&c:fr)for(auto&g:gc){Ch d=c+g; if(lev(d)<=J&&d[0]<=AP&&d[1]<=BP&&all.insert(d).second)nf.push_back(d);} fr.swap(nf);} for(auto&c:all)byl[lev(c)].push_back(c);} 
 map<Ch,Ech> MM; for(auto&l:byl)for(auto&c:l)MM[c]; { Poly o;o[Mono()]=1; MM[Ch{0,0,0,0,0,0}].insert(o);} 
 map<Ch,vector<int>> gby; for(int g:g23)gby[G[g].c].push_back(g);
 for(int l=1;l<=J;l++){ auto&V=byl[l];
   #pragma omp parallel for schedule(dynamic,1)
   for(size_t q=0;q<V.size();q++){ Ch c=V[q]; Ech&E=MM.at(c); for(auto&g:gby){ Ch d=c-g.first; if(!nonneg(d))continue; auto it=MM.find(d); if(it==MM.end()||it->second.row.empty())continue; for(size_t r=0;r<it->second.row.size();r++){ Poly f=expandp(it->second.poly(r));
        for(int gg:g.second){ Poly z; Mono mm;int s; for(auto&X:PG[gg])for(auto&Y:f)if(mulm(X.first,Y.first,mm,s,odd2)&&canonm(mm)){u64 cc=X.second*Y.second%P; add(z,mm,s>0?cc:P-cc);} if(!z.empty())E.insert(z);} } } } }
 printf("# M built t=%.1f\n",T()); for(int l=0;l<=J;l++){size_t s=0; for(auto&c:byl[l])s+=MM[c].row.size(); printf("M[%d]=%zu ",l,s);} printf("\n"); fflush(stdout);
 // coordinates of A monomials in M: computed by polynomial product; Pi for k>=4 generators
 #pragma omp parallel for schedule(dynamic,8)
 for(size_t g=0;g<G.size();g++){ if(G[g].c[5]<=NG)continue; Poly t=Tk.at(G[g].c).poly(G[g].r); auto&P1=PG[g]; for(auto&x:t){int n=x.first.n; // multiset expansion with signs handled by building from left
     vector<pair<Mono,u64>> st{{Mono(),x.second}}; for(int i=0;i<n;i++){ vector<pair<Mono,u64>> ns; for(auto&y:st)for(int b=0;b<NC;b++){Mono m;int s; if(!mulm(y.first,one1(NC*x.first.v[i]+b),m,s,odd2))continue; ns.push_back({m,s>0?y.second:P-y.second});} st.swap(ns);} for(auto&y:st){int cn[3]={0,0,0}; for(int i=0;i<y.first.n;i++)cn[y.first.v[i]%NC]++; if(neutralc(cn))add(P1,y.first,y.second);} } }
 // sign convention check: normalisation between k<=3 and k>=4 both 'keep Z3 invariant part of t(x_u+x_v)'
 printf("# Pi on generators t=%.1f\n",T()); fflush(stdout);
 // enumerate A by blocks
 vector<vector<int>> gl(J+1); for(size_t g=0;g<G.size();g++)gl[lev(G[g].c)].push_back(g);
 printf("j n+ n- Theta c mult Y | dimA dimM | rkDA rkDApi rkdM | gas H(M) MLS\n");
 vector<array<double,5>> tot(J+1,array<double,5>{0,0,0,0,0});
 for(int j=max(J0,1);j<=J;j++){for(int n=0;3*n<=j;n++){ if((j-3*n)&1)continue; if(getenv("NMAX")&&n>atoi(getenv("NMAX")))continue; if(getenv("NMIN")&&n<atoi(getenv("NMIN")))continue; int Th=(j-3*n)/2; for(int nm=0;2*nm<=n;nm++){ int np=n-nm; if(getenv("NMM")&&nm!=atoi(getenv("NMM")))continue; if(np>AP||nm>BP)continue; for(int cc=0;cc<(Th%3?1:2);cc++){ int mult=(Th%3?3:(cc?2:1))*(np==nm?1:2);
   map<int,vector<Mono>> bas; { Mono m; vector<int> gs; for(size_t g=0;g<G.size();g++)if(lev(G[g].c)<=j&&G[g].c[0]<=np&&G[g].c[1]<=nm)gs.push_back(g);
     // recursion over generators in increasing order
     function<void(size_t,int,int,int,int,int)> rec=[&](size_t st,int a,int b,int th,int ch,int Y){ if(!a&&!b&&!th){ if(ch%3==cc)bas[Y].push_back(m); return;} for(size_t q=st;q<gs.size();q++){auto&g=G[gs[q]]; int t=g.c[2]+g.c[3]+g.c[4]; if(g.c[0]>a||g.c[1]>b||t>th)continue; if(m.n>=16)return; m.v[m.n++]=gs[q]; rec(q+(g.odd?1:0),a-g.c[0],b-g.c[1],th-t,ch+g.c[3]+2*g.c[4],Y+g.c[5]); m.v[--m.n]=0xffff;} }; rec(0,np,nm,Th,0,0); }
   if(bas.empty())continue; map<int,array<size_t,5>> R; // Y-> dimA,dimM,rkDA,rkDApi,rkdM
   for(auto&bb:bas){ int Y=bb.first; auto&B=bb.second; unordered_map<Mono,int,MH> ti; if(bas.count(Y+1)){auto&X=bas[Y+1]; ti.reserve(2*X.size()); for(size_t i=0;i<X.size();i++)ti[X[i]]=i;} int nt=ti.size();
     // M offsets
     map<Ch,int> off,off1; int dM=0,dM1=0; for(int a=0;a<=Th;a++)for(int b=0;a+b<=Th;b++){int c=Th-a-b; if((b+2*c)%3!=cc)continue; Ch x{np,nm,a,b,c,Y}; auto it=MM.find(x); if(it!=MM.end()){off[x]=dM;dM+=it->second.row.size();} x[5]=Y+1; it=MM.find(x); if(it!=MM.end()){off1[x]=dM1;dM1+=it->second.row.size();}}
     vector<SRow> DA(B.size()),DP(B.size()),PI(B.size());
     #pragma omp parallel for schedule(dynamic,16) if(B.size()>200)
     for(size_t i=0;i<B.size();i++){ const Mono&m=B[i]; Poly d; int o=0; Ch ch{0,0,0,0,0,0}; for(int q=0;q<m.n;q++)ch=ch+G[m.v[q]].c; for(int q=0;q<m.n;q++){ Mono l,r; for(int z=0;z<q;z++)l.v[l.n++]=m.v[z]; for(int z=q+1;z<m.n;z++)r.v[r.n++]=m.v[z]; Poly pl,pr; pl[l]=(o&1)?P-1:1; pr[r]=1; if(!dG[m.v[q]].empty()){Poly t=mul(mul(pl,dG[m.v[q]],oddA),pr,oddA); for(auto&x:t)add(d,x.first,x.second);} o+=G[m.v[q]].odd; }
       for(auto&x:d)DA[i].e.push_back({ti.at(x.first),(u32)x.second});
       // Pi
       vector<int> oq(m.n); iota(oq.begin(),oq.end(),0); Poly z; z[Mono()]=1; for(int q=0;q<m.n;q++)z=mul(z,PG[m.v[q]],odd2); auto it=off.find(ch); if(it!=off.end()){auto c=MM.at(ch).coord(z,false); for(size_t r=0;r<c.size();r++)if(c[r])PI[i].e.push_back({it->second+(int)r,c[r]});} else if(!z.empty()){fprintf(stderr,"pi target\n");exit(4);} }
     // rank delta on M: apply delta_S to echelon basis of M(Y)
     vector<SRow> SM(dM); vector<pair<Ch,int>> bl; for(auto&x:off)for(size_t r=0;r<MM.at(x.first).row.size();r++)bl.push_back({x.first,(int)r});
     #pragma omp parallel for schedule(dynamic,16) if(bl.size()>100)
     for(size_t i=0;i<bl.size();i++){ const Ech&E=MM.at(bl[i].first); Poly f=expandp(E.poly(bl[i].second)); Poly d; for(auto&x:f){ int o=0; for(int q=0;q<x.first.n;q++){int v=x.first.v[q]; int k,s; if(psi(v/NC,k,s)){ Mono rest; int kk=0; for(int z=0;z<x.first.n;z++)if(z!=q)rest.v[kk++]=x.first.v[z]; rest.n=kk; u64 c=(o&1)?P-x.second:x.second; int cp=v%NC; for(auto&y:hp[v/NC])for(int side=0;side<(NG==3?1:2);side++){int c1=NG==3?1-cp:(cp+1+side)%3,c2=NG==3?1-cp:(cp+2-side)%3; Mono h; h.n=2; int a=NC*y.first.v[0]+c1,b=NC*y.first.v[1]+c2; h.v[0]=min(a,b);h.v[1]=max(a,b); Mono mm;int g; if(mulm(h,rest,mm,g,odd2)&&canonm(mm)){u64 u=c*y.second%P; add(d,mm,g>0?u:P-u);}}} o+=odd2(v);} }
       // split by charge
       map<Ch,Poly> sp; for(auto&x:d){Ch c{0,0,0,0,0,0}; for(int z=0;z<x.first.n;z++)c=c+chl(x.first.v[z]/NC); sp[c].emplace(x.first,x.second);} for(auto&w:sp){auto c=MM.at(w.first).coord(w.second,(i%17)==0); for(size_t r=0;r<c.size();r++)if(c[r])SM[i].e.push_back({off1.at(w.first)+(int)r,c[r]});} }
     vector<SRow> X=DA; for(size_t i=0;i<B.size();i++)for(auto&e:PI[i].e)X[i].e.push_back({nt+e.first,e.second}); array<size_t,5> r; r[0]=B.size();r[1]=dM; r[3]=srank(X,nt+dM); r[2]=nt?srank(DA,nt):0; r[4]=dM1?srank(SM,dM1):0; R[Y]=r; 
     size_t chk=srank(PI,dM); if((int)chk!=dM){fprintf(stderr,"Pi not onto %zu %d\n",chk,dM);} }
   for(auto&x:R){ int Y=x.first; auto&r=x.second; size_t pA=R.count(Y-1)?R[Y-1][2]:0,pM=R.count(Y-1)?R[Y-1][4]:0; long gas=r[0]-r[2]-pA, H=(long)r[1]-r[4]-pM, ML=(long)r[3]-r[2]-pM; printf("%d %d %d %d %d %d %d | %zu %zu | %zu %zu %zu | %ld %ld %ld\n",j,np,nm,Th,cc,mult,Y,r[0],r[1],r[2],r[3],r[4],gas,H,ML); tot[j][0]+=mult*(double)gas;tot[j][1]+=mult*(double)H;tot[j][2]+=mult*(double)ML; tot[j][3]+=mult*(double)r[0]; tot[j][4]+=mult*(double)r[1]; } fflush(stdout);
   }}
   }
   printf("LEVEL %d: A %.0f M(N=4) %.0f | LS gas %.0f  H %.0f  monotone %.0f  fortuitous %.0f  t=%.1f\n",j,tot[j][3],tot[j][4],tot[j][0],tot[j][1],tot[j][2],tot[j][1]-tot[j][2],T()); fflush(stdout); }
}
