// H(M,delta) and the rank of its restriction to diagonal fields.  usage: [SUN=4] ./restriction n+ n- Theta0 Theta1 dims.txt
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef uint64_t u64; typedef uint32_t u32;
static const u64 P=134217689ULL;
u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;} u64 inv(u64 a){return pw(a,P-2);}
struct Mono{ array<uint16_t,20> v; uint8_t n; Mono():n(0){v.fill(0xffff);} bool operator==(const Mono&o)const{return n==o.n&&v==o.v;} bool operator<(const Mono&o)const{return n!=o.n?n<o.n:v<o.v;} };
struct MH{ size_t operator()(const Mono&m)const{ u64 q[5]; memcpy(q,m.v.data(),40); u64 h=m.n; for(int i=0;i<5;i++){h^=q[i]+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);h*=0xff51afd7ed558ccdULL;h^=h>>33;} return h;} };
typedef unordered_map<Mono,u64,MH> Poly; typedef vector<pair<Mono,u32>> SP;
struct Let{int a,b,S;}; vector<Let> L; map<array<int,3>,int> Lid; int NP,NM,TH;
inline bool odd1(int v){return !(__builtin_popcount(L[v].S)&1);} int NG=3,NC=2; vector<vector<int>> GP; inline bool odd2(int v){return odd1(v/NC);}
bool mulm(const Mono&a,const Mono&b,Mono&r,int&sg){ if(a.n+b.n>20){fprintf(stderr,"len\n");exit(1);} r=Mono(); int i=0,j=0,k=0,oa=0,s=0; for(int t=0;t<a.n;t++)oa+=odd2(a.v[t]);
  while(i<a.n||j<b.n){ if(j>=b.n||(i<a.n&&a.v[i]<=b.v[j])){ bool o=odd2(a.v[i]); if(j<b.n&&a.v[i]==b.v[j]&&o)return false; oa-=o; r.v[k++]=a.v[i++]; } else { if(odd2(b.v[j]))s+=oa; r.v[k++]=b.v[j++]; } } r.n=k; sg=(s&1)?-1:1; return true; }
void add(Poly&p,const Mono&m,u64 c){ if(!c)return; auto it=p.emplace(m,0).first; it->second=(it->second+c)%P; }
bool sortsign(int*w,int n){ int s=0; for(int i=1;i<n;i++){int x=w[i],j=i;bool o=odd2(x);while(j>0&&w[j-1]>x){if(o&&odd2(w[j-1]))s^=1;w[j]=w[j-1];j--;}w[j]=x;} return s; }
void img(const Mono&m,const vector<int>&g,Mono&s,int&sg){ int w[20]; for(int i=0;i<m.n;i++)w[i]=(m.v[i]/NC)*NC+g[m.v[i]%NC]; sg=sortsign(w,m.n)?-1:1; s=Mono(); s.n=m.n; for(int i=0;i<m.n;i++)s.v[i]=w[i]; }
bool canon(const Mono&m){ Mono s;int g; for(auto&p:GP){img(m,p,s,g); if(s<m)return false; if(s==m&&g<0)return false;} return true; }
bool neutral(const Mono&m){ int c[3]={0,0,0}; for(int i=0;i<m.n;i++)c[m.v[i]%NC]++; if(NG==3)return (c[0]+2*c[1])%3==0; return (c[0]&1)==(c[1]&1)&&(c[1]&1)==(c[2]&1); }
typedef array<int,6> Ch; Ch operator+(const Ch&x,const Ch&y){Ch r;for(int i=0;i<6;i++)r[i]=x[i]+y[i];return r;} Ch operator-(const Ch&x,const Ch&y){Ch r;for(int i=0;i<6;i++)r[i]=x[i]-y[i];return r;} bool nonneg(const Ch&c){for(int x:c)if(x<0)return false;return true;}
Ch chl(int v){auto&l=L[v];return Ch{l.a,l.b,l.S&1,(l.S>>1)&1,(l.S>>2)&1,1};} Mono one1(int v){Mono m;m.n=1;m.v[0]=v;return m;}
struct Sp{ vector<Mono> col; unordered_map<Mono,int,MH> idx; vector<vector<u32>> row; vector<int> piv; };
map<Ch,Sp> MM; map<Ch,int> dims;
void enumS(const Ch&c,Sp&E){
  vector<int> vs; vector<Ch> vc; for(size_t v=0;v<L.size();v++){Ch x=chl(v); if(nonneg(c-x))for(int k=0;k<NC;k++){vs.push_back(NC*v+k);vc.push_back(x);}}
  Mono m; function<void(size_t,Ch)> rec=[&](size_t st,Ch r){ if(r[5]==0){ if(r[0]||r[1]||r[2]||r[3]||r[4]||!neutral(m)||!canon(m))return; E.idx[m]=E.col.size();E.col.push_back(m);return;}
    for(size_t q=st;q<vs.size();q++){Ch x=r-vc[q]; if(!nonneg(x))continue; m.v[m.n++]=vs[q]; rec(q+(odd2(vs[q])?1:0),x); m.v[--m.n]=0xffff;} }; rec(0,c); }
bool insert(Sp&E,const Poly&p){ int n=E.col.size(); vector<u64> v(n,0); for(auto&x:p)if(x.second){auto it=E.idx.find(x.first); if(it==E.idx.end()){fprintf(stderr,"col?\n");exit(2);} v[it->second]=x.second;} int cnt=0; vector<u64> c(E.row.size()); for(size_t r=0;r<E.row.size();r++)c[r]=(P-v[E.piv[r]])%P; for(size_t r=0;r<E.row.size();r++)if(c[r]){u64 f=c[r];const u32*q=E.row[r].data();u64*a=v.data();for(int j=0;j<n;j++)a[j]+=f*q[j]; if(++cnt==500){for(int j=0;j<n;j++)a[j]%=P;cnt=0;}} int q=-1; for(int j=0;j<n;j++){v[j]%=P; if(q<0&&v[j])q=j;} if(q<0)return false; u64 iv=inv(v[q]); vector<u32> R(n); for(int j=0;j<n;j++)R[j]=v[j]*iv%P; for(auto&S:E.row)if(S[q]){u64 f=P-S[q]; for(int j=0;j<n;j++)S[j]=(S[j]+f*R[j])%P;} E.row.push_back(R);E.piv.push_back(q); return true; }
size_t drank(vector<vector<u32>>&D,int n,vector<int>&pcol){ size_t R=D.size(),rk=0; int c0=0; const int B=128; vector<char> used(R,0);
  while(c0<n&&rk<R){ int W=min(n,c0+B),w=W-c0; vector<int> rows; for(size_t i=0;i<R;i++)if(!used[i])rows.push_back(i); int m=rows.size(); vector<u64> X((size_t)m*w); for(int i=0;i<m;i++)for(int j=0;j<w;j++)X[(size_t)i*w+j]=D[rows[i]][c0+j];
    vector<vector<u64>> comb(m); vector<int> pi; vector<char> isp(m,0);
    for(int j=0;j<w;j++){ int q=-1; for(int i=0;i<m;i++)if(!isp[i]&&X[(size_t)i*w+j]){q=i;break;} if(q<0)continue; u64 iv=inv(X[(size_t)q*w+j]); int k=pi.size(); isp[q]=1;
      #pragma omp parallel for schedule(static) if(m>4000)
      for(int i=0;i<m;i++){ if(isp[i])continue; u64 x=X[(size_t)i*w+j]; if(!x)continue; u64 f=(P-x*iv%P)%P; for(int t=j;t<w;t++)X[(size_t)i*w+t]=(X[(size_t)i*w+t]+f*X[(size_t)q*w+t])%P; if((int)comb[i].size()<=k)comb[i].resize(k+1,0); comb[i][k]=f; }
      pi.push_back(q); pcol.push_back(c0+j); }
    int K=pi.size(),z=n-W; vector<vector<u32>> PQ(K,vector<u32>(z)); for(int k=0;k<K;k++){ auto&R0=D[rows[pi[k]]]; vector<u64> a(z); for(int j=0;j<z;j++)a[j]=R0[W+j]; auto&cb=comb[pi[k]]; int cnt=0; for(int t=0;t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t];const u32*q=PQ[t].data(); for(int j=0;j<z;j++)a[j]+=f*q[j]; if(++cnt==400){for(auto&y:a)y%=P;cnt=0;}} for(int j=0;j<z;j++)PQ[k][j]=a[j]%P; used[rows[pi[k]]]=1; }
    #pragma omp parallel if((double)m*z*K>3e6)
    { vector<u64> a(z);
    #pragma omp for schedule(dynamic,16)
    for(int i=0;i<m;i++){ if(isp[i]||comb[i].empty())continue; auto&cb=comb[i]; auto&R0=D[rows[i]]; for(int j=0;j<z;j++)a[j]=R0[W+j]; for(int t=0;t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t]; const u32*q=PQ[t].data(); u64*aa=a.data(); for(int j=0;j<z;j++)aa[j]+=f*q[j];} for(int j=0;j<z;j++)R0[W+j]=a[j]%P; } }
    rk+=K; c0=W; for(int i=0;i<m;i++)if(isp[i]){vector<u32>().swap(D[rows[i]]);} }
  return rk; }
int main(int ac,char**av){ if(getenv("SUN"))NG=atoi(getenv("SUN")); NC=NG-1; if(NG==3)GP={{0,1},{1,0}}; else GP={{0,1,2},{1,0,2},{2,1,0},{0,2,1},{1,2,0},{2,0,1}}; NP=atoi(av[1]);NM=atoi(av[2]);int T0=atoi(av[3]);TH=atoi(av[4]); { ifstream f(av[5]); Ch c;int d; while(f>>c[0]>>c[1]>>c[2]>>c[3]>>c[4]>>c[5]>>d)if(c[0]<=NP&&c[1]<=NM&&c[2]+c[3]+c[4]<=TH)dims[c]=d; } dims[Ch{0,0,0,0,0,0}]=1; double t0=omp_get_wtime(); auto T=[&]{return omp_get_wtime()-t0;}; u64 ha=123457,hb=getenv("FERMAT")?0:7654321;
 for(int a=0;a<=NP;a++)for(int b=0;b<=NM;b++)for(int S=0;S<8;S++)if(a||b||S){Lid[{a,b,S}]=L.size();L.push_back({a,b,S});}
 // superfield derivative tables u_A modes: (a,b,S)->(letter,coef)
 vector<map<array<int,3>,pair<int,int>>> D(5); for(int A=0;A<5;A++)for(size_t v=0;v<L.size();v++){auto l=L[v]; if(A<2){int n=A?l.b:l.a; if(n)D[A][{l.a-(A==0),l.b-(A==1),l.S}]={v,n};} else {int i=A-2; if(l.S>>i&1){int s=__builtin_popcount(l.S&((1<<i)-1))&1; D[A][{l.a,l.b,l.S&~(1<<i)}]={v,s?-1:1};}}}
 auto thsign=[&](int S,int U){ if(S&U)return 0; int s=0; for(int i=0;i<3;i++)if(U>>i&1)for(int j=i+1;j<3;j++)if(S>>j&1)s++; return s&1?-1:1; };
 // generators k=2,3 restricted to two-copy ring: sum over words; store independent ones per charge
 map<Ch,vector<SP>> gen; { typedef map<Mono,long> MP; struct Term{vector<int> v;long c;}; 
  auto emit=[&](vector<int> As){ int k=As.size(); map<array<int,3>,vector<Term>> cur; cur[{0,0,0}]={{{},1}}; int podd=0; // build from left: X*Y with X accumulated
    for(int A:As){ map<array<int,3>,vector<Term>> nx; for(auto&x:cur)for(auto&y:D[A]){ int a=x.first[0]+y.first[0],b=x.first[1]+y.first[1]; if(a>NP||b>NM)continue; int s=thsign(x.first[2],y.first[2]); if(!s)continue; bool xo=podd^(__builtin_popcount(x.first[2])&1); if(xo&&(__builtin_popcount(y.first[2])&1))s=-s; for(auto t:x.second){t.v.push_back(y.second.first);t.c*=s*y.second.second;nx[{a,b,x.first[2]|y.first[2]}].push_back(t);} } cur.swap(nx); podd^=(A<2); }
    for(auto&x:cur){ Ch g{x.first[0],x.first[1],x.first[2]&1,(x.first[2]>>1)&1,(x.first[2]>>2)&1,k}; for(int A:As)g[A]++; if(g[0]>NP||g[1]>NM||g[2]+g[3]+g[4]>TH)continue; Poly p; int tot=1;for(int i=0;i<k;i++)tot*=NC; for(auto&t:x.second)for(int b=0;b<tot;b++){ int w[4],bb=b; Mono tm; tm.n=k; for(int i=0;i<k;i++){w[i]=NC*t.v[i]+bb%NC;bb/=NC;tm.v[i]=w[i];} if(!neutral(tm))continue; int s=sortsign(w,k); bool z=false; Mono m;m.n=k; for(int i=0;i<k;i++){m.v[i]=w[i]; if(i&&w[i]==w[i-1]&&odd2(w[i]))z=true;} if(z)continue; long c=s?-t.c:t.c; add(p,m,((c%(long)P)+P)%P);} SP q; for(auto&y:p)if(y.second)q.push_back({y.first,(u32)y.second}); if(!q.empty())gen[g].push_back(q); } };
  for(int A=0;A<5;A++)for(int B=A;B<5;B++){ if(A==B&&A<2)continue; emit({A,B}); for(int C=B;C<5;C++){ if(B==C&&B<2)continue; emit({A,B,C}); if(NG==4)for(int E=C;E<5;E++){ if(C==E&&C<2)continue; emit({A,B,C,E}); } } }
  // reduce to independent
  for(auto&g:gen){ vector<SP> k; vector<Poly> ech; for(auto&s:g.second){ Poly p; for(auto&x:s)p[x.first]=x.second; for(auto&e:ech){ Mono lead; bool f=false; for(auto&x:e)if(x.second&&(!f||x.first<lead)){lead=x.first;f=true;} auto it=p.find(lead); if(it!=p.end()&&it->second){u64 c=(P-it->second)*inv(e[lead])%P; for(auto&x:e)add(p,x.first,x.second*c%P);} } bool nz=false; for(auto&x:p)if(x.second)nz=true; if(nz){ech.push_back(p);k.push_back(s);} } g.second=k; } }
 // build M(beta) for sorted theta
 vector<Ch> order; for(auto&d:dims)if(d.first[2]>=d.first[3]&&d.first[3]>=d.first[4])order.push_back(d.first); map<int,vector<Ch>> byl; for(auto&c:order)byl[3*(c[0]+c[1])+2*(c[2]+c[3]+c[4])].push_back(c); for(auto&c:order)MM[c]; 
 auto permE=[&](const Sp&E,const array<int,3>&s,Sp&R){ // theta_i -> theta_{s[i]}
   vector<int> lm(L.size()),ls(L.size()); for(size_t v=0;v<L.size();v++){int S=L[v].S,U=0; vector<int> im; for(int i=0;i<3;i++)if(S>>i&1){im.push_back(s[i]);U|=1<<s[i];} int g=0; for(size_t i=0;i<im.size();i++)for(size_t j=i+1;j<im.size();j++)if(im[i]>im[j])g^=1; lm[v]=Lid[{L[v].a,L[v].b,U}];ls[v]=g;}
   int n=E.col.size(); vector<u64> f(n); R.col.resize(n); for(int j=0;j<n;j++){ int w[20],g=0; auto&m=E.col[j]; for(int i=0;i<m.n;i++){w[i]=NC*lm[m.v[i]/NC]+(m.v[i]%NC);g^=ls[m.v[i]/NC];} g^=sortsign(w,m.n); Mono q;q.n=m.n; for(int i=0;i<m.n;i++)q.v[i]=w[i]; Mono r,best=q;int h,bh=1; for(auto&pp:GP){img(q,pp,r,h); if(r<best){best=r;bh=h;}} q=best; if(bh<0)g^=1; R.col[j]=q; f[j]=g?P-1:1; R.idx[q]=j; }
   R.piv=E.piv; R.row=E.row; for(size_t r=0;r<R.row.size();r++){u64 a=f[R.piv[r]]; for(int j=0;j<n;j++)R.row[r][j]=(u64)R.row[r][j]*(a*f[j]%P)%P;} };
 auto getE=[&](const Ch&c,Sp&tmp)->const Sp*{ Ch k=c; array<int,3> o{0,1,2}; sort(o.begin(),o.end(),[&](int a,int b){return c[2+a]>c[2+b]||(c[2+a]==c[2+b]&&a<b);}); for(int i=0;i<3;i++)k[2+i]=c[2+o[i]]; auto it=MM.find(k); if(it==MM.end())return nullptr; if(k==c)return &it->second; permE(it->second,o,tmp); return &tmp; };
 auto expand=[&](const Sp&E,const vector<u64>&v){ SP r; vector<Mono> seen; for(size_t j=0;j<v.size();j++)if(v[j]){ seen.clear(); for(auto&pp:GP){Mono s;int g; img(E.col[j],pp,s,g); bool d=false; for(auto&y:seen)if(y==s){d=true;break;} if(d)continue; seen.push_back(s); r.push_back({s,(u32)(g>0?v[j]:P-v[j])});} } return r; };
 for(auto&lv:byl){ auto V=lv.second; sort(V.begin(),V.end(),[&](const Ch&a,const Ch&b){return dims[a]>dims[b];});
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t q=0;q<V.size();q++){ Ch c=V[q]; Sp&E=MM.at(c); int dm=dims.at(c); if(!dm)continue; enumS(c,E); if(c[5]==0){E.row={{1}};E.piv={0};continue;} mt19937_64 rng(12345+q); vector<pair<const vector<SP>*,shared_ptr<Sp>>> dec; vector<const Sp*> de; vector<double> wt; for(auto&g:gen){Ch d=c-g.first; if(!nonneg(d))continue; auto sp=make_shared<Sp>(); const Sp*e=getE(d,*sp); if(!e||e->row.empty())continue; dec.push_back({&g.second,sp});de.push_back(e);wt.push_back(g.second.size()*(double)e->row.size());} if(dec.empty()){fprintf(stderr,"nodec\n");exit(3);} discrete_distribution<int> pick(wt.begin(),wt.end()); int fail=0; 
    while((int)E.row.size()<dm){ Poly z; int nt=fail>20?12:4; for(int t=0;t<nt;t++){ int i=pick(rng); auto&gs=*dec[i].first; const Sp&e=*de[i]; vector<u64> v(e.col.size(),0); for(int s=0;s<(fail>20?16:5);s++){auto&R=e.row[rng()%e.row.size()]; u64 f=rng()%P; for(size_t j=0;j<v.size();j++)v[j]=(v[j]+f*R[j])%P;} SP x=expand(e,v); u64 f=rng()%P; auto&gg=gs[rng()%gs.size()]; Mono mm;int s; for(auto&X:gg){u64 h=f*X.second%P; for(auto&Y:x)if(mulm(X.first,Y.first,mm,s)){ if(!canon(mm))continue; add(z,mm,s>0?h*Y.second%P:P-h*Y.second%P);}} }
      if(insert(E,z))fail=0; else if(++fail>60){ // systematic pass: every generator times random dense elements
        for(size_t i=0;i<dec.size()&&(int)E.row.size()<dm;i++)for(auto&gg:*dec[i].first){ const Sp&e=*de[i]; int bad=0; while((int)E.row.size()<dm&&bad<2){ vector<u64> v(e.col.size(),0); int cnt=0; for(auto&R:e.row){u64 f=rng()%P; for(size_t j=0;j<v.size();j++)v[j]+=f*R[j]; if(++cnt==400){for(auto&y:v)y%=P;cnt=0;}} for(auto&y:v)y%=P; SP x=expand(e,v); Poly z2; Mono mm;int s; for(auto&X:gg){u64 h=X.second; for(auto&Y:x)if(mulm(X.first,Y.first,mm,s)){ if(!canon(mm))continue; add(z2,mm,s>0?h*Y.second%P:P-h*Y.second%P);}} if(!insert(E,z2))bad++; } }
        if((int)E.row.size()<dm)fprintf(stderr,"rank stuck %zu/%d at %d %d %d %d %d %d\n",E.row.size(),dm,c[0],c[1],c[2],c[3],c[4],c[5]);break;} } } }
 printf("# built %zu blocks t=%.1f\n",order.size(),T()); fflush(stdout);
 // delta
 auto hpoly=[&](int i,int a,int b){ map<pair<int,int>,u64> p; for(int x=0;x<=a;x++)for(int y=0;y<=b;y++){ auto ph=[&](int i,int a,int b){return Lid[{a,b,1<<i}];}; int u=ph(i,x,y),v=ph(i,a-x,b-y); p[{min(u,v),max(u,v)}]+=ha; u=ph((i+1)%3,x,y);v=ph((i+2)%3,a-x,b-y); p[{min(u,v),max(u,v)}]+=2*hb;} return p;};
 vector<vector<pair<pair<int,int>,u64>>> hp(L.size()); for(size_t v=0;v<L.size();v++){int S=L[v].S; int i=S==6?0:S==5?1:S==3?2:-1; if(i<0)continue; for(auto&x:hpoly(i,L[v].a,L[v].b))hp[v].push_back({x.first,S==5?(P-x.second%P)%P:x.second%P});}
 for(int Th=T0;Th<=TH;Th++)for(int cc=0;cc<(Th%3?1:2);cc++){ int mult=(Th%3?3:(cc?2:1))*(NP==NM?1:2); 
  struct Vs{ unordered_map<Mono,int,MH> id; vector<Mono> col; vector<pair<const Sp*,Ch>> m; }; map<int,Vs> VV; deque<Sp> hold; int ymax=Th+NP+NM, ylim=getenv("YL")?atoi(getenv("YL")):99;
  auto vs=[&](int Y)->Vs&{ auto it=VV.find(Y); if(it!=VV.end())return it->second; Vs&V=VV[Y]; if(Y<0||Y>ymax)return V; for(int a=0;a<=min(Y,Th);a++)for(int b=0;b<=min(Y,Th-a);b++){int c=Th-a-b; if(c>Y||(b+2*c)%3!=cc)continue; Sp E; enumS(Ch{NP,NM,a,b,c,Y},E); for(auto&x:E.col){V.id[x]=V.col.size();V.col.push_back(x);} } for(auto&d:dims){Ch c=d.first; if(c[0]!=NP||c[1]!=NM||c[2]+c[3]+c[4]!=Th||(c[3]+2*c[4])%3!=cc||!d.second||c[5]!=Y)continue; hold.emplace_back(); const Sp*e=getE(c,hold.back()); V.m.push_back({e,c}); } return V; };
  auto del=[&](const SP&f,Vs&W,vector<u64>&o){ for(auto&x:f){ int od=0; for(int q=0;q<x.first.n;q++){int vv=x.first.v[q]; auto&H=hp[vv/NC]; if(!H.empty()){ Mono rest; int k=0; for(int z=0;z<x.first.n;z++)if(z!=q)rest.v[k++]=x.first.v[z]; rest.n=k; u64 c=(od&1)?P-x.second:x.second; int cp=vv%NC; for(auto&y:H)for(int side=0;side<(NG==3?1:2);side++){ int c1=NG==3?1-cp:(cp+1+side)%3,c2=NG==3?1-cp:(cp+2-side)%3; Mono h;h.n=2;int a1=NC*y.first.first+c1,b1=NC*y.first.second+c2; h.v[0]=min(a1,b1);h.v[1]=max(a1,b1); Mono mm;int g; if(!mulm(h,rest,mm,g))continue; auto jt=W.id.find(mm); if(jt==W.id.end())continue; u64 u=c*y.second%P; auto&w=o[jt->second]; w=(w+(g>0?u:P-u))%P;} } od+=odd2(vv);} } };
  string out; long prM=0; map<int,long> rk; map<int,int> dv; for(int Y=1;Y<=min(ymax,ylim);Y++){ Vs&V=vs(Y); Vs&U=vs(Y+1); Vs&D0=vs(Y-1); int n0=V.col.size(),n1=U.col.size(); if(!n0){prM=0;continue;}
    // rows of delta V_{Y-1} in V_Y
    vector<vector<u32>> A(D0.col.size()); 
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t i=0;i<A.size();i++){ Sp E;E.col={D0.col[i]}; SP f=expand(E,{1}); vector<u64> o(n0,0); del(f,V,o); A[i].resize(n1+n0,0); for(int j=0;j<n0;j++)A[i][n1+j]=o[j]; }
    vector<vector<u32>> B,Bm; int dM=0; for(auto&e:V.m){ int nr=e.first->row.size(); size_t o0=B.size(); B.resize(o0+nr); dM+=nr;
      #pragma omp parallel for schedule(dynamic,4)
      for(int r=0;r<nr;r++){ auto&R=e.first->row[r]; vector<u64> v(R.begin(),R.end()); SP f=expand(*e.first,v); vector<u64> o(n1,0); del(f,U,o); vector<u32> w(n1+n0,0); for(int j=0;j<n1;j++)w[j]=o[j]; for(size_t j=0;j<v.size();j++)if(v[j])w[n1+V.id.at(e.first->col[j])]=v[j]; B[o0+r]=w; } }
    vector<int> pc; Bm=B; for(auto&r:Bm)r.resize(n1); long rM=drank(Bm,n1,pc); auto A2=A; pc.clear(); long rV=drank(A2,n1+n0,pc); for(auto&r:A)B.push_back(r); pc.clear(); long rs=drank(B,n1+n0,pc);
    rk[Y]=rV; dv[Y]=n0; long HM=dM-rM-prM, im=rs-rM-rV; // H(M), image in H(V^S)
    char buf[128]; if(HM){sprintf(buf," Y%d: V%d M%d H(M)=%ld img=%ld;",Y,n0,dM,HM,im);out+=buf;} prM=rM; VV.erase(Y-2); }
   long he=0,ho=0; for(auto&x:dv){long v=x.second-rk[x.first]-(rk.count(x.first+1)?rk[x.first+1]:0); ((x.first+Th)&1?ho:he)+=v;}
   printf("%d %d %d %d c%d mult%d %s diagonal even %ld odd %ld t=%.1f\n",3*(NP+NM)+2*Th,NP,NM,Th,cc,mult,out.c_str(),he,ho,T()); fflush(stdout); }
}
