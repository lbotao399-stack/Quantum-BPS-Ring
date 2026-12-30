// SU(3) singlets with letters phi_i, psi_i, f and up to ND (environment) derivatives of one kind: Gram matrix and matrix elements of the one-loop supercharge in the free radial inner product.
// _W: minus the number of psi and f of every selected word. EVAL=file (environment): overlaps _E of the listed words with the selected ones at Y1.
// usage: radial Theta Y0 Y1 c s par maxlen seed cap out     s: 0 = symmetrize under cyclic flavour shift (Theta=0 mod 3), -1 = none ; par: +1,-1, 0 = no projection
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef unsigned char uc; typedef uint64_t u64;
struct Key{ u64 a,b; bool operator==(const Key&o)const{return a==o.a&&b==o.b;} bool operator<(const Key&o)const{return a!=o.a?a<o.a:b<o.b;} };
struct KH{ size_t operator()(const Key&k)const{ u64 h=k.a*0x9e3779b97f4a7c15ULL^(k.b+0x7f4a7c15ULL)*0xff51afd7ed558ccdULL; h^=h>>31; h*=0xc4ceb9fe1a85ec53ULL; return h^(h>>29);} };
// letters 0..2 phi_i, 3..5 psi_i, 6 f ; colour modes: 0..5 offdiag (ij), 6,7 cartan ; mode id = letter*8+colour
int off[3][3]={{-1,0,1},{2,-1,3},{4,5,-1}}; int offi[6]={0,0,1,1,2,2},offj[6]={1,2,0,2,0,1}; const double s2=sqrt(0.5),s6=sqrt(1/6.); double H[3][2]={{s2,s6},{-s2,s6},{0,-2*s6}};
// letters are d^n X/n!: 0-2 phi, 3-5 psi, 6 f, then for each n>=1 eight more: dc, phi, psi, f
inline int der(int l){return l<7?0:(l-7)/8+1;} inline int base(int l){return l<7?l:(l-7)%8==0?7:(l-7)%8-1;} inline int let(int b,int d){return d==0?b:7+8*(d-1)+(b==7?0:b+1);}
inline bool fer(int m){int l=m>>3; int b=base(l); return b==7||(b>=3&&b<6);}
inline double norm2(int l){ int S=base(l)<3?1:base(l)<6?2:base(l)==6?3:0,d=der(l); double r=1; for(int k=2;k<=d+S-1;k++)r*=k; for(int k=2;k<=d;k++)r/=k; return r; } // (n+S-1)!/n!
typedef vector<pair<Key,double>> Vec; typedef unordered_map<Key,double,KH> Map;
Key pack(const uc*m,int n){ uc b[16]; memset(b,255,16); memcpy(b,m,n); Key k; memcpy(&k,b,16); return k; }
int unpack(const Key&k,uc*m){ memcpy(m,&k,16); int n=0; while(n<16&&m[n]!=255)n++; return n; }
int sortm(uc*w,int n){ int s=1; for(int i=1;i<n;i++){uc x=w[i];int j=i;bool o=fer(x);while(j>0&&w[j-1]>x){if(o&&fer(w[j-1]))s=-s;w[j]=w[j-1];j--;}w[j]=x;} for(int i=1;i<n;i++)if(w[i]==w[i-1]&&fer(w[i]))return 0; return s; }
double nrm(const uc*m,int n){ double r=1;int c=1; for(int i=1;i<n;i++){ if(m[i]==m[i-1]){c++;r*=c;}else c=1;} return sqrt(r); }
typedef vector<vector<int>> Word; // traces
void expand(const Word&w,double c0,Map&out){ uc cur[16]; int n=0; function<void(size_t,size_t,int,int,double)> go=[&](size_t t,size_t p,int i0,int i,double c){ if(t==w.size()){ uc b[16]; memcpy(b,cur,n); int s=sortm(b,n); if(s)out[pack(b,n)]+=s*c; return; }
    if(p==w[t].size()){ if(i!=i0)return; if(t+1==w.size())go(t+1,0,0,0,c); else for(int k=0;k<3;k++)go(t+1,0,k,k,c); return; }
    for(int j=0;j<3;j++){ if(p+1==w[t].size()&&j!=i0)continue; int l=w[t][p]; if(i!=j){cur[n++]=l*8+off[i][j];go(t,p+1,i0,j,c);n--;} else for(int h=0;h<2;h++)if(H[i][h]!=0){cur[n++]=l*8+6+h;go(t,p+1,i0,j,c*H[i][h]);n--;} } };
  for(int k=0;k<3;k++)go(0,0,k,k,c0); }
int trc(int m){ int c=m&7; return c<6?(m&~7)|off[offj[c]][offi[c]]:m; }
// independent rows of a dense real matrix, blocked elimination with row pivoting
vector<int> indep(vector<vector<double>>&D,int n,double tol){ size_t R=D.size(); const int B=96; vector<char> used(R,0); vector<int> sel; for(int c0=0;c0<n&&sel.size()<R;){ int W=min(n,c0+B),w=W-c0; vector<int> rows; for(size_t i=0;i<R;i++)if(!used[i])rows.push_back(i); int m=rows.size(); vector<double> X((size_t)m*w); for(int i=0;i<m;i++)for(int j=0;j<w;j++)X[(size_t)i*w+j]=D[rows[i]][c0+j];
    vector<double> cb((size_t)m*w,0.); vector<int> pi; vector<char> isp(m,0);
    for(int j=0;j<w;j++){ int q=-1; double b=tol; for(int i=0;i<m;i++)if(!isp[i]&&fabs(X[(size_t)i*w+j])>b){b=fabs(X[(size_t)i*w+j]);q=i;} if(q<0)continue; double iv=1/X[(size_t)q*w+j]; int k=pi.size(); isp[q]=1; for(int i=0;i<m;i++){ if(isp[i])continue; double f=-X[(size_t)i*w+j]*iv; if(f==0)continue; for(int t=j;t<w;t++)X[(size_t)i*w+t]+=f*X[(size_t)q*w+t]; cb[(size_t)i*w+k]=f; } pi.push_back(q); }
    int K=pi.size(),z=n-W; vector<vector<double>> U(K,vector<double>(z)); for(int k=0;k<K;k++){ auto&r=D[rows[pi[k]]]; auto&u=U[k]; for(int j=0;j<z;j++)u[j]=r[W+j]; for(int t=0;t<k;t++){double f=cb[(size_t)pi[k]*w+t]; if(f!=0)for(int j=0;j<z;j++)u[j]+=f*U[t][j];} }
    #pragma omp parallel for schedule(dynamic,32)
    for(int i=0;i<m;i++){ if(isp[i])continue; double*a=D[rows[i]].data()+W; int t=0; const double*f=&cb[(size_t)i*w]; for(;t+4<=K;t+=4){ const double*u0=U[t].data(),*u1=U[t+1].data(),*u2=U[t+2].data(),*u3=U[t+3].data(); double f0=f[t],f1=f[t+1],f2=f[t+2],f3=f[t+3]; for(int j=0;j<z;j++)a[j]+=f0*u0[j]+f1*u1[j]+f2*u2[j]+f3*u3[j]; } for(;t<K;t++)for(int j=0;j<z;j++)a[j]+=f[t]*U[t][j]; }
    for(int k:pi){used[rows[k]]=1;sel.push_back(rows[k]);vector<double>().swap(D[rows[k]]);} c0=W; } sort(sel.begin(),sel.end()); return sel; }
int main(int ac,char**av){ int ND=getenv("ND")?atoi(getenv("ND")):0, NL=7+8*ND, NMO=NL*8; if(ND>3){fprintf(stderr,"at most three derivatives\n");return 1;} int Th=atoi(av[1]),Y0=atoi(av[2]),Y1=atoi(av[3]),cc=atoi(av[4]),sh=atoi(av[5]),par=atoi(av[6]),ml=atoi(av[7]),seed=atoi(av[8]); long cap=atol(av[9]); string out=av[10]; double t0=omp_get_wtime(); auto T=[&]{return omp_get_wtime()-t0;};
  auto wt=[](int l){l=base(l);return l==7?0:l<3?1:l<6?2:3;}; auto cch=[](int l){ l=base(l); int th2=0,th3=0; if(l==7); else if(l<3){th2=l==1;th3=l==2;} else if(l<6){int k=l-3; th2=k!=1;th3=k!=2;} else th2=th3=1; return (th2+2*th3)%3; };
  // group elements as mode maps with sign
  struct Gm{ int p[256]; int s[256]; }; auto shift=[](int l,int k){ int b=base(l),o=l-b; if(b>=6)return l; return o+(b<3?(b+k)%3:3+(b-3+k)%3); }; auto flip=[](int l){ int b=base(l),o=l-b; return o+(b==0?1:b==1?0:b==3?4:b==4?3:b); }; vector<Gm> grp; { Gm e; for(int i=0;i<NMO;i++){e.p[i]=i;e.s[i]=1;} vector<Gm> cyc={e}; if(sh==0){ Gm a=e; for(int k=1;k<3;k++){ for(int i=0;i<NMO;i++){int l=i>>3;int l2=shift(l,k); a.p[i]=l2*8+(i&7);a.s[i]=1;} cyc.push_back(a);} } grp=cyc; if(par){ for(auto&g:cyc){ Gm a; for(int i=0;i<NMO;i++){int l=i>>3; int l2=flip(l); int m=trc(l2*8+(i&7)); a.p[i]=g.p[m]; a.s[i]=base(l)>=6?-1:1;} grp.push_back(a);} } }
  size_t nc=par?grp.size()/2:grp.size();
  auto symm=[&](Map&m,Vec&v){ Map r; if(grp.size()==1)r.swap(m); else for(auto&x:m){ if(fabs(x.second)<1e-14)continue; uc a[16],b[16]; int n=unpack(x.first,a); for(size_t g=0;g<grp.size();g++){ int s=1; for(int i=0;i<n;i++){b[i]=grp[g].p[a[i]];s*=grp[g].s[a[i]];} s*=sortm(b,n); if(g>=nc)s*=par; r[pack(b,n)]+=s*x.second; } } double nn=0; v.clear(); for(auto&x:r)if(fabs(x.second)>1e-11){ uc a[16];int n=unpack(x.first,a); double c=x.second*nrm(a,n); nn+=c*c; v.push_back({x.first,c}); } if(nn<1e-16){v.clear();return;} nn=1/sqrt(nn); for(auto&x:v)x.second*=nn; };
  // necklaces
  vector<vector<int>> nk; for(int len=2;len<=ml;len++){ vector<int> w(len); function<void(int,int)> go=[&](int p,int th){ int nd=0; for(int i=0;i<p;i++)nd+=der(w[i]); if(nd>ND||th+(len-p)-(ND-nd)>Th)return; if(p==len){ vector<int> r=w; for(int k=1;k<len;k++){rotate(r.begin(),r.begin()+1,r.end()); if(r<w)return;} nk.push_back(w); return;} for(int l=(p?w[0]:0);l<NL;l++){w[p]=l;go(p+1,th+wt(l));} }; go(0,0); }
  auto inf=[&](const vector<int>&w){ array<int,4> r{(int)w.size(),0,0,0}; for(int l:w){r[1]+=wt(l);r[2]+=cch(l);r[3]+=der(l);} r[2]%=3; return r; };
  vector<array<int,4>> ni; for(auto&w:nk)ni.push_back(inf(w));
  vector<Vec> prev,cur; for(int Y=Y0;Y<=Y1;Y++){ vector<Word> W; vector<int> mx; { Word w; function<void(size_t,int,int,int,int)> go=[&](size_t s,int y,int t,int c,int d){ if(y==0){ if(t==0&&d==0&&(c%3+3)%3==0){W.push_back(w);int m=0;for(auto&x:w)m=max(m,(int)x.size());mx.push_back(m);} return;} for(size_t q=s;q<nk.size();q++){ if(ni[q][0]>y||ni[q][0]==y-1||ni[q][1]>t||ni[q][3]>d)continue; w.push_back(nk[q]); go(q,y-ni[q][0],t-ni[q][1],c-ni[q][2],d-ni[q][3]); w.pop_back(); } }; go(0,Y,Th,cc,ND); }
    // order: random but short traces preferred
    mt19937_64 rng(seed+Y); vector<pair<double,int>> o; for(size_t i=0;i<W.size();i++)o.push_back({mx[i]+(rng()%1000000)*1e-6*1.5,(int)i}); sort(o.begin(),o.end()); size_t nw=W.size(); if((long)o.size()>cap)o.resize(cap); 
    size_t nall=0; { int K=atoi(av[11+Y-Y0]); K=K*11/10+60; vector<vector<double>> A(o.size()); vector<array<double,2>> sg(o.size()); const double none=-1e300;
      #pragma omp parallel for schedule(dynamic,4)
      for(size_t i=0;i<o.size();i++){ Map m; Vec v; expand(W[o[i].second],1,m); symm(m,v); if(v.empty()){sg[i]={none,none};continue;} double h1=0,h2=0; for(auto&x:v){ KH h; u64 q=h(x.first); h1+=x.second*((q&0xffffff)*1e-7-0.8); h2+=x.second*(((q>>30)&0xffffff)*1e-7-0.8);} if(h1<0){h1=-h1;h2=-h2;} sg[i]={round(h1*1e8),round(h2*1e8)};
        // projections are filled below for the first word of every class only
      }
      map<array<double,2>,int> seen; vector<int> keep; for(size_t i=0;i<o.size();i++){ if(sg[i][0]==none||seen.count(sg[i]))continue; seen[sg[i]]=1; keep.push_back(i); } nall=keep.size(); if((long)nall>4L*K)keep.resize(4L*K); A.resize(keep.size()); fprintf(stderr,"Y=%d classes %zu K %d t=%.0f\n",Y,nall,K,T());
      #pragma omp parallel for schedule(dynamic,4)
      for(size_t i=0;i<keep.size();i++){ Map m; Vec v; expand(W[o[keep[i]].second],1,m); symm(m,v); A[i].assign(K,0.); for(auto&x:v){ KH h; u64 q=h(x.first)*0x9e3779b97f4a7c15ULL; for(int t=0;t<4;t++){ q^=q>>29;q*=0xbf58476d1ce4e5b9ULL;q^=q>>32; A[i][(q>>8)%K]+=(q&1)?x.second:-x.second; } } }
      auto sel=indep(A,K,1e-7); vector<vector<double>>().swap(A); fprintf(stderr,"Y=%d selected %zu t=%.0f\n",Y,sel.size(),T()); cur.assign(sel.size(),Vec());
      #pragma omp parallel for schedule(dynamic,4)
      for(size_t i=0;i<sel.size();i++){ Map m; Vec v; expand(W[o[keep[sel[i]]].second],1,m); symm(m,v); sort(v.begin(),v.end()); v.shrink_to_fit(); cur[i]=v; } }
    size_t n=cur.size(),nnz=0; for(auto&v:cur)nnz+=v.size(); fprintf(stderr,"Y=%d words %zu distinct %zu used %zu nnz %.3g t=%.0f\n",Y,nw,nall,n,(double)nnz,T());
    // state index, sharded
    const int SH=4096; vector<vector<pair<Key,pair<uint32_t,uint32_t>>>> ix(SH); vector<vector<pair<int,double>>> rows(SH); for(int ps=0;ps<16;ps++){ int lo=SH/16*ps,wd=SH/16; vector<vector<tuple<Key,int,double>>> bk(wd); { vector<omp_lock_t> lk(wd); for(auto&l:lk)omp_init_lock(&l);
        #pragma omp parallel
        { vector<vector<tuple<Key,int,double>>> loc(wd);
        #pragma omp for schedule(dynamic,16)
        for(size_t j=0;j<n;j++)for(auto&x:cur[j]){KH h;int q=(int)((h(x.first)>>7)%SH)-lo; if(q>=0&&q<wd)loc[q].push_back({x.first,(int)j,x.second});}
        for(int q=0;q<wd;q++){omp_set_lock(&lk[q]);bk[q].insert(bk[q].end(),loc[q].begin(),loc[q].end());omp_unset_lock(&lk[q]);} } }
      #pragma omp parallel for schedule(dynamic,8)
      for(int q=0;q<wd;q++){ int s=q+lo; sort(bk[q].begin(),bk[q].end(),[](auto&a,auto&b){return get<0>(a)<get<0>(b);}); rows[s].reserve(bk[q].size()); for(size_t i=0;i<bk[q].size();){ size_t k=i; while(k<bk[q].size()&&get<0>(bk[q][k])==get<0>(bk[q][i])){rows[s].push_back({get<1>(bk[q][k]),get<2>(bk[q][k])});k++;} ix[s].push_back({get<0>(bk[q][i]),{(uint32_t)i,(uint32_t)k}}); i=k; } ix[s].shrink_to_fit(); } }
    auto look=[&](const Key&k,double v,double*o){ KH h; int s=(h(k)>>7)%SH; auto it=lower_bound(ix[s].begin(),ix[s].end(),k,[](auto&a,const Key&b){return a.first<b;}); if(it==ix[s].end()||!(it->first==k))return; for(uint32_t i=it->second.first;i<it->second.second;i++)o[rows[s][i].first]+=v*rows[s][i].second; };
    if(getenv("EVAL")&&Y==Y1){ ifstream f(getenv("EVAL")); vector<Word> L; string ln; while(getline(f,ln)){ stringstream q(ln); Word w(1); int x; while(q>>x){ if(x<0)w.push_back({}); else w.back().push_back(x);} L.push_back(w);} size_t nw=L.size(); vector<double> E(nw*n,0.);
      #pragma omp parallel for schedule(dynamic,4)
      for(size_t i=0;i<nw;i++){ Map m; m.reserve(1<<14); expand(L[i],1,m); for(auto&x:m){ uc a[16]; int k=unpack(x.first,a); look(x.first,x.second*nrm(a,k),&E[i*n]); } }
      ofstream g(out+"_E"+to_string(Y),ios::binary); g.write((char*)&nw,8); g.write((char*)&n,8); g.write((char*)E.data(),8*nw*n); }
    vector<double> G(n*n,0.); 
    #pragma omp parallel for schedule(dynamic,4)
    for(size_t j=0;j<n;j++)for(auto&x:cur[j])look(x.first,x.second,&G[j*n]);
    { ofstream f(out+"_G"+to_string(Y),ios::binary); f.write((char*)&n,8); f.write((char*)G.data(),8*n*n); vector<double>().swap(G); fprintf(stderr,"Y=%d Gram t=%.0f\n",Y,T()); }
    { vector<int> g(n); for(size_t j=0;j<n;j++){ uc m[16]; int nn=unpack(cur[j][0].first,m),w=0; for(int i=0;i<nn;i++){int b=base(m[i]>>3); w-=(b>=3&&b<7);} g[j]=w; } ofstream f(out+"_W"+to_string(Y),ios::binary); f.write((char*)g.data(),4*n); } // minus the number of psi and f
    if(getenv("OPS")){ // number operators which are diagonal in the letter basis: f and its derivatives, flavour-three scalars, flavour-three fermions, differentiated letters
      ofstream fo(out+"_O"+to_string(Y),ios::binary); fo.write((char*)&n,8); for(int op=0;op<4;op++){ vector<double> O(n*n,0.);
        #pragma omp parallel for schedule(dynamic,4)
        for(size_t j=0;j<n;j++)for(auto&x:cur[j]){ uc a[16]; int nn=unpack(x.first,a),w=0; for(int i=0;i<nn;i++){int l=a[i]>>3,b=base(l); w+=op==0?b==6:op==1?b==2:op==2?b==5:l>=7&&b!=7;} if(w)look(x.first,x.second*w,&O[j*n]); }
        fo.write((char*)O.data(),8*n*n); } }
    if(Y>Y0){ size_t m=prev.size(); vector<vector<double>> M(4,vector<double>(m*n,0.));
      #pragma omp parallel for schedule(dynamic,2)
      for(size_t j=0;j<m;j++){ Map q[4]; for(auto&x:prev[j]){ uc a[16],b[16]; int nn=unpack(x.first,a); double c=x.second/nrm(a,nn); int fs=1; for(int i=0;i<nn;i++){ int l=a[i]>>3,cl=a[i]&7,bl=base(l); bool isf=fer(a[i]); int D=der(l); if(bl>=3&&bl<7||(bl==7?D>1:D>0)){ // replace mode
              int mult=1; if(!isf){ if(i&&a[i-1]==a[i])continue; for(int k=i+1;k<nn&&a[k]==a[i];k++)mult++; }
              auto emit=[&](int ty,int m1,int m2,double v){ int t=0; for(int k=0;k<i;k++)b[t++]=a[k]; b[t++]=m1;b[t++]=m2; for(int k=i+1;k<nn;k++)b[t++]=a[k]; int s=sortm(b,t); if(s)q[ty][pack(b,t)]+=s*fs*mult*c*v; };
              auto prod=[&](int ty,int X,int Yl,double v){ v*=sqrt(norm2(X)*norm2(Yl)/norm2(l)); auto ent=[&](int i1,int j1,int k1,double w){
                    for(int g=0;g<2;g++){ int mx;double cx=1; if(i1!=k1){if(g)break;mx=X*8+off[i1][k1];}else{cx=H[i1][g];mx=X*8+6+g;if(cx==0)continue;} for(int g2=0;g2<2;g2++){int my;double cy=1; if(k1!=j1){if(g2)break;my=Yl*8+off[k1][j1];}else{cy=H[k1][g2];my=Yl*8+6+g2;if(cy==0)continue;} emit(ty,mx,my,v*w*cx*cy);} } };
                  if(cl<6)for(int k=0;k<3;k++)ent(offi[cl],offj[cl],k,1); else for(int d=0;d<3;d++)if(H[d][cl-6]!=0)for(int k=0;k<3;k++)ent(d,d,k,H[d][cl-6]); };
              // Leibniz rule: with letters d^n X/n! every split of the derivatives has coefficient one
              auto comm=[&](int ty,int X,int Yl,double v,double sg){ for(int e=0;e<=D;e++){prod(ty,let(X,e),let(Yl,D-e),v); prod(ty,let(Yl,e),let(X,D-e),v*sg);} };
              if(bl>=3&&bl<6){ int k=bl-3,i1=(k+1)%3,i2=(k+2)%3; comm(0,i1,i2,1,-1); for(int e=0;e<=D;e++)prod(1,let(k,e),let(k,D-e),1); comm(2,i1,i2,1,1); }
              else if(bl==6)for(int k=0;k<3;k++)comm(3,k,3+k,1,-1);
              if(bl==7)for(int e=1;e<D;e++)prod(3,let(7,e),let(7,D-e),1);
              else for(int e=1;e<=D;e++){ prod(3,let(7,e),let(bl,D-e),1);prod(3,let(bl,D-e),let(7,e),bl>=3&&bl<6?1:-1); } }
            if(isf)fs=-fs; } }
        for(int ty=0;ty<4;ty++)for(auto&x:q[ty])if(fabs(x.second)>1e-13){uc a[16];int nn=unpack(x.first,a);look(x.first,x.second*nrm(a,nn),&M[ty][j*n]);} }
      if(Y==Y1){vector<Vec>().swap(prev);vector<Vec>().swap(cur);for(auto&q:rows)vector<pair<int,double>>().swap(q);for(auto&q:ix)vector<pair<Key,pair<uint32_t,uint32_t>>>().swap(q);}
      ofstream f(out+"_M"+to_string(Y-1),ios::binary); f.write((char*)&m,8);f.write((char*)&n,8); for(auto&A:M){f.write((char*)A.data(),8*m*n);vector<double>().swap(A);} }
    fprintf(stderr,"   done t=%.0f\n",T()); prev.swap(cur); } }
