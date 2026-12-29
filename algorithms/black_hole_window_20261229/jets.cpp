// cohomology of jets on C^2 of one field phi with psi -> phi^2 (A2 Wess-Zumino model).  usage: wz np nm  ; prints n+ n- a(phi) b(psi) dimH
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef uint64_t u64; typedef uint32_t u32; static const u64 P=134217689ULL;
u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;} u64 inv(u64 a){return pw(a,P-2);}
size_t drank(vector<vector<u32>>&D,int n){ size_t R=D.size(),rk=0; int c0=0; const int B=128; vector<char> used(R,0);
  while(c0<n&&rk<R){ int W=min(n,c0+B),w=W-c0; vector<int> rows; for(size_t i=0;i<R;i++)if(!used[i])rows.push_back(i); int m=rows.size(); vector<u64> X((size_t)m*w); for(int i=0;i<m;i++)for(int j=0;j<w;j++)X[(size_t)i*w+j]=D[rows[i]][c0+j];
    vector<vector<u64>> comb(m); vector<int> pi; vector<char> isp(m,0);
    for(int j=0;j<w;j++){ int q=-1; for(int i=0;i<m;i++)if(!isp[i]&&X[(size_t)i*w+j]){q=i;break;} if(q<0)continue; u64 iv=inv(X[(size_t)q*w+j]); int k=pi.size(); isp[q]=1;
      for(int i=0;i<m;i++){ if(isp[i])continue; u64 x=X[(size_t)i*w+j]; if(!x)continue; u64 f=(P-x*iv%P)%P; for(int t=j;t<w;t++)X[(size_t)i*w+t]=(X[(size_t)i*w+t]+f*X[(size_t)q*w+t])%P; if((int)comb[i].size()<=k)comb[i].resize(k+1,0); comb[i][k]=f; }
      pi.push_back(q); }
    int K=pi.size(),z=n-W; vector<vector<u32>> PQ(K,vector<u32>(z)); for(int k=0;k<K;k++){ auto&R0=D[rows[pi[k]]]; vector<u64> a(z); for(int j=0;j<z;j++)a[j]=R0[W+j]; auto&cb=comb[pi[k]]; for(int t=0;t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t];const u32*q=PQ[t].data(); for(int j=0;j<z;j++)a[j]+=f*q[j];} for(int j=0;j<z;j++)PQ[k][j]=a[j]%P; used[rows[pi[k]]]=1; }
    #pragma omp parallel if((double)m*z*K>3e6)
    { vector<u64> a(z);
    #pragma omp for schedule(dynamic,16)
    for(int i=0;i<m;i++){ if(isp[i]||comb[i].empty())continue; auto&cb=comb[i]; auto&R0=D[rows[i]]; for(int j=0;j<z;j++)a[j]=R0[W+j]; for(int t=0;t<(int)cb.size();t++)if(cb[t]){u64 f=cb[t]; const u32*q=PQ[t].data(); u64*aa=a.data(); for(int j=0;j<z;j++)aa[j]+=f*q[j];} for(int j=0;j<z;j++)R0[W+j]=a[j]%P; } }
    rk+=K; c0=W; for(int i=0;i<m;i++)if(isp[i]){vector<u32>().swap(D[rows[i]]);} }
  return rk; }
// sparse rank: repeatedly take rows whose leading column is new (structured), then dense Schur complement
typedef vector<pair<int,u32>> Row;
size_t srank(vector<Row>&M,int n){ // eliminate with leading-column pivots; rows reduced lazily in order of length
  vector<int> ord(M.size()); iota(ord.begin(),ord.end(),0); sort(ord.begin(),ord.end(),[&](int a,int b){return M[a].size()<M[b].size();}); vector<int> piv(n,-1); vector<int> left; size_t rk=0;
  for(int i:ord){ if(M[i].empty())continue; int best=-1; for(auto&x:M[i])if(piv[x.first]<0){best=x.first;} // last free column
    // accept only if its leading (first) column free
    int c=M[i][0].first; if(piv[c]<0){piv[c]=i;rk++;} else left.push_back(i); (void)best; }
  // normalize pivots
  #pragma omp parallel for schedule(dynamic,64)
  for(int c=0;c<n;c++)if(piv[c]>=0){auto&r=M[piv[c]];u64 iv=inv(r[0].second);for(auto&x:r)x.second=x.second*iv%P;}
  vector<int> fc(n,-1);int nf=0; for(int c=0;c<n;c++)if(piv[c]<0)fc[c]=nf++;
  if(left.empty()||!nf)return rk; 
  // random compression when many left rows
  vector<vector<u32>> D; int L=left.size(); int need=min(L,nf+20); D.resize(need); bool comp=L>need; 
  #pragma omp parallel
  { vector<u64> v(n);
  #pragma omp for schedule(dynamic,4)
  for(int k=0;k<need;k++){ fill(v.begin(),v.end(),0); mt19937_64 g(k+77); if(!comp){for(auto&x:M[left[k]])v[x.first]=x.second;} else { for(auto&x:M[left[k]])v[x.first]=x.second; for(int t=need;t<L;t++){u64 f=g()%P; for(auto&x:M[left[t]])v[x.first]=(v[x.first]+f*x.second)%P;} }
    for(int c=0;c<n;c++)if(v[c]&&piv[c]>=0){u64 f=P-v[c]; for(auto&x:M[piv[c]])v[x.first]=(v[x.first]+f*x.second)%P;}
    D[k].resize(nf); for(int c=0;c<n;c++)if(fc[c]>=0)D[k][fc[c]]=v[c]; } }
  return rk+drank(D,nf); }
int np_,nm_; struct Lt{int a,b;}; vector<Lt> L; int id[40][40];
typedef basic_string<unsigned char> S; // sorted phi ids, 255, sorted psi ids
void en(int a,int b,int n,int m,vector<S>&out){ S cur; function<void(int,int,int,int)> ps=[&](int st,int k,int x,int y){ if(k==0){if(!x&&!y)out.push_back(cur);return;} for(int q=st;q<(int)L.size();q++){if(L[q].a>x||L[q].b>y)continue;cur.push_back(q);ps(q+1,k-1,x-L[q].a,y-L[q].b);cur.pop_back();} };
  function<void(int,int,int,int)> ph=[&](int st,int k,int x,int y){ if(k==0){cur.push_back(255);ps(0,b,x,y);cur.pop_back();return;} for(int q=st;q<(int)L.size();q++){if(L[q].a>x||L[q].b>y)continue;cur.push_back(q);ph(q,k-1,x-L[q].a,y-L[q].b);cur.pop_back();} }; ph(0,a,n,m); }
int main(int ac,char**av){ np_=atoi(av[1]);nm_=atoi(av[2]); vector<pair<int,int>> o; for(int a=0;a<=np_;a++)for(int b=0;b<=nm_;b++)o.push_back({a,b}); sort(o.begin(),o.end(),[](auto x,auto y){return x.first+x.second!=y.first+y.second?x.first+x.second<y.first+y.second:x<y;}); for(auto&x:o){id[x.first][x.second]=L.size();L.push_back({x.first,x.second});}
  int TM=2*(np_+nm_)+6; double t0=omp_get_wtime(); for(int T=0;T<=TM;T++){ map<int,vector<S>> C; for(int b=0;2*b<=T;b++){en(T-2*b,b,np_,nm_,C[b]);} map<int,long> r; for(int b=1;2*b<=T;b++){ auto&A=C[b];auto&B=C[b-1]; if(A.empty()||B.empty())continue; unordered_map<string,int> ix; for(size_t i=0;i<B.size();i++)ix[string(B[i].begin(),B[i].end())]=i; vector<Row> M(A.size());
      #pragma omp parallel for schedule(dynamic,64)
      for(size_t i=0;i<A.size();i++){ auto&s=A[i]; int a=T-2*b; map<int,u64> row; for(int k=0;k<b;k++){ Lt l=L[s[a+1+k]]; for(int x=0;x<=l.a;x++)for(int y=0;y<=l.b;y++){ S f(s.begin(),s.begin()+a); f.push_back(id[x][y]);f.push_back(id[l.a-x][l.b-y]); sort(f.begin(),f.end()); f.push_back(255); for(int z=0;z<b;z++)if(z!=k)f.push_back(s[a+1+z]); int j=ix.at(string(f.begin(),f.end())); row[j]=(row[j]+((k&1)?P-1:1))%P; } } for(auto&x:row)if(x.second)M[i].push_back({x.first,(u32)x.second}); }
      r[b]=srank(M,B.size()); }
    for(int b=0;2*b<=T;b++){ long h=(long)C[b].size()-r[b]-r[b+1]; if(h)printf("%d %d %d %d %ld\n",np_,nm_,T-2*b,b,h); } fflush(stdout); }
  fprintf(stderr,"%d %d t=%.1f\n",np_,nm_,omp_get_wtime()-t0); }
