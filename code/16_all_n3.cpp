// All configurations n_3 up to isomorphism (points and lines not exchanged), one per line. g++ -O2 -std=c++17 -o all_n3 16_all_n3.cpp; ./all_n3 12 > c12.txt
// all configurations n_3 (cubic bipartite graphs, girth>=6) up to isomorphism, by switching from the cyclic one; canonical form by refinement
#include <bits/stdc++.h>
using namespace std; typedef vector<array<int,3>> Cfg; // line -> 3 points
int n;
typedef unsigned long long u64;
struct G{ int N; vector<array<int,3>> a; };
static G mk(const Cfg&c){G g;g.N=2*n;g.a.resize(2*n);vector<int>d(n,0);for(int l=0;l<n;l++)for(int j=0;j<3;j++){int p=c[l][j];g.a[n+l][j]=p;g.a[p][d[p]++]=n+l;}return g;}
static void refine(const G&g,vector<int>&col){ // stable colour refinement, colours 0.. ordered canonically
  int N=g.N; vector<array<int,5>> s(N); int k=0; {set<int> t(col.begin(),col.end());k=t.size();}
  while(true){ for(int v=0;v<N;v++){int x[3]={col[g.a[v][0]],col[g.a[v][1]],col[g.a[v][2]]};sort(x,x+3);s[v]={col[v],x[0],x[1],x[2],v};}
    sort(s.begin(),s.end()); int c=-1; vector<int> nc(N); for(int i=0;i<N;i++){ if(i==0||!(s[i][0]==s[i-1][0]&&s[i][1]==s[i-1][1]&&s[i][2]==s[i-1][2]&&s[i][3]==s[i-1][3]))c++; nc[s[i][4]]=c;}
    col=nc; if(c+1==k)break; k=c+1; } }
static void canon(const G&g,vector<int> col,vector<unsigned char>&best,bool&have){ refine(g,col); int N=g.N; vector<int> cnt(N,0); for(int v=0;v<N;v++)cnt[col[v]]++;
  int cell=-1; for(int c=0;c<N;c++)if(cnt[c]>1){cell=c;break;}
  if(cell<0){ vector<unsigned char> code; code.reserve(3*n); vector<int> inv(N); for(int v=0;v<N;v++)inv[col[v]]=v; for(int i=0;i<N;i++){int v=inv[i]; if(v>=n){int x[3]={col[g.a[v][0]],col[g.a[v][1]],col[g.a[v][2]]};sort(x,x+3);for(int q:x)code.push_back(q);}} if(!have||code<best){best=code;have=true;} return; }
  for(int v=0;v<N;v++)if(col[v]==cell){ vector<int> c2(N); for(int w=0;w<N;w++)c2[w]=2*col[w]+1; c2[v]=2*col[v]; // compress
      vector<int> t(c2); sort(t.begin(),t.end()); t.erase(unique(t.begin(),t.end()),t.end()); for(int&w:c2)w=lower_bound(t.begin(),t.end(),w)-t.begin(); canon(g,c2,best,have);} }
static string key(const Cfg&c){G g=mk(c); vector<int> col(2*n); for(int v=0;v<2*n;v++)col[v]=v<n?0:1; vector<unsigned char> b; bool h=false; canon(g,col,b,h); return string(b.begin(),b.end());}
static bool ok(const Cfg&c){ vector<unsigned> m(n,0); for(auto&l:c){ if(l[0]==l[1]||l[1]==l[2]||l[0]==l[2])return false; for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){ if(m[l[i]]>>l[j]&1)return false; m[l[i]]|=1u<<l[j]; } } return true; }
int main(int ac,char**av){ n=atoi(av[1]); Cfg c0(n); for(int i=0;i<n;i++)c0[i]={i,(i+1)%n,(i+3)%n}; unordered_map<string,int> seen; vector<Cfg> L; seen[key(c0)]=0; L.push_back(c0);
  for(size_t i=0;i<L.size();i++){ Cfg c=L[i]; for(int l=0;l<n;l++)for(int m=l+1;m<n;m++)for(int a=0;a<3;a++)for(int b=0;b<3;b++){ if(c[l][a]==c[m][b])continue; Cfg d=c; swap(d[l][a],d[m][b]); if(!ok(d))continue; string k=key(d); if(seen.emplace(k,L.size()).second)L.push_back(d);} }
  fprintf(stderr,"n=%d classes %zu\n",n,L.size()); for(auto&c:L){for(auto&l:c)printf("%d,%d,%d ",l[0],l[1],l[2]);printf("\n");} }
