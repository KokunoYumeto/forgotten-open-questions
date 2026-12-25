// Reads the output of 16_all_n3.cpp: for every indecomposable n_3 and every decomposition into polygons, is there an arrangement of Case I or II?
// g++ -O2 -std=c++17 -o check 16_check_n3.cpp; ./check 12 < c12.txt        with a second argument (./check 12 d) all arrangements are written out one by one as a second test
// for every configuration: is there an arrangement (Steinitz, section 4) of Case I/II? criterion by the last cycle, plus full enumeration with the direct definition (flag -d)
#include <bits/stdc++.h>
using namespace std; int n; int a[80][3]; // points 0..n-1, lines n..2n-1
int M[80]; long long nm; bool direct;
struct Res{bool good; bool small12; bool good0; bool goodMany; bool any3; long long nM, nMgood; map<int,int> ks;} R;
vector<vector<int>> cyc; int cid[80],cpos[80];
void cycles(){ cyc.clear(); vector<char> vis(2*n,0); for(int v=0;v<n;v++)if(!vis[v]){ vector<int> c; int prev=-1,cur=v; while(true){vis[cur]=1; cid[cur]=cyc.size(); cpos[cur]=c.size(); c.push_back(cur); int nx=-1; for(int j=0;j<3;j++){int w=a[cur][j]; if(w==M[cur]||w==prev)continue; nx=w; break;} // first step picks any
      if(prev==-1){} prev=cur; cur=nx; if(cur==v)break; } cyc.push_back(c);} }
int classify(const vector<int>&s){ // direct definition; 1,2,3 or 0 (excluded) 
  static int pos[80]; int N=2*n; for(int i=0;i<N;i++)pos[s[i]]=i; int e[2],k=0; for(int i=N-1;i>=0&&k<2;i--){int d=0;for(int j=0;j<3;j++)d+=pos[a[s[i]][j]]<i; if(d<2){ if(d==0)return 0; e[k++]=i;}}
  int ei=e[0],eh=e[1]; auto far=[&](int i){int b=-1;for(int j=0;j<3;j++){int q=pos[a[s[i]][j]]; if(q>i&&q!=i+1){ if(b!=-1){fprintf(stderr,"two far\n");exit(1);} b=q;}} return b;}; int hi=far(ei),hh=far(eh); if(hi<0||hh<0){fprintf(stderr,"no far\n");exit(1);} if(hh==hi)return 2; if(hh<ei)return 3; return hh<hi?1:2; }
long long cnt[4];
void enumDirect(vector<int>&used,vector<int>&seq){ int k=cyc.size(); if((int)seq.size()==2*n){cnt[classify(seq)]++;return;}
  int left=0; for(int i=0;i<k;i++)left+=!used[i]; for(int i=0;i<k;i++)if(!used[i]){ auto&c=cyc[i]; int L=c.size(); used[i]=1; for(int st=0;st<L;st++)if(c[st]<n)for(int d=-1;d<=1;d+=2){ int last=c[((st-d)%L+L)%L]; if(left>1){ int m=M[last]; if(used[cid[m]])continue; } size_t z=seq.size(); for(int t=0;t<L;t++)seq.push_back(c[((st+d*t)%L+L)%L]); enumDirect(used,seq); seq.resize(z);} used[i]=0; } }
void eval(){ R.nM++; cycles(); int k=cyc.size(); R.ks[k]++; bool g=false,g3=false; for(int C=0;C<k;C++){ auto&c=cyc[C]; int L=c.size(); int ch=0; for(int v:c)ch+=cid[M[v]]==C; ch/=2;
    if(ch==1||ch==2){R.small12=true; if(ch==1){g=true;continue;}}
    if(ch>=2){ for(int st=0;st<L;st++)if(c[st]>=n)for(int d=-1;d<=1;d+=2){ // reading away from last line c[st]
          vector<int> open(80,-1); int comp=0; int firstEnd=-1; for(int t=0;t<L;t++){int v=c[((st+d*t)%L+L)%L]; int m=M[v]; if(cid[m]!=C)continue; if(open[m]>=0){ if(comp==0){comp=1;firstEnd=t;} else { bool dis=open[m]>firstEnd; if(t==L-1){/*first point has a chord completing here: zero predecessors*/ break;} if(dis)g3=true; else {g=true; if(ch>2)R.goodMany=true; else if(ch==2){} } break; } } else open[v]=t; } } }
    if(ch==0&&k>=2){ for(int P=0;P<k;P++)if(P!=C){ auto&p=cyc[P]; int Lp=p.size(); for(int st=0;st<Lp;st++)if(p[st]>=n&&cid[M[p[st]]]==C)for(int d=-1;d<=1;d+=2){ vector<int> open(80,-1); for(int t=1;t<Lp;t++){int v=p[((st+d*t)%Lp+Lp)%Lp]; int m=M[v]; if(cid[m]==C){ if(t<Lp-1){g=true;R.good0=true;} break;} if(cid[m]==P){ if(m==p[st]||open[m]>=0){ if(m!=p[st]&&t<Lp-1)g3=true; if(m!=p[st])break; } else open[v]=t; } if(t==Lp-1){ if(cid[m]!=P&&cid[m]!=C)g3=true; } } } } } }
  if(g){R.good=true;R.nMgood++;} if(g3)R.any3=true; if(direct){ vector<int> used(k,0),seq; long long b1=cnt[1]+cnt[2]; enumDirect(used,seq); bool gd=cnt[1]+cnt[2]>b1; if(gd!=g){printf("MISMATCH k=%d crit %d direct %d\n",k,g,gd);} } }
void rec(int l,unsigned used){ if(l==2*n){eval();return;} for(int j=0;j<3;j++){int p=a[l][j]; if(used>>p&1)continue; M[l]=p;M[p]=l; rec(l+1,used|1u<<p);} }
int main(int ac,char**av){ n=atoi(av[1]); direct=ac>2; string s; long long T=0,bad=0,no12=0,no3=0,conn=0; double minfrac=2; string line; map<string,int> why; while(getline(cin,line)){ vector<int>d(n,0); stringstream ss(line); string w; int l=n; while(ss>>w){int x,y,z; sscanf(w.c_str(),"%d,%d,%d",&x,&y,&z); int q[3]={x,y,z}; for(int j=0;j<3;j++){a[l][j]=q[j]; a[q[j]][d[q[j]]++]=l;} l++;}
    // connected?
    vector<int> st={0}; vector<char> vis(2*n,0); vis[0]=1; int c=0; while(st.size()){int v=st.back();st.pop_back();c++;for(int j=0;j<3;j++)if(!vis[a[v][j]]){vis[a[v][j]]=1;st.push_back(a[v][j]);}} T++; if(c<2*n)continue; conn++;
    R=Res(); R.good=R.small12=R.good0=R.goodMany=R.any3=false; R.nM=R.nMgood=0; memset(cnt,0,sizeof cnt); rec(n,0); if(!R.good){bad++; printf("BAD %s\n",line.c_str());} if(!R.small12)no12++; if(!R.any3)no3++; double f=double(R.nMgood)/R.nM; if(f<minfrac)minfrac=f; if(direct)printf("I %lld II %lld III %lld excluded %lld | matchings %lld\n",cnt[1],cnt[2],cnt[3],cnt[0],R.nM); }
  printf("n=%d classes %lld connected %lld; without good arrangement %lld; no 2-factor with a cycle of 1 or 2 chords %lld; Case III never %lld; smallest share of matchings that are good %.4f\n",n,T,conn,bad,no12,no3,minfrac); }
