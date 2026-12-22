// p100-w2 independent C++ forced-zero branch-and-bound certificate.
// Usage: ./dfs input.txt meta.txt
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
static const int MAXD=32;
struct Basis {
  int d;
  int row[MAXD][MAXD]; // row indexed by pivot col
  bool has[MAXD];
  int rank;
  Basis(){ memset(row,0,sizeof(row)); memset(has,0,sizeof(has)); rank=0; }
  bool insert(const int *v0){
    int v[MAXD];
    for(int i=0;i<d;i++) v[i]=v0[i];
    for(int p=0;p<d;p++){
      if(has[p] && v[p]){
        int c=v[p];
        for(int j=p;j<d;j++){ int x=v[j]-c*row[p][j]; x%=7; if(x<0)x+=7; v[j]=x; }
      }
    }
    int q=-1; for(int j=0;j<d;j++) if(v[j]){q=j;break;}
    if(q<0) return false;
    static const int inv[7]={0,1,4,5,2,3,6};
    int iv=inv[v[q]];
    for(int j=q;j<d;j++) v[j]=(v[j]*iv)%7;
    for(int j=q;j<d;j++) row[q][j]=v[j];
    has[q]=true; rank++; return true;
  }
  bool contains(const int *v0) const {
    int v[MAXD];
    for(int i=0;i<d;i++) v[i]=v0[i];
    for(int p=0;p<d;p++){
      if(has[p] && v[p]){
        int c=v[p];
        for(int j=p;j<d;j++){ int x=v[j]-c*row[p][j]; x%=7; if(x<0)x+=7; v[j]=x; }
      }
    }
    for(int j=0;j<d;j++) if(v[j]) return false;
    return true;
  }
};
int d,N,NN;
vector<array<int,MAXD>> Z;
vector<int> W;
vector<long double> qofw; vector<long double> qByWeight;
vector<int> uniq; vector<int> prefix; vector<long double> qdesc;
long double cD;
// stats
long long nodes=0,maxdepth=0,closed_rank=0,closed_end=0,pruned=0,autozero=0,bottleneck_pruned=0;
long long nodecap; int gusebn=0;
long double minmargin=1e9L;
chrono::steady_clock::time_point t0;
void dfs(int p, const Basis &B, long double M, int depth){
  nodes++;
  if(nodes>nodecap){ fprintf(stderr,"CAP %lld\n",nodes); exit(2); }
  if(nodes%1000000==0){ fprintf(stderr,"nodes %lld depth %d rank %d p %d M %.6Lf closed %lld auto %lld\n",nodes,depth,B.rank,p,(double)M,closed_rank,autozero); }
  if(depth>maxdepth) maxdepth=depth;
  Basis b=B; int pp=p;
  while(true){
    long double budget=cD-M;
    if(budget<=0){pruned++;return;}
    int nl=0;
    for(size_t i=0;i<uniq.size();i++){
      if(qofw[i]>=budget) nl=prefix[i]; else break;
    }
    // record margin near comparisons? only when forcing ends
    if(nl>pp){
      for(int i=pp;i<nl;i++) b.insert(Z[i].data());
      pp=nl;
    }
    // skip rows already in span
    while(pp<N){
      bool in=b.contains(Z[pp].data());
      if(in){ pp++; autozero++; }
      else break;
    }
    if(b.rank==d){closed_rank++;return;}
    if(pp>=N){closed_end++;return;}
    break;
  }
  long double budget=cD-M;
  long double q=qByWeight[W[pp]];
  // sanity margin (q vs budget)
  long double marg=fabsl(q-budget); if(marg<minmargin) minmargin=marg;
  if(gusebn){
  // Bottleneck pruning: find a basis of W/F among remaining rows (greedy, q descending).
  // If it spans W/F, any nonzero functional vanishing on F hits at least one of its rows,
  // so adds at least the smallest q in that basis.
  {
    Basis tmp=b; long double lastq=-1.0L;
    for(int i=pp;i<N;i++){
      if(tmp.insert(Z[i].data())){ lastq=qByWeight[W[i]]; if(tmp.rank==d) break; }
    }
    if(tmp.rank==d && M+lastq>=cD){ bottleneck_pruned++; pruned++; return; }
  }
  }
  // zero branch
  { Basis bz=b; bz.insert(Z[pp].data()); dfs(pp+1,bz,M,depth+1); }
  // nonzero branch
  long double M2=M+q;
  if(M2<cD) dfs(pp+1,b,M2,depth+1); else pruned++;
}
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage: dfs input meta\n");return 1;}
  ifstream fi(argv[1]);
  string name; fi>>name>>d>>N>>NN;
  W.resize(N); for(int i=0;i<N;i++) fi>>W[i];
  Z.resize(N);
  for(int i=0;i<N;i++){ Z[i].fill(0); for(int j=0;j<d;j++){ int x;fi>>x; Z[i][j]=(int)(x%7); } }
  ifstream fm(argv[2]);
  string su,sZ,sc; fm>>su>>sZ>>sc;
  long double uD=strtold(su.c_str(),nullptr);
  long double Zsum=strtold(sZ.c_str(),nullptr);
  cD=strtold(sc.c_str(),nullptr);
  // unique weights sorted ascending
  vector<int> uw=W; sort(uw.begin(),uw.end()); uw.erase(unique(uw.begin(),uw.end()),uw.end());
  uniq=uw;
  qofw.resize(uniq.size()); qByWeight.assign(128,0.0L);
  for(size_t i=0;i<uniq.size();i++){
    long double pw=1; for(int k=0;k<uniq[i];k++) pw*=uD;
    qofw[i]=2.0L*pw/Zsum; qByWeight[uniq[i]]=qofw[i];
    prefix.push_back(0);
  }
  // prefix[i] = number of pairs with weight <= uniq[i]
  for(size_t i=0;i<uniq.size();i++){
    int cnt=upper_bound(W.begin(),W.end(),uniq[i])-W.begin();
    prefix[i]=cnt;
  }
  nodecap = (argc>3)? atoll(argv[3]) : 1000000000LL;
  gusebn = (argc>4)? atoi(argv[4]) : 0;
  t0=chrono::steady_clock::now();
  Basis init; init.d=d;
  dfs(0,init,0.0L,0);
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  bool proved = closed_rank>0 && closed_end==0;
  printf("{\"name\":\"%s\",\"d\":%d,\"Npairs\":%d,\"proved\":%s,\"nodes\":%lld,\"max_depth\":%lld,\"closed_rank\":%lld,\"closed_end\":%lld,\"pruned\":%lld,\"autozero\":%lld,\"bottleneck_pruned\":%lld,\"elapsed\":%.3f,\"minmargin\":%.3Le}\n",
    name.c_str(),d,N,proved?"true":"false",nodes,maxdepth,closed_rank,closed_end,pruned,autozero,bottleneck_pruned,el,minmargin);
  return 0;
}
