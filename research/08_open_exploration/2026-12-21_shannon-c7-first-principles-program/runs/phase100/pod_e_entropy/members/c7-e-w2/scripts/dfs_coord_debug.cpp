// p100-w2 coordinate forced-zero DFS with S-consistency pruning and leaf enumeration.
// Usage: ./dfs_coord input.txt meta.txt emax [nodecap]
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
static const int inv7[7]={0,1,4,5,2,3,6};
int d,N,NN;
vector<array<int,MAXD>> T;
vector<int> W;
vector<long double> qByWeight, qofw;
vector<int> uniq, prefix;
long double cD;
long long nodes=0,closed_rank=0,closed_leaf=0,closed_end=0,pruned_mass=0,pruned_S=0,leaf_checks=0;
long long nodecap; long double min_gap_force=1e30L,min_gap_prune=1e30L;
chrono::steady_clock::time_point t0;
int emax=3;
bool haveCounter=false; long double counterMass; vector<int> counterAlpha;
struct Basis {
  int d;
  int row[MAXD][MAXD];
  bool has[MAXD];
  int rank;
  Basis(){ memset(row,0,sizeof(row)); memset(has,0,sizeof(has)); rank=0; }
  bool insert(const array<int,MAXD> &v0){
    int v[MAXD]; for(int i=0;i<d;i++) v[i]=v0[i];
    for(int p=0;p<d;p++) if(has[p] && v[p]){
      int c=v[p]; for(int j=p;j<d;j++){ int x=v[j]-c*row[p][j]; x%=7; if(x<0)x+=7; v[j]=x; }
    }
    int q=-1; for(int j=0;j<d;j++) if(v[j]){q=j;break;}
    if(q<0) return false;
    int iv=inv7[v[q]];
    for(int j=q;j<d;j++) v[j]=(v[j]*iv)%7;
    for(int j=q;j<d;j++) row[q][j]=v[j];
    has[q]=true; rank++; return true;
  }
  bool reduces_zero(const array<int,MAXD> &v0) const {
    int v[MAXD]; for(int i=0;i<d;i++) v[i]=v0[i];
    for(int p=0;p<d;p++) if(has[p] && v[p]){
      int c=v[p]; for(int j=p;j<d;j++){ int x=v[j]-c*row[p][j]; x%=7; if(x<0)x+=7; v[j]=x; }
    }
    for(int j=0;j<d;j++) if(v[j]) return false;
    return true;
  }
};
vector<array<int,MAXD>> Svec;
void leaf_check(const Basis &B, long double M){
  leaf_checks++;
  int e=d-B.rank;
  // nullspace basis vectors nv[k] (k=0..e-1)
  vector<array<int,MAXD>> nv(e);
  vector<int> freec;
  for(int j=0;j<d;j++) if(!B.has[j]) freec.push_back(j);
  if((int)freec.size()!=e){ fprintf(stderr,"nullspace dim mismatch\n"); exit(3); }
  for(int k=0;k<e;k++){
    array<int,MAXD> v; v.fill(0); v[freec[k]]=1;
    for(int p=0;p<d;p++) if(B.has[p]){
      int val = (7 - B.row[p][freec[k]]%7)%7; v[p]=val;
    }
    nv[k]=v;
  }
  // Precompute S quotient coordinates and row quotient coordinates
  int ns=Svec.size();
  vector<array<int,MAXD>> Sq(ns);
  for(int s=0;s<ns;s++){
    for(int k=0;k<e;k++){
      int sum=0; for(int j=0;j<d;j++) sum += nv[k][j]*Svec[s][j];
      Sq[s][k]=sum%7;
    }
  }
  // For each row, quotient coordinates U[i][k] = nv_k . T_i
  // memory N*e ints could be 177k*3 ~ 2MB fine
  vector<array<int,MAXD>> U(N);
  for(int i=0;i<N;i++){
    for(int k=0;k<e;k++){
      int sum=0; for(int j=0;j<d;j++) sum += nv[k][j]*T[i][j];
      U[i][k]=sum%7;
    }
  }
  // enumerate projective alpha: first nonzero =1
  vector<int> alpha(e,0);
  function<void(int,int)> rec = [&](int pos, int first){
    if(pos==e){
      // alpha nonzero by construction first position set1
      // consistency with S
      for(int s=0;s<ns;s++){
        int val=0; for(int k=0;k<e;k++) val+=alpha[k]*Sq[s][k];
        if(val%7==0) return;
      }
      long double mass=0;
      for(int i=0;i<N;i++){
        int val=0; for(int k=0;k<e;k++) val+=alpha[k]*U[i][k];
        if(val%7) mass+=qByWeight[W[i]];
      }
      if(mass<cD){
        if(M>mass+1e-18L){ /* shouldn't happen */ }
        haveCounter=true; counterMass=mass; counterAlpha.assign(alpha.begin(),alpha.end());
        fprintf(stderr,"COUNTER alpha e=%d mass=%.18Lf cD=%.18Lf\n",e,mass,cD);
        exit(4);
      }
      return;
    }
    if(pos==first){
      alpha[pos]=1; rec(pos+1,first); alpha[pos]=0;
    } else {
      for(int val=0;val<7;val++){ alpha[pos]=val; rec(pos+1,first); alpha[pos]=0; }
    }
  };
  for(int f=0;f<e;f++){ alpha[f]=0; }
  // first nonzero at each f; generate with pos<f fixed0, pos=f=1
  for(int f=0;f<e;f++){
    for(int k=0;k<e;k++) alpha[k]=0;
    alpha[f]=1;
    // recursive fill positions > f freely
    vector<int> cur=alpha;
    function<void(int)> rec2 = [&](int pos){
      if(pos==e){
        for(int s=0;s<ns;s++){
          int val=0; for(int k=0;k<e;k++) val+=cur[k]*Sq[s][k];
          if(val%7==0) return;
        }
        long double mass=0;
        for(int i=0;i<N;i++){
          int val=0; for(int k=0;k<e;k++) val+=cur[k]*U[i][k];
          if(val%7) mass+=qByWeight[W[i]];
        }
        if(mass<cD){
          haveCounter=true; counterMass=mass; counterAlpha=cur;
          fprintf(stderr,"COUNTER e=%d mass=%.18Lf cD=%.18Lf\n",e,mass,cD);
          exit(4);
        }
        return;
      }
      for(int val=0;val<7;val++){ cur[pos]=val; rec2(pos+1); }
    };
    if(f+1>=e){ /* alpha has just e_f */ 
      // handle directly
      bool ok=true;
      for(int s=0;s<ns;s++){ int val=0; for(int k=0;k<e;k++) val+=alpha[k]*Sq[s][k]; if(val%7==0){ok=false;break;} }
      if(ok){
        long double mass=0;
        for(int i=0;i<N;i++){
          int val=0; for(int k=0;k<e;k++) val+=alpha[k]*U[i][k];
          if(val%7) mass+=qByWeight[W[i]];
        }
        if(mass<cD){ haveCounter=true; counterMass=mass; counterAlpha.assign(alpha.begin(),alpha.end()); fprintf(stderr,"COUNTER e=%d mass=%.18Lf\n",e,mass); exit(4); }
      }
    } else rec2(f+1);
  }
}
void dfs(int p, const Basis &B, long double M, int depth){
  nodes++;
  if(nodes>nodecap){ fprintf(stderr,"CAP %lld\n",nodes); exit(2); }
  if(nodes%100000==0) fprintf(stderr,"nodes %lld depth %d rank %d p %d M %.6Lf closed_rank %lld leaf %lld prS %lld\n",nodes,depth,B.rank,p,(double)M,closed_rank,closed_leaf,pruned_S);
  Basis b=B; int pp=p;
  while(true){
    long double budget=cD-M;
    if(budget<=0){pruned_mass++;return;}
    int nl=0;
    for(size_t i=0;i<uniq.size();i++){ if(qofw[i]>=budget){ nl=prefix[i]; if(nl>0) min_gap_force=min(min_gap_force,fabsl(qofw[i]-budget)); } else { if(i>0){ long double g=fabsl(qofw[i-1]-budget); if(g<min_gap_force) min_gap_force=g;} break; } }
    if(nl>N) nl=N;
    if(nl>pp){
      for(int i=pp;i<nl;i++){
        b.insert(T[i]);
      }
      pp=nl;
    }
    // prune if any S is in span(F)  [must check at EVERY node, even if no new forced zero]
    for(auto &s:Svec) if(b.reduces_zero(s)){ pruned_S++; return; }
    if(b.rank==d){closed_rank++;return;}
    if(pp>=N){closed_end++;return;}
    int e=d-b.rank;
    if(e<=emax){ leaf_check(b,M); closed_leaf++; return; }
    break;
  }
  // branch pair pp
  long double q=qByWeight[W[pp]];
  { Basis bz=b; bz.insert(T[pp]); dfs(pp+1,bz,M,depth+1); }
  long double M2=M+q;
  long double g=fabsl(M2-cD); if(g<min_gap_prune) min_gap_prune=g;
  if(M2<cD){ Svec.push_back(T[pp]); dfs(pp+1,b,M2,depth+1); Svec.pop_back(); }
  else pruned_mass++;
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: dfs_coord input meta emax [nodecap]\n");return 1;}
  ifstream fi(argv[1]); string name; fi>>name>>d>>N>>NN;
  W.resize(N); for(int i=0;i<N;i++) fi>>W[i];
  T.resize(N);
  for(int i=0;i<N;i++){ T[i].fill(0); for(int j=0;j<d;j++){ int x; fi>>x; T[i][j]=(x%7+7)%7; } }
  ifstream fm(argv[2]); string su,sZ,sc; fm>>su>>sZ>>sc;
  long double uD=strtold(su.c_str(),nullptr), Zsum=strtold(sZ.c_str(),nullptr);
  cD=strtold(sc.c_str(),nullptr);
  emax=atoi(argv[3]);
  nodecap=(argc>4)? atoll(argv[4]) : 1000000000LL;
  vector<int> uw=W; sort(uw.begin(),uw.end()); uw.erase(unique(uw.begin(),uw.end()),uw.end()); uniq=uw;
  qofw.resize(uniq.size()); qByWeight.assign(128,0.0L); prefix.resize(uniq.size());
  for(size_t i=0;i<uniq.size();i++){
    long double pw=1; for(int k=0;k<uniq[i];k++) pw*=uD;
    qofw[i]=2.0L*pw/Zsum; qByWeight[uniq[i]]=qofw[i];
    prefix[i]=upper_bound(W.begin(),W.end(),uniq[i])-W.begin();
  }
  fprintf(stderr,"DEBUG uniq %zu first weights %d %d %d q %.9Lf %.9Lf cD %.9Lf N %d d %d\n",uniq.size(),uniq[0],uniq[1],uniq[2],qofw[0],qofw[1],cD,N,d);
  t0=chrono::steady_clock::now();
  Basis init; init.d=d; Svec.clear();
  dfs(0,init,0.0L,0);
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  bool proved=(closed_rank+closed_leaf>0) && closed_end==0 && !haveCounter;
  printf("{\"name\":\"%s\",\"d\":%d,\"Npairs\":%d,\"emax\":%d,\"proved\":%s,\"nodes\":%lld,\"closed_rank\":%lld,\"closed_leaf\":%lld,\"closed_end\":%lld,\"pruned_mass\":%lld,\"pruned_S\":%lld,\"leaf_checks\":%lld,\"elapsed\":%.3f,\"min_gap_force\":%.6Le,\"min_gap_prune\":%.6Le}\n",
    name.c_str(),d,N,emax,proved?"true":"false",nodes,closed_rank,closed_leaf,closed_end,pruned_mass,pruned_S,leaf_checks,el,min_gap_force,min_gap_prune);
  return 0;
}
