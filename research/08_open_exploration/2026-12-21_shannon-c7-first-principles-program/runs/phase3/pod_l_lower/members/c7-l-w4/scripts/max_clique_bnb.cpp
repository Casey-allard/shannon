#include <iostream>
#include <vector>
#include <fstream>
#include <algorithm>
#include <numeric>
#include <random>
#include <chrono>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <string>
using namespace std;
static const int MAXN=1700, MAXW=27;
int N,W;
uint64_t adjm[MAXN][MAXW];
int bestSize=0, bestSet[MAXN], curSet[MAXN];
long long nodes=0;
chrono::steady_clock::time_point deadline;
bool timedOut=false;

inline int firstBit(const uint64_t *A){
  for(int w=0;w<W;w++) if(A[w]) return w*64+__builtin_ctzll(A[w]);
  return -1;
}
inline bool any(const uint64_t *A){ for(int w=0;w<W;w++) if(A[w]) return true; return false; }
inline void clearBit(uint64_t *A,int v){ A[v>>6] &= ~(1ULL<<(v&63)); }

void colorSort(const uint64_t *P, int *order, int *bounds, int &m){
  uint64_t Rem[MAXW];
  memcpy(Rem,P,sizeof(uint64_t)*W);
  m=0; int color=0;
  while(any(Rem)){
    color++;
    uint64_t Q[MAXW];
    memcpy(Q,Rem,sizeof(uint64_t)*W);
    while(any(Q)){
      int v=firstBit(Q);
      order[m]=v; bounds[m]=color; m++;
      clearBit(Rem,v);
      clearBit(Q,v);
      for(int w=0;w<W;w++) Q[w] &= ~adjm[v][w];
    }
  }
}

void updateBest(int depth){
  if(depth>bestSize){ bestSize=depth; for(int i=0;i<depth;i++) bestSet[i]=curSet[i]; }
}

void expand(int depth, uint64_t *P){
  nodes++;
  if((nodes & 1023)==0 && chrono::steady_clock::now() > deadline){ timedOut=true; return; }
  int order[MAXN], bounds[MAXN], m;
  colorSort(P,order,bounds,m);
  for(int i=m-1;i>=0;i--){
    if(timedOut) return;
    if(depth + bounds[i] <= bestSize) return;
    int v=order[i];
    uint64_t newP[MAXW];
    for(int w=0;w<W;w++) newP[w]=P[w]&adjm[v][w];
    curSet[depth]=v;
    if(any(newP)){
      expand(depth+1,newP);
    } else {
      updateBest(depth+1);
    }
    clearBit(P,v);
  }
}

int main(int argc,char**argv){
  if(argc<2){ cerr<<"usage: bin graph.bin [time_limit_sec] [seed_best_size]\n"; return 1; }
  double tl= argc>=3 ? atof(argv[2]) : 60.0;
  ifstream in(argv[1], ios::binary);
  in.read((char*)&N,sizeof(int));
  in.read((char*)&W,sizeof(int));
  if(N>MAXN || W>MAXW){ cerr<<"limits\n"; return 1; }
  for(int i=0;i<N;i++){
    vector<uint64_t> tmp(W);
    in.read((char*)tmp.data(), sizeof(uint64_t)*W);
    for(int w=0;w<W;w++) adjm[i][w]=tmp[w];
  }
  cerr<<"loaded N="<<N<<" W="<<W<<"\n";
  // initial greedy randomized clique heuristic
  mt19937 rng(1234567);
  vector<int> order(N); iota(order.begin(),order.end(),0);
  for(int trial=0; trial<200; trial++){
    shuffle(order.begin(),order.end(),rng);
    uint64_t P[MAXW];
    memset(P,0,sizeof(uint64_t)*W);
    for(int i=0;i<N;i++) P[i>>6]|=1ULL<<(i&63);
    vector<int> chosen;
    while(any(P)){
      // pick highest degree among a random subset of candidates
      int bestv=-1,bdeg=-1;
      // collect candidate vertices from P sampled
      vector<int> cand;
      for(int w=0;w<W;w++){
        uint64_t a=P[w];
        while(a){ int b=__builtin_ctzll(a); int v=w*64+b; cand.push_back(v); a&=a-1; }
      }
      if(cand.empty()) break;
      if(trial==0){ bestv=cand[0]; }
      else { bestv=cand[rng()%cand.size()]; }
      chosen.push_back(bestv);
      for(int w=0;w<W;w++) P[w]&=adjm[bestv][w];
    }
    if((int)chosen.size()>bestSize){
      bestSize=chosen.size();
      for(int i=0;i<bestSize;i++) bestSet[i]=chosen[i];
    }
  }
  cerr<<"greedy best="<<bestSize<<"\n";
  // optional seed file (one vertex index per line)
  if(argc>=4){
    ifstream sf(argv[3]);
    vector<int> sv; int x;
    while(sf>>x) sv.push_back(x);
    bool ok=true;
    for(int i=0;i<(int)sv.size() && ok;i++) for(int j=i+1;j<(int)sv.size();j++){
      if(!(adjm[sv[i]][sv[j]>>6] & (1ULL<<(sv[j]&63)))){ ok=false; break; }
    }
    if(ok && (int)sv.size()>bestSize){ bestSize=sv.size(); for(int i=0;i<bestSize;i++) bestSet[i]=sv[i]; }
    cerr<<"seed valid="<<ok<<" seed_size="<<sv.size()<<" best="<<bestSize<<"\n";
  }
  // full bitset P
  uint64_t P[MAXW];
  memset(P,0,sizeof(uint64_t)*W);
  for(int i=0;i<N;i++) P[i>>6]|=1ULL<<(i&63);
  deadline=chrono::steady_clock::now()+chrono::milliseconds((long long)(tl*1000));
  auto t0=chrono::steady_clock::now();
  expand(0,P);
  double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  cout<<"{\n";
  cout<<"  \"n\": "<<N<<",\n";
  cout<<"  \"best_size\": "<<bestSize<<",\n";
  cout<<"  \"timed_out\": "<<(timedOut?"true":"false")<<",\n";
  cout<<"  \"nodes\": "<<nodes<<",\n";
  cout<<"  \"seconds\": "<<sec<<",\n";
  cout<<"  \"best_vertices\": [";
  for(int i=0;i<bestSize;i++){ if(i) cout<<","; cout<<bestSet[i]; }
  cout<<"]\n}\n";
  return 0;
}
