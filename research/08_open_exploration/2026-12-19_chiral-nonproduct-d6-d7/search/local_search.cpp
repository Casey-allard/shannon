#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static int D,N,DEG; static vector<int> POW7; static vector<array<int,8>> OFFS; static vector<uint32_t> ADJ; // N*DEG

static inline int nonzero_deg(){int x=1; for(int i=0;i<D;i++) x*=3; return x-1;}
static void make_offsets(){
  OFFS.clear(); int tot=1; for(int i=0;i<D;i++) tot*=3;
  for(int code=0;code<tot;code++){
    int t=code; array<int,8> o{}; bool any=false;
    for(int k=0;k<D;k++){int q=t%3;t/=3; o[k]=(q==0?0:(q==1?1:-1)); if(o[k]) any=true;}
    if(any) OFFS.push_back(o);
  }
}
static uint32_t addoff(uint32_t v,const array<int,8>&o){
  uint32_t t=v, r=0;
  for(int k=0;k<D;k++){int a=t%7; t/=7; int b=(a+o[k]+7)%7; r += b*POW7[k];}
  return r;
}
static void build_adj(){
  ADJ.resize((size_t)N*DEG);
  #pragma omp parallel for schedule(static)
  for(int v=0;v<N;v++){
    uint32_t* row=&ADJ[(size_t)v*DEG];
    for(int i=0;i<DEG;i++) row[i]=addoff(v,OFFS[i]);
  }
}
static vector<int> read_seed(const string& path){
  ifstream f(path); vector<int> pts;
  if(path.size()>=4 && path.substr(path.size()-4)==".txt"){int x; while(f>>x) pts.push_back(x);}
  else { // JSON via python not needed: accept one int per line too
    int x; while(f>>x) pts.push_back(x);
  }
  return pts;
}
static vector<int> read_pts(const string& path){
  ifstream f(path); string line; vector<int> pts;
  while(getline(f,line)){
    if(line.find('[')==string::npos) continue;
    int x=0; bool in=false; int val=0; vector<char> digits;
    // simple scan all numbers after [
    for(char c:line){ if(c=='[') in=true; else if(c==']') in=false; else if(in && isdigit(c)) pts.push_back(c-'0'); }
  }
  return pts;
}
struct State{
  vector<uint8_t> in; vector<int16_t> tight; vector<int> sol; vector<int> pos; vector<int> cand; vector<int> chosen; vector<int> pool;
  State(): in(N,0),tight(N,0),pos(N,-1){ sol.reserve(256); cand.reserve(2048); chosen.reserve(2048); pool.reserve(2048); }
  void addv(int v){ in[v]=1; pos[v]=sol.size(); sol.push_back(v); const uint32_t* r=&ADJ[(size_t)v*DEG]; for(int i=0;i<DEG;i++) tight[r[i]]++; }
  void remv(int v){ in[v]=0; int p=pos[v]; int z=sol.back(); sol[p]=z; pos[z]=p; sol.pop_back(); pos[v]=-1; const uint32_t* r=&ADJ[(size_t)v*DEG]; for(int i=0;i<DEG;i++) tight[r[i]]--; }
  int size()const{return sol.size();}
};
static inline uint64_t xs(uint64_t&s){s^=s<<7;s^=s>>9;return s;}
int main(int argc,char**argv){
  if(argc<7){ cerr<<"usage: local_search <d> <in_pts.param> <iters> <threads> <seed> <out_best.txt>\n"; return 1; }
  D=stoi(argv[1]); N=1; for(int i=0;i<D;i++)N*=7; POW7.resize(D); POW7[0]=1; for(int i=1;i<D;i++)POW7[i]=POW7[i-1]*7;
  DEG=nonzero_deg(); make_offsets();
  string infile=argv[2]; long long iters=atoll(argv[3]); int nth=stoi(argv[4]); uint64_t seed=stoull(argv[5]); string out=argv[6];
  // read coordinates: one point per line with d ints
  vector<array<int,8>> pts; ifstream f(infile); string line;
  while(getline(f,line)){ stringstream ss(line); vector<int> vv; int x; while(ss>>x)vv.push_back(x); if((int)vv.size()==D){array<int,8>a{}; for(int i=0;i<D;i++)a[i]=vv[i]%7; pts.push_back(a);} }
  cerr<<"loaded "<<pts.size()<<" points d="<<D<<" N="<<N<<" deg="<<DEG<<"\n";
  build_adj();
  vector<int> seedpts; for(auto&a:pts){int v=0;for(int i=0;i<D;i++)v+=a[i]*POW7[i];seedpts.push_back(v);}
  // shared best
  vector<int> gbest; int gbest_sz=0; omp_lock_t lk; omp_init_lock(&lk);
  #pragma omp parallel num_threads(nth)
  {
    int tid=omp_get_thread_num(); uint64_t rs=seed+0x9e3779b97f4a7c15ULL*(tid+1);
    State st; bool ok=true;
    for(int v:seedpts){ if(st.in[v]) {ok=false;break;} }
    if(ok) for(int v:seedpts) st.addv(v);
    // fill any free vertices (if seed not maximal)
    for(int v=0;v<N;v++) if(!st.in[v] && st.tight[v]==0) { st.addv(v); }
    // validate no conflicts
    for(int v:st.sol) if(st.tight[v]!=0){ /*selected tight counts selected neighbors? should 0*/ }
    int best=st.size(); vector<int> bestsol=st.sol;
    #pragma omp critical
    { if(best>gbest_sz){gbest_sz=best;gbest=bestsol;} }
    vector<int> freeSet; freeSet.reserve(2048);
    for(long long it=0; it<iters; ++it){
      if(st.sol.empty()) break;
      int u=st.sol[xs(rs)%st.sol.size()];
      st.remv(u);
      // candidates: any v not selected with tight 0; after removing u this is <= adj[u] plus u
      // collect all free by T=neighbors of u with tight0 (not including u since u cannot pair with own neighbors)
      st.cand.clear();
      const uint32_t* r=&ADJ[(size_t)u*DEG];
      for(int i=0;i<DEG;i++){uint32_t w=r[i]; if(!st.in[w] && st.tight[w]==0) st.cand.push_back((int)w);}
      // randomized greedily fill from cand; run a few trials and use largest
      int bestadd=0; vector<int> bestaddset;
      int trials=((it%7)==0?4:1);
      for(int tr=0;tr<trials && !st.cand.empty();tr++){
        vector<int> avail; for(int w:st.cand) if(!st.in[w] && st.tight[w]==0) avail.push_back(w);
        vector<int> added;
        while(!avail.empty()){
          int v=avail[xs(rs)%avail.size()];
          st.addv(v); added.push_back(v);
          // filter avail
          vector<int> na; na.reserve(avail.size());
          for(int w:avail) if(!st.in[w] && st.tight[w]==0 && w!=v) na.push_back(w);
          avail.swap(na);
        }
        if((int)added.size()>bestadd){bestadd=added.size();bestaddset=added;}
        for(int v:added) st.remv(v); // always revert; add best after the trial loop
      }
      if(bestadd==0){ st.addv(u); }
      else { for(int v:bestaddset) if(!st.in[v]) st.addv(v); }
      if(st.size()>best){ best=st.size(); bestsol=st.sol; }
      if(st.size()>gbest_sz){
        #pragma omp critical
        { if(st.size()>gbest_sz){ gbest_sz=st.size(); gbest=st.sol; } }
      }
      if((it&8191)==8191 && best>gbest_sz){
        #pragma omp critical
        { if(best>gbest_sz){gbest_sz=best; gbest=bestsol;} }
      }
      if((it & 2047)==2047 && st.size()>=25){
        State backup=st; int oldsz=st.size();
        int i1=(int)(xs(rs)%st.sol.size()); int u1=st.sol[i1]; st.remv(u1);
        int i2=(int)(xs(rs)%st.sol.size()); int u2=st.sol[i2]; st.remv(u2);
        vector<int> c2; c2.reserve(4000); c2.push_back(u1); c2.push_back(u2);
        for(int uu: {u1,u2}){const uint32_t* rr=&ADJ[(size_t)uu*DEG]; for(int i=0;i<DEG;i++){int w=rr[i];if(!st.in[w]&&st.tight[w]==0)c2.push_back(w);}}
        sort(c2.begin(),c2.end());c2.erase(unique(c2.begin(),c2.end()),c2.end());
        for(int i=(int)c2.size()-1;i>0;i--){int j=(int)(xs(rs)%(i+1));swap(c2[i],c2[j]);}
        for(int v:c2) if(!st.in[v]&&st.tight[v]==0) st.addv(v);
        if(st.size()>best){best=st.size();bestsol=st.sol;}
        if(st.size()<oldsz) st=backup;
        if(st.size()>gbest_sz){
          #pragma omp critical
          { if(st.size()>gbest_sz){gbest_sz=st.size();gbest=st.sol;} }
        }
      }
      if((it & 16383)==16383 && st.size()>=30){
        State backup=st; int oldsz=st.size();
        int k=2 + (int)(xs(rs)%39); if(k>(int)st.size()-2) k=(int)st.size()-2;
        vector<int> removed; removed.reserve(k);
        for(int t=0;t<k;t++){ int idx=(int)(xs(rs)%st.sol.size()); int v=st.sol[idx]; st.remv(v); removed.push_back(v); }
        vector<int> cand2; cand2.reserve(k*800);
        for(int u:removed){ cand2.push_back(u); const uint32_t* rr=&ADJ[(size_t)u*DEG]; for(int i=0;i<DEG;i++){int w=rr[i]; if(!st.in[w]&&st.tight[w]==0) cand2.push_back(w);} }
        sort(cand2.begin(),cand2.end()); cand2.erase(unique(cand2.begin(),cand2.end()),cand2.end());
        for(int i=(int)cand2.size()-1;i>0;i--){int j=(int)(xs(rs)%(i+1)); swap(cand2[i],cand2[j]);}
        for(int v:cand2) if(!st.in[v] && st.tight[v]==0) st.addv(v);
        if(st.size()>best){ best=st.size(); bestsol=st.sol; }
        if(st.size()<oldsz) st=backup; // accept neutral? backup is same old state, if equal keep new
        if(st.size()>gbest_sz){
          #pragma omp critical
          { if(st.size()>gbest_sz){gbest_sz=st.size(); gbest=st.sol;} }
        }
      }
      // occasionally reset to bestsol after plateau? no for now
    }
    #pragma omp critical
    { if(best>gbest_sz){gbest_sz=best;gbest=bestsol;} }
  }
  ofstream o(out); for(int v:gbest){int t=v;for(int k=0;k<D;k++){if(k)o<<" ";o<<t%7;t/=7;} o<<"\n";}
  cout<<"BEST "<<gbest_sz<<"\n";
  return 0;
}
