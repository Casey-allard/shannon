#include <cstdio>
#include <cstdint>
#include <vector>
#include <ctime>
using namespace std;
int NV=49,NC; vector<int> cl[2000],cl_by_v[49]; int cap[2000],zc[49],x[49],add[2000]; long long solcnt=0,nodes=0;
FILE* out;
inline void include_v(int v){ for(int cid:cl_by_v[v]){ cap[cid]--; if(cap[cid]==0) for(int u:cl[cid]) zc[u]++; } }
inline void exclude_v(int v){ for(int cid:cl_by_v[v]){ if(cap[cid]==0) for(int u:cl[cid]) zc[u]--; cap[cid]++; } }
void save(){for(int i=0;i<49;i++) fprintf(out,"%d%c",x[i],i==48?'\n':' '); solcnt++;}
void dfs(int cursum, uint64_t rem){
 nodes++; if(nodes%1000000==0) fprintf(stderr,"nodes %lld sols %lld\n",nodes,solcnt);
 int needed=22-cursum;
 if(needed<0) return;
 if(needed==0){for(int i=0;i<49;i++) if((rem>>i)&1) x[i]=0; save(); return;}
 int active[49],na=0;
 for(int v=0;v<49;v++) if(((rem>>v)&1) && zc[v]==0) active[na++]=v;
 if(na<needed) return;
 if(na==needed){
  // select all active; check each clique cap >= #active in clique
  bool ok=true;
  for(int a=0;a<na && ok;a++){ for(int cid:cl_by_v[active[a]]){ add[cid]++; if(add[cid]>cap[cid]){ok=false;break;} } }
  // clear add: need track touched list better: loop active again after saving
  if(ok){ for(int i=0;i<49;i++) x[i]=0; for(int a=0;a<na;a++) x[active[a]]=1; save(); }
  for(int a=0;a<na;a++){ for(int cid:cl_by_v[active[a]]) add[cid]=0; }
  return;
 }
 // choose active vertex: score = sum over cliques of (cap[cid]==1? 8: cap==2?3:1) ); tie by index
 int best=-1,bs=-1;
 for(int a=0;a<na;a++){int v=active[a]; int sc=0; for(int cid:cl_by_v[v]){ int c=cap[cid]; sc += (c==1?16:(c==2?4:1)); } if(sc>bs){bs=sc;best=v;}}
 uint64_t nrem=rem & ~(1ULL<<best);
 // branch include
 // check allowed: zc[best]==0 by active
 x[best]=1; include_v(best); dfs(cursum+1,nrem); exclude_v(best);
 // branch exclude
 x[best]=0; dfs(cursum,nrem);
}
int main(int argc,char**argv){
 FILE* f=fopen(argv[1],"r"); fscanf(f,"%d",&NC); for(int i=0;i<NC;i++){int s;fscanf(f,"%d",&s);for(int j=0;j<s;j++){int v;fscanf(f,"%d",&v);cl[i].push_back(v);}} fclose(f);
 for(int i=0;i<NC;i++){cap[i]=4;for(int v:cl[i]) cl_by_v[v].push_back(i);} for(int i=0;i<49;i++){zc[i]=0;x[i]=0;}
 out=fopen(argv[2],"w"); double t0=(double)clock()/CLOCKS_PER_SEC; x[0]=1; include_v(0); dfs(1,((1ULL<<49)-1) & ~1ULL); double dt=(double)clock()/CLOCKS_PER_SEC-t0;
 fclose(out); printf("solutions=%lld nodes=%lld time=%.3f\n",solcnt,nodes,dt); return 0;
}
