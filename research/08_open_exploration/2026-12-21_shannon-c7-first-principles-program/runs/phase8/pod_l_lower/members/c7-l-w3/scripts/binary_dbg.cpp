#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
int NV=49,NC; vector<int> cl[2000],cl_by_v[49]; int cap[2000],x[49]; long long solcnt=0,nodes=0;
FILE* out;
inline int vcap(int v){for(int cid:cl_by_v[v]) if(cap[cid]<=0) return 0; return 1;}
void save(){for(int i=0;i<49;i++) fprintf(out,"%d%c",x[i],i==48?'\n':' '); solcnt++;}
void dfs(int cursum, uint64_t rem){
 nodes++; if(nodes%1000000==0) fprintf(stderr,"nodes %lld sols %lld\n",nodes,solcnt);
 int needed=22-cursum;
 if(needed<0) return;
 if(needed==0){for(int i=0;i<49;i++) if((rem>>i)&1) x[i]=0; save(); return;}
 int active[49],na=0;
 for(int v=0;v<49;v++) if((rem>>v)&1){ if(vcap(v)) active[na++]=v; }
 if(na<needed) return;
 if(na==needed){
  // forced select all active: verify joint clique feasibility
  bool ok=true;
  for(int a=0;a<na;a++){int v=active[a]; for(int cid:cl_by_v[v]){ if(cap[cid]<=0){ok=false;break;} } if(!ok)break;}
  if(!ok) return;
  // decrement all then test
  for(int a=0;a<na;a++){int v=active[a]; for(int cid:cl_by_v[v]) cap[cid]--;}
  for(int cid=0;cid<NC;cid++) if(cap[cid]<0){ok=false;break;}
  if(ok){
   for(int i=0;i<49;i++) x[i]=0;
   for(int a=0;a<na;a++) x[active[a]]=1;
   save();
  }
  for(int a=0;a<na;a++){int v=active[a]; for(int cid:cl_by_v[v]) cap[cid]++;}
  return;
 }
 // choose active vertex with max score (# tight cliques), then degree
 int best=-1,bs=-1;
 for(int a=0;a<na;a++){int v=active[a]; int sc=0; for(int cid:cl_by_v[v]){ if(cap[cid]==1) sc+=2; else sc+=1;} if(sc>bs){bs=sc;best=v;}}
 // branch include first
 x[best]=1; for(int cid:cl_by_v[best]) cap[cid]--; dfs(cursum+1, rem & ~(1ULL<<best)); for(int cid:cl_by_v[best]) cap[cid]++;
 x[best]=0; dfs(cursum, rem & ~(1ULL<<best));
}
int main(int argc,char**argv){
 FILE* f=fopen(argv[1],"r"); fscanf(f,"%d",&NC); for(int i=0;i<NC;i++){int s;fscanf(f,"%d",&s);for(int j=0;j<s;j++){int v;fscanf(f,"%d",&v);cl[i].push_back(v);}} fclose(f);
 for(int i=0;i<NC;i++){cap[i]=4; for(int v:cl[i]) cl_by_v[v].push_back(i);}
 out=fopen(argv[2],"w"); for(int i=0;i<49;i++) x[i]=0;
 double t0=(double)clock()/CLOCKS_PER_SEC; dfs(0,(1ULL<<49)-1); double dt=(double)clock()/CLOCKS_PER_SEC-t0;
 fclose(out); printf("solutions=%lld nodes=%lld time=%.3f\n",solcnt,nodes,dt); return 0;
}
