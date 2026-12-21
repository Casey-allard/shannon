#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
int NC; vector<int> cl[2000]; int caps[2000]; int cl_by_v[49][300]; int ncl_by_v[49];
int assignv[49], order_[49]; long long solcount=0, nodes=0; FILE* out; clock_t t0;
void save(){
  for(int i=0;i<49;i++) fprintf(out,"%d%c",assignv[i],i==48?'\n':' ');
  solcount++;
  if(solcount%1000==0){fflush(out); fprintf(stderr,"sol %lld nodes %lld t %.1f\n",solcount,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);}
}
void dfs(int k,int cursum){
  nodes++;
  if((nodes & 0xFFFFF)==0){fprintf(stderr,"nodes %lld sol %lld t %.1f\n",nodes,solcount,(double)(clock()-t0)/CLOCKS_PER_SEC);}
  int rem=49-k;
  if(cursum>22 || cursum+2*rem<22) return;
  if(k==49){ if(cursum==22) save(); return; }
  int v=order_[k];
  assignv[v]=0; dfs(k+1,cursum);
  for(int val=1;val<=2;val++){
    bool ok=true;
    for(int z=0;z<ncl_by_v[v];z++){int cid=cl_by_v[v][z]; if(caps[cid]<val){ok=false;break;}}
    if(!ok) continue;
    for(int z=0;z<ncl_by_v[v];z++) caps[cl_by_v[v][z]]-=val;
    assignv[v]=val; dfs(k+1,cursum+val);
    for(int z=0;z<ncl_by_v[v];z++) caps[cl_by_v[v][z]]+=val;
  }
  assignv[v]=0;
}
int main(int argc,char**argv){
  FILE* f=fopen(argv[1],"r"); fscanf(f,"%d",&NC);
  for(int i=0;i<NC;i++){int s;fscanf(f,"%d",&s); for(int j=0;j<s;j++){int v;fscanf(f,"%d",&v); cl[i].push_back(v);}}
  fclose(f);
  for(int i=0;i<NC;i++){caps[i]=4; for(int v:cl[i]) cl_by_v[v][ncl_by_v[v]++]=i;}
  vector<pair<int,int>> sc;
  for(int v=0;v<49;v++){int s=0; for(int z=0;z<ncl_by_v[v];z++){int cid=cl_by_v[v][z]; for(int u:cl[cid]) if(u==0){s++;break;}} sc.push_back({s,v});}
  sort(sc.begin(),sc.end(),[](const pair<int,int>&a,const pair<int,int>&b){return a.first>b.first||(a.first==b.first&&a.second<b.second);});
  int pos=0; order_[pos++]=0; for(auto&p:sc) if(p.second!=0) order_[pos++]=p.second;
  out=fopen(argv[2],"w");
  assignv[0]=1; for(int z=0;z<ncl_by_v[0];z++) caps[cl_by_v[0][z]]-=1;
  t0=clock(); dfs(1,1);
  fclose(out); fprintf(stderr,"DONE sol %lld nodes %lld t %.2f\n",solcount,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
