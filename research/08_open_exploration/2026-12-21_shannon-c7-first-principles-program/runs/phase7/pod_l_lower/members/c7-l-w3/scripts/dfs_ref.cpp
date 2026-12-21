// Enumerate all ternary m in {0,1,2}^49 with m0=1, sum=22, sum_{v in C}m_v<=4 for all maximal cliques C.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
int NV=49, NC; vector<int> cl[2000]; vector<int> cl_by_v[49];
int caps[2000]; int assignv[49]; long long solcount=0; long long nodes=0; vector<int> order; int pos_of[49];
FILE* out;
int maxv;
void save(){
    for(int i=0;i<49;i++) fprintf(out,"%d%c",assignv[i],i==48?'\n':' ');
    solcount++;
    if(solcount%1000==0){fflush(out); fprintf(stderr,"sol %lld\n",solcount);}
}
void dfs(int k, int cursum){
    nodes++;
    if(cursum>22) return;
    int rem=NV-k;
    if(cursum+2*rem<22) return;
    if(k==NV){ if(cursum==22) save(); return; }
    int v=order[k];
    // compute upper bound for remaining including v by min caps
    int ub=cursum;
    for(int kk=k;kk<NV;kk++){
        int u=order[kk]; int lim=2;
        for(int cid: cl_by_v[u]) if(caps[cid]<lim) lim=caps[cid];
        ub+=lim;
    }
    if(ub<22) return;
    for(int val=0; val<=2; val++){
        if(val==0){
            assignv[v]=0; dfs(k+1,cursum);
        } else {
            bool ok=true;
            for(int cid: cl_by_v[v]){ if(caps[cid]<val){ok=false;break;} }
            if(!ok) continue;
            for(int cid: cl_by_v[v]) caps[cid]-=val;
            assignv[v]=val; dfs(k+1,cursum+val);
            for(int cid: cl_by_v[v]) caps[cid]+=val;
        }
    }
    assignv[v]=0;
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: %s cliques.txt [out.txt]\n",argv[0]);return 1;}
    FILE* f=fopen(argv[1],"r"); if(!f){perror("cl");return 1;}
    fscanf(f,"%d",&NC);
    for(int i=0;i<NC;i++){int s;fscanf(f,"%d",&s); for(int j=0;j<s;j++){int v;fscanf(f,"%d",&v); cl[i].push_back(v);} }
    fclose(f);
    for(int i=0;i<NC;i++){caps[i]=4; for(int v:cl[i]) cl_by_v[v].push_back(i);}
    out=fopen(argc>=3?argv[2]:"/tmp/m22sol.txt","w");
    // order: 0 first, then score (#cliques containing v and 0) desc, then index
    vector<pair<int,int>> sc;
    for(int v=0;v<49;v++){
        int s=0; for(int cid: cl_by_v[v]){ for(int u:cl[cid]) if(u==0){s++;break;} }
        sc.push_back({s,v});
    }
    sort(sc.begin(),sc.end(),[](auto&a,auto&b){return a.first>b.first||(a.first==b.first&&a.second<b.second);});
    order.push_back(0);
    for(auto p:sc) if(p.second!=0) order.push_back(p.second);
    assignv[0]=1; for(int cid: cl_by_v[0]) caps[cid]-=1;
    double t0=(double)clock()/CLOCKS_PER_SEC;
    dfs(1,1);
    double dt=(double)clock()/CLOCKS_PER_SEC-t0;
    fclose(out);
    printf("solutions=%lld nodes=%lld time=%.2f\n",solcount,nodes,dt);
    return 0;
}
