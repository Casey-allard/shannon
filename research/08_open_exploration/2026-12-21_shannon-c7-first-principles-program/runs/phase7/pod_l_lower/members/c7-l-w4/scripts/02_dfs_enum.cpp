// Independent exhaustive DFS enumerator of integer row-fibre patterns
// m in {0,1,2}^49, m0=1, sum m=22, sum_{v in C} m_v<=4 for all 1379 maximal cliques C.
// Writes each solution as 49 space-separated digits to the output file.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
static const int NV=49;
int NC;
vector<int> cl[2000];
vector<int> cl_by_v[NV];
int caps[2000];
int assignv[NV];
int order_[NV];
long long solcount=0;
FILE *out;
long double nodes=0;
// forward pruning: current sum + max possible from remaining using min residual capacity
// computed by scanning remaining variables and their clique caps (capped at 2).
void dfs(int k, int cursum){
    nodes++;
    int rem=NV-k;
    if(cursum>22) return;
    if(cursum+2*rem<22) return;
    if(k==NV){ if(cursum==22){ for(int i=0;i<NV;i++) fprintf(out,"%d%c",assignv[i],i==NV-1?'\n':' '); solcount++; fflush(out); } return; }
    // upper bound: sum over remaining vars of min(2,min cap among cliques containing v)
    int ub=cursum;
    for(int kk=k; kk<NV; kk++){
        int v=order_[kk]; int lim=2;
        for(size_t z=0; z<cl_by_v[v].size(); z++){ int cid=cl_by_v[v][z]; if(caps[cid]<lim) lim=caps[cid]; if(lim==0) break; }
        ub+=lim;
    }
    if(ub<22) return;
    int v=order_[k];
    // value 0
    assignv[v]=0; dfs(k+1,cursum);
    for(int val=1; val<=2; val++){
        bool ok=true;
        for(size_t z=0; z<cl_by_v[v].size(); z++) if(caps[cl_by_v[v][z]]<val){ok=false;break;}
        if(!ok) continue;
        for(size_t z=0; z<cl_by_v[v].size(); z++) caps[cl_by_v[v][z]]-=val;
        assignv[v]=val; dfs(k+1,cursum+val);
        for(size_t z=0; z<cl_by_v[v].size(); z++) caps[cl_by_v[v][z]]+=val;
    }
    assignv[v]=0;
}
int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage: %s cliques.txt out.txt\n",argv[0]);return 1;}
    FILE* f=fopen(argv[1],"r"); if(!f){perror("cl");return 1;}
    if(fscanf(f,"%d",&NC)!=1) return 1;
    for(int i=0;i<NC;i++){int s; if(fscanf(f,"%d",&s)!=1)return 1; for(int j=0;j<s;j++){int v; if(fscanf(f,"%d",&v)!=1)return 1; cl[i].push_back(v);} }
    fclose(f);
    for(int i=0;i<NC;i++){caps[i]=4; for(int v:cl[i]) cl_by_v[v].push_back(i);}
    out=fopen(argv[2],"w");
    // order: 0 first, then descending number of cliques also containing 0, then index
    vector<pair<int,int>> sc;
    for(int v=0;v<NV;v++){
        int s=0;
        for(int cid:cl_by_v[v]){
            for(int u:cl[cid]) if(u==0){s++;break;}
        }
        sc.push_back({s,v});
    }
    sort(sc.begin(),sc.end(),[](const pair<int,int>&a,const pair<int,int>&b){
        if(a.first!=b.first) return a.first>b.first; return a.second<b.second;
    });
    int pos=0; order_[pos++]=0;
    for(auto &p:sc) if(p.second!=0) order_[pos++]=p.second;
    assignv[0]=1;
    for(int cid:cl_by_v[0]) caps[cid]-=1;
    clock_t t0=clock();
    dfs(1,1);
    double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fclose(out);
    fprintf(stderr,"solutions=%lld nodes=%Lf time=%.2f\n",solcount,nodes,dt);
    printf("solutions=%lld nodes=%Lf time=%.2f\n",solcount,nodes,dt);
    return 0;
}
