// CP/DFS exact enumerator (count only) for size-22 row-fibre patterns with
// m_x in {0,1,2}, m_0=1, sum m=22, sum_{v in C} m_v<=4 for all 1379 maximal cliques.
// Dynamic MRV over feasible max values, clique-capacity propagation.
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
int assignedv[NV];
int curval[NV];
long long solcount=0;
long long nodes=0;
clock_t t0;
bool stopfl=false;
void report(){
    double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(nodes%1000000==0){
        fprintf(stderr,"nodes=%lld sols=%lld time=%.1f\n",nodes,solcount,dt);
        fflush(stderr);
    }
}
void dfs(int sum){
    nodes++;
    report();
    if(sum>22) return;
    int maxv[NV];
    int unassigned=0;
    int ub=sum;
    for(int v=0;v<NV;v++){
        if(assignedv[v]) continue;
        unassigned++;
        int lim=2;
        for(size_t z=0;z<cl_by_v[v].size();z++){
            int cid=cl_by_v[v][z];
            if(caps[cid]<lim) lim=caps[cid];
            if(lim==0) break;
        }
        maxv[v]=lim;
        ub+=lim;
    }
    if(ub<22) return;
    if(unassigned==0){ if(sum==22) solcount++; return; }
    // if ub==22 every unassigned variable must take its maxv; test feasibility directly
    if(ub==22){
        // apply maxv all, check clique capacities; if valid count one leaf (all forced)
        // subtract maxv for all unassigned
        bool ok=true;
        for(int v=0;v<NV;v++) if(!assignedv[v]){
            int val=maxv[v];
            if(val>0){
                for(size_t z=0;z<cl_by_v[v].size();z++){
                    caps[cl_by_v[v][z]]-=val;
                    if(caps[cl_by_v[v][z]]<0) ok=false;
                }
            }
        }
        // restore every subtraction (do not break early)
        for(int v=0;v<NV;v++) if(!assignedv[v]){
            int val=maxv[v];
            if(val>0){
                for(size_t z=0;z<cl_by_v[v].size();z++) caps[cl_by_v[v][z]]+=val;
            }
        }
        if(ok){ solcount++; }
        return;
    }
    // choose unassigned variable with smallest maxv; tie-break: highest number of cliques
    int best=-1; int bs=100; int bdeg=-1;
    for(int v=0;v<NV;v++) if(!assignedv[v]){
        int lim=maxv[v];
        int deg=(int)cl_by_v[v].size();
        if(lim<bs || (lim==bs && deg>bdeg)){ bs=lim; best=v; bdeg=deg; if(lim==0) break; }
    }
    if(bs==0){
        assignedv[best]=1; curval[best]=0;
        dfs(sum);
        assignedv[best]=0;
        return;
    }
    assignedv[best]=1;
    // try high values first to reach sum22 quickly
    for(int val=bs; val>=0; val--){
        if(val>0){
            bool ok=true;
            for(size_t z=0;z<cl_by_v[best].size();z++) if(caps[cl_by_v[best][z]]<val){ok=false;break;}
            if(!ok) continue;
            for(size_t z=0;z<cl_by_v[best].size();z++) caps[cl_by_v[best][z]]-=val;
            curval[best]=val;
            dfs(sum+val);
            for(size_t z=0;z<cl_by_v[best].size();z++) caps[cl_by_v[best][z]]+=val;
        } else {
            curval[best]=0;
            dfs(sum);
        }
    }
    assignedv[best]=0;
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: %s cliques.txt\n",argv[0]);return 1;}
    FILE* f=fopen(argv[1],"r"); if(!f){perror("cl");return 1;}
    if(fscanf(f,"%d",&NC)!=1) return 1;
    for(int i=0;i<NC;i++){int s; if(fscanf(f,"%d",&s)!=1)return 1; for(int j=0;j<s;j++){int v; if(fscanf(f,"%d",&v)!=1)return 1; cl[i].push_back(v);} }
    fclose(f);
    for(int i=0;i<NC;i++){caps[i]=4; for(int v:cl[i]) cl_by_v[v].push_back(i);}
    assignedv[0]=1; curval[0]=1;
    for(int cid:cl_by_v[0]) caps[cid]-=1;
    t0=clock();
    dfs(1);
    double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
    printf("solutions=%lld nodes=%lld time=%.3f\n",solcount,nodes,dt);
    return 0;
}
