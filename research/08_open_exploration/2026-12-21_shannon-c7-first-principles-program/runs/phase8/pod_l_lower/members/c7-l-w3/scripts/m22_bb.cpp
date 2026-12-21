// Exact B&B enumeration of all m in {0,1,2}^49, sum=22, clique constraints sum_{v in C} m_v<=4.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
#include <cstring>
using namespace std;
int NV=49, NC; vector<int> cl[2000]; vector<int> cl_by_v[49];
int cap[2000]; int assignv[49]; int fixedv[49];
long long solcount=0, nodes=0, pruned=0;
FILE* out;
vector<int> best_order;
inline int vcap(int v){
    int c=2;
    for(int cid: cl_by_v[v]) if(cap[cid]<c) c=cap[cid];
    return c;
}
void save(){
    for(int i=0;i<49;i++) fprintf(out,"%d%c",assignv[i],i==48?'\n':' ');
    solcount++;
    if(solcount%5000==0){fflush(out); fprintf(stderr,"sol %lld nodes %lld\n",solcount,nodes);}
}
// remaining mask as uint64 bits of unassigned vertices; we use global fixedv and cursum
long long target=22;
void dfs(int cursum, uint64_t rem){
    nodes++;
    if(cursum>target){pruned++;return;}
    if(cursum==target){
        int nrem=__builtin_popcountll(rem);
        // set remaining zeros temporarily (they already 0? ensure assignv for rem =0)
        for(int i=0;i<49;i++) if(fixedv[i]==0) assignv[i]=0;
        save();
        return;
    }
    int needed=(int)target-cursum;
    // compute caps for remaining and forced zeros, total upper
    int ub=0; vector<int> act; act.reserve(49);
    for(int v=0; v<49; ++v) if((rem>>v)&1){
        int c=vcap(v);
        if(c<=0){ continue; } // forced 0 effectively
        ub+=c; act.push_back(v);
    }
    if(ub<needed){pruned++;return;}
    // if no active vars
    if(act.empty()){ if(needed==0) save(); return; }
    // (forced-exact block omitted; B&B below)
    // Instead handle ub==needed via simple recursive forcing? To avoid code complexity, fall through to branching with best var; but can branch cap values and ub pruning catches.
    // choose variable with smallest cap among active (MRV); tie break by most cliques / index
    int best=-1, bc=100, bscore=-1;
    for(int v: act){
        int c=vcap(v);
        int score=cl_by_v[v].size();
        if(c<bc || (c==bc && score>bscore)){bc=c;bscore=score;best=v;}
    }
    // branch values 0..bc
    for(int val=0; val<=bc; ++val){
        if(val>0){
            for(int cid: cl_by_v[best]) cap[cid]-=val;
        }
        assignv[best]=val; fixedv[best]=1;
        uint64_t nrem=rem & ~(1ULL<<best);
        dfs(cursum+val,nrem);
        fixedv[best]=0;
        if(val>0){
            for(int cid: cl_by_v[best]) cap[cid]+=val;
        }
    }
    assignv[best]=0;
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: %s cliques.txt [out.txt]\n",argv[0]);return 1;}
    FILE* f=fopen(argv[1],"r"); if(!f){perror("cl");return 1;}
    fscanf(f,"%d",&NC);
    for(int i=0;i<NC;i++){int s;fscanf(f,"%d",&s); for(int j=0;j<s;j++){int v;fscanf(f,"%d",&v); cl[i].push_back(v);} }
    fclose(f);
    for(int i=0;i<NC;i++){cap[i]=4; for(int v:cl[i]) cl_by_v[v].push_back(i);}
    out=fopen(argc>=3?argv[2]:"/tmp/m22sol.txt","w");
    for(int i=0;i<49;i++){assignv[i]=0;fixedv[i]=0;}
    // simple initial forced zeros? none
    uint64_t rem=(1ULL<<49)-1;
    double t0=(double)clock()/CLOCKS_PER_SEC;
    dfs(0,rem);
    double dt=(double)clock()/CLOCKS_PER_SEC-t0;
    fclose(out);
    printf("solutions=%lld nodes=%lld pruned=%lld time=%.3f\n",solcount,nodes,pruned,dt);
    return 0;
}
