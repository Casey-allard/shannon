// Enumerate all 23-subsets of 49 vertices that contain no 5-clique of Q (equivalently
// intersect every maximal clique of Q in <=4).  DFS with incremental forbidden set.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
int M; vector<uint64_t> cl; vector<int> cl_by_v[49];
uint64_t forbiddenMask; long long solcount=0; int best=0;
vector<uint64_t> sols; // cap
double t0;
void dfs(int i, uint64_t selected, uint64_t forbidden, int cnt){
    if(cnt>23) return;
    if(cnt==23){ if(i<=49){} solcount++; if(sols.size()<200000) sols.push_back(selected); return; }
    if(i==49) return;
    // upper bound: remaining unprocessed not forbidden
    uint64_t remmask = (~0ULL) & ((1ULL<<49)-1) & ~((1ULL<<i)-1);
    uint64_t avail = remmask & ~forbidden;
    if(cnt + __builtin_popcountll(avail) < 23) return;
    // branch exclude i
    dfs(i+1, selected, forbidden & ~(1ULL<<i), cnt); // forbidden bit i irrelevant after passing
    // branch include i if not forbidden
    if(!((forbidden>>i)&1)){
        uint64_t ns=selected|(1ULL<<i);
        uint64_t nf=forbidden & ~(1ULL<<i);
        bool ok=true;
        for(int id: cl_by_v[i]){
            uint64_t cm=cl[id];
            int c=__builtin_popcountll(cm&ns);
            if(c==5){ ok=false; break; }
            if(c==4){
                uint64_t miss = cm & ~ns & ~(1ULL<<i);
                if(miss) nf |= miss;
            }
        }
        if(ok) dfs(i+1, ns, nf, cnt+1);
    }
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: %s cliques.bin [out.txt]\n",argv[0]);return 1;}
    FILE* f=fopen(argv[1],"rb"); if(!f){perror("cliques");return 1;}
    uint64_t x; while(fread(&x,8,1,f)==1) cl.push_back(x); fclose(f);
    M=cl.size();
    for(int id=0;id<M;id++){uint64_t cm=cl[id]; for(int v=0;v<49;v++) if((cm>>v)&1) cl_by_v[v].push_back(id);}
    t0=(double)clock()/CLOCKS_PER_SEC;
    dfs(0,0,0,0);
    double dt=(double)clock()/CLOCKS_PER_SEC-t0;
    printf("solutions=%lld time=%.2f stored=%zu\n",solcount,dt,sols.size());
    if(argc>=3){FILE* o=fopen(argv[2],"w"); for(uint64_t s:sols) fprintf(o,"%llu\n",(unsigned long long)s); fclose(o);}
    return 0;
}
