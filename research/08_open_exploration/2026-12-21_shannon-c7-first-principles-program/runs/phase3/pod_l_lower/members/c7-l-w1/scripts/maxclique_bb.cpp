// Exact maximum clique branch-and-bound (BBMC-style bitset colouring) for H = complement(G').
// Reads H edge list (i j per line, 0-based), optional seed file, degree reorders,
// runs exact search with node/time limit.  Prints best clique and stats.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <numeric>
#include <utility>
using namespace std;
static const int MAXN=1800, MAXW=(MAXN+63)/64;
int N, NW;
static uint64_t adj[MAXN][MAXW];
static int bestSize;
static int bestSet[MAXN];
static int curSet[MAXN];
long long nodes=0;
double t0;
double TLIMIT=300.0;
bool aborted=false;

static inline bool anybit(const uint64_t* x){for(int w=0;w<NW;w++) if(x[w]) return true; return false;}
static inline int firstbit(const uint64_t* x){for(int w=0;w<NW;w++) if(x[w]) return __builtin_ctzll(x[w])+64*w; return -1;}

int colorSort(const uint64_t* P, int* order, int* bounds){
    uint64_t Q[MAXW], R[MAXW];
    for(int w=0;w<NW;w++) Q[w]=P[w];
    int m=0, color=0;
    while(anybit(Q)){
        color++;
        for(int w=0;w<NW;w++) R[w]=Q[w];
        while(true){
            int v=firstbit(R);
            if(v<0) break;
            order[m]=v; bounds[m]=color; m++;
            for(int w=0;w<NW;w++) R[w] &= ~adj[v][w];
            R[v>>6] &= ~(1ULL<<(v&63));
            Q[v>>6] &= ~(1ULL<<(v&63));
        }
    }
    return m;
}

void expand(uint64_t* P, int sz){
    nodes++;
    if((nodes & 0xFFFFF)==0){
        double dt=(double)clock()/CLOCKS_PER_SEC;
        if(dt>TLIMIT){ aborted=true; return; }
    }
    if(aborted) return;
    int order[MAXN], bounds[MAXN];
    int m=colorSort(P, order, bounds);
    for(int i=m-1;i>=0;i--){
        if(sz+bounds[i]<=bestSize) return;
        int v=order[i];
        uint64_t newP[MAXW];
        for(int w=0;w<NW;w++) newP[w]=P[w]&adj[v][w];
        curSet[sz]=v;
        if(anybit(newP)){
            expand(newP, sz+1);
            if(aborted) return;
        } else {
            if(sz+1>bestSize){
                bestSize=sz+1;
                for(int k=0;k<=sz;k++) bestSet[k]=curSet[k];
                fprintf(stderr,"[%.2fs] best clique H=%d (total independent Q2=%d) nodes=%lld\n",(double)clock()/CLOCKS_PER_SEC,bestSize,bestSize+1,nodes);
            }
        }
        P[v>>6] &= ~(1ULL<<(v&63));
    }
}

int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage: %s <edges_complement.txt> <seed_clique.txt> [tlimit_sec]\n",argv[0]);return 1;}
    if(argc>=4) TLIMIT=atof(argv[3]);
    FILE* f=fopen(argv[1],"r");
    if(!f){perror("edges");return 1;}
    // first pass to count/collect edges
    vector<pair<int,int>> edges;
    int a,b; int maxv=-1;
    while(fscanf(f,"%d %d",&a,&b)==2){ edges.push_back({a,b}); maxv=max(maxv,max(a,b)); }
    fclose(f);
    N=maxv+1; NW=(N+63)/64;
    vector<int> deg(N,0);
    for(auto &e:edges){deg[e.first]++;deg[e.second]++;}
    vector<int> ord(N); iota(ord.begin(),ord.end(),0);
    sort(ord.begin(),ord.end(),[&](int x,int y){return deg[x]>deg[y];});
    vector<int> pos(N); for(int i=0;i<N;i++) pos[ord[i]]=i;
    for(int i=0;i<N;i++) for(int w=0;w<NW;w++) adj[i][w]=0;
    for(auto &e:edges){int u=pos[e.first],v=pos[e.second]; adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);}
    // seed
    bestSize=0;
    FILE* g=fopen(argv[2],"r");
    if(g){
        int k; if(fscanf(g,"%d",&k)==1){
            vector<int> seed;
            for(int i=0;i<k;i++){int x; if(fscanf(g,"%d",&x)==1) seed.push_back(pos[x]);}
            bool ok=true; for(int i=0;i<(int)seed.size()&&ok;i++) for(int j=i+1;j<(int)seed.size();j++) if(!((adj[seed[i]][seed[j]>>6]>>(seed[j]&63))&1ULL)){ok=false;break;}
            if(ok && k>bestSize){bestSize=k;for(int i=0;i<k;i++)bestSet[i]=seed[i];}
            fprintf(stderr,"seed clique size %d valid=%d\n",k,(int)ok);
        }
        fclose(g);
    }
    fprintf(stderr,"N=%d NW=%d edges=%zu bestSeed=%d tlimit=%.0fs\n",N,NW,edges.size(),bestSize,TLIMIT);
    uint64_t P[MAXW]; for(int w=0;w<NW;w++) P[w]=~0ULL;
    if(N%64) P[NW-1] &= (1ULL<<(N%64))-1;
    t0=(double)clock()/CLOCKS_PER_SEC;
    expand(P,0);
    double dt=(double)clock()/CLOCKS_PER_SEC - t0;
    printf("{\"N\":%d,\"best_clique_H\":%d,\"best_total_Q2\":%d,\"aborted\":%s,\"nodes\":%lld,\"time\":%.2f,\"best_set_H\":[",N,bestSize,bestSize+1,aborted?"true":"false",nodes,dt);
    for(int i=0;i<bestSize;i++){ if(i)printf(","); printf("%d",bestSet[i]); }
    printf("]}\n");
    // also write set in original old indices? caller maps via pos=ord
    FILE* out=fopen("outputs/q2_bb_best_reordered.txt","w");
    if(out){for(int i=0;i<bestSize;i++) fprintf(out,"%d\n",bestSet[i]); fclose(out);}
    return 0;
}
