// Fast bitset ILS for maximum independent set in G' (induced conflict graph of Q_H^2
// on 1672 non-neighbours of 0).  Finds independent sets in G'; total alpha(Q^2) = size+1.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
#include <cstdlib>
using namespace std;
static const int MAXN=1800, MAXW=(MAXN+63)/64;
int N,NW;
static uint64_t conf[MAXN][MAXW];
static uint64_t closed_[MAXN][MAXW];
static uint64_t ALL[MAXW];
static inline int popcnt(const uint64_t* a){int s=0;for(int w=0;w<NW;w++)s+=__builtin_popcountll(a[w]);return s;}
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xorshift(){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rnd(int n){return (int)(xorshift()%(uint64_t)n);}
int main(int argc,char**argv){
    if(argc<4){fprintf(stderr,"usage: %s <conflict_edges.txt> <seed.txt> <seconds> [outfile]\n",argv[0]);return 1;}
    double TL=atof(argv[3]);
    if(getenv("ILS_SEED")) rngstate=strtoull(getenv("ILS_SEED"),nullptr,10);
    FILE* f=fopen(argv[1],"r"); if(!f){perror("edges");return 1;}
    vector<pair<int,int>> edges; int a,b,maxv=-1;
    while(fscanf(f,"%d %d",&a,&b)==2){edges.push_back({a,b}); maxv=max(maxv,max(a,b));}
    fclose(f); N=maxv+1; NW=(N+63)/64;
    for(int i=0;i<N;i++){for(int w=0;w<NW;w++){conf[i][w]=0;}}
    for(auto&e:edges){int u=e.first,v=e.second;conf[u][v>>6]|=1ULL<<(v&63);conf[v][u>>6]|=1ULL<<(u&63);}
    for(int i=0;i<N;i++){for(int w=0;w<NW;w++) closed_[i][w]=conf[i][w]; closed_[i][i>>6]|=1ULL<<(i&63);}
    for(int w=0;w<NW;w++) ALL[w]=~0ULL; if(N%64) ALL[NW-1]&=(1ULL<<(N%64))-1;
    vector<int> seed;
    FILE* g=fopen(argv[2],"r"); int k; if(g){ if(fscanf(g,"%d",&k)==1) for(int i=0;i<k;i++){int x;if(fscanf(g,"%d",&x)==1)seed.push_back(x);} fclose(g);}
    vector<int> S=seed, best=seed;
    auto allowed_of=[&](const vector<int>& T, uint64_t* allow){
        for(int w=0;w<NW;w++) allow[w]=ALL[w];
        for(int v:T) for(int w=0;w<NW;w++) allow[w]&=~closed_[v][w];
    };
    auto is_indep=[&](const vector<int>& T){
        for(int i=0;i<(int)T.size();i++) for(int j=i+1;j<(int)T.size();j++){
            int u=T[i],v=T[j]; if((conf[u][v>>6]>>(v&63))&1ULL) return false;
        } return true;
    };
    fprintf(stderr,"N=%d NW=%d seed=%zu valid=%d TL=%.1f\n",N,NW,seed.size(),(int)is_indep(seed),TL);
    clock_t t0=clock(); long long it=0;
    uint64_t allow[MAXW];
    int cand[128];
    while(true){
        double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if((it&1023)==0 && dt>TL)break;
        it++;
        int kk=1+ (int)(xorshift()%8);
        if((int)S.size()<=kk) continue;
        vector<int> T=S;
        for(int r=0;r<kk;r++){int idx=rnd((int)T.size()); T[idx]=T.back(); T.pop_back();}
        allowed_of(T,allow);
        while(true){
            int cnt=popcnt(allow); if(cnt==0)break;
            int nc=0;
            if(cnt<=96){
                for(int w=0;w<NW && nc<120;w++){uint64_t x=allow[w];while(x&&nc<120){int b=__builtin_ctzll(x);cand[nc++]=w*64+b;x&=x-1;}}
            } else {
                for(int t=0;t<48;t++){
                    // pick random set bit by rejection
                    for(int tries=0;tries<100;tries++){
                        int w=(int)(xorshift()%NW); uint64_t x=allow[w]; if(!x) continue;
                        int b=__builtin_ctzll(xorshift()% (x? x:1)) ; // not uniform; fix below
                        // choose random bit among set bits of x
                        int pc=__builtin_popcountll(x); int rr=(int)(xorshift()%(uint64_t)pc); int bb=-1;
                        for(int q=0;q<rr;q++) x&=x-1; bb=__builtin_ctzll(x);
                        cand[nc++]=w*64+bb; break;
                    }
                }
            }
            if(nc==0)break;
            int v;
            if((xorshift()%7)==0) v=cand[rnd(nc)];
            else {
                int bestv=cand[0]; int bestscore=1000000;
                for(int z=0;z<nc;z++){
                    int x=cand[z]; int sc=0;
                    for(int w=0;w<NW;w++) sc+=__builtin_popcountll(allow[w]&conf[x][w]);
                    // small random tiebreak
                    sc=sc*16 + (int)(xorshift()&15);
                    if(sc<bestscore){bestscore=sc;bestv=x;}
                }
                v=bestv;
            }
            T.push_back(v);
            for(int w=0;w<NW;w++) allow[w]&=~closed_[v][w];
        }
        int delta=(int)T.size()-(int)S.size();
        bool accept = delta>=0 || ((xorshift()%100)< (delta==-1?18:4));
        if(accept) S.swap(T);
        if((int)S.size()>(int)best.size()){
            if(is_indep(S)){
                best=S;
                fprintf(stderr,"[%.2fs] ILS best G' size=%d (total=%d) it=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,(int)best.size(),(int)best.size()+1,it);
            }
        }
    }
    printf("{\"N\":%d,\"best_Gprime\":%d,\"best_total_Q2\":%d,\"iters\":%lld,\"time\":%.2f,\"verified\":%s,\"set_Gprime\":[",N,(int)best.size(),(int)best.size()+1,it,(double)(clock()-t0)/CLOCKS_PER_SEC, is_indep(best)?"true":"false");
    for(size_t i=0;i<best.size();i++){if(i)printf(",");printf("%d",best[i]);}
    printf("]}\n");
    if(argc>=5){FILE* o=fopen(argv[4],"w"); if(o){for(int v:best)fprintf(o,"%d\n",v); fclose(o);}}
    return 0;
}
