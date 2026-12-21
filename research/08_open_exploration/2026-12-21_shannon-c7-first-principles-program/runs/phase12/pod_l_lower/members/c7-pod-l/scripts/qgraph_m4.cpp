// m=4 independent-line quotients: construct Q_H on Z7^3 and run greedy/ILS lower bounds + exact max clique (Tomita) in complement.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <chrono>
#include <set>
#include <functional>
using namespace std;
const int N=343; const int W=6;
struct BS { uint64_t w[W]; };
inline void clear(BS&a){for(int i=0;i<W;i++)a.w[i]=0;} inline bool empty(const BS&a){for(int i=0;i<W;i++)if(a.w[i])return false;return true;}
inline void setbit(BS&a,int i){a.w[i>>6]|=1ULL<<(i&63);} inline void clrbit(BS&a,int i){a.w[i>>6]&=~(1ULL<<(i&63));}
inline int pop(const BS&a){int s=0;for(int i=0;i<W;i++)s+=__builtin_popcountll(a.w[i]);return s;}
inline BS andb(const BS&a,const BS&b){BS c;for(int i=0;i<W;i++)c.w[i]=a.w[i]&b.w[i];return c;}
inline BS orb(const BS&a,const BS&b){BS c;for(int i=0;i<W;i++)c.w[i]=a.w[i]|b.w[i];return c;}
inline BS andnotb(const BS&a,const BS&b){BS c;for(int i=0;i<W;i++)c.w[i]=a.w[i]&~b.w[i];return c;}
int firstbit(const BS&a){for(int i=0;i<W;i++)if(a.w[i])return i*64+__builtin_ctzll(a.w[i]);return -1;}
BS fullset; BS Nw[N]; // complement (non-neighbour-or-self? for clique candidates we want allowed partners)
vector<array<int,4>> reps={{0,0,1,2},{0,1,1,2},{0,1,1,3},{0,1,2,3},{1,1,1,2},{1,1,1,3},{1,1,2,2},{1,1,2,3}};
int main(int argc,char**argv){
    unsigned seed=argc>1?atoi(argv[1]):1; double hsecs=argc>2?atof(argv[2]):10.0; double bsecs=argc>3?atof(argv[3]):30.0;
    int only=argc>4?atoi(argv[4]):-1;
    vector<array<int,4>> D;
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++)for(int d=-1;d<=1;d++){if(!a&&!b&&!c&&!d)continue;D.push_back({(a+7)%7,(b+7)%7,(c+7)%7,(d+7)%7});}
    clear(fullset); for(int i=0;i<N;i++)setbit(fullset,i);
    for(int ri=0;ri<(int)reps.size();ri++){
        if(only>=0 && ri!=only)continue;
        auto h=reps[ri]; int k=-1; for(int j=0;j<4;j++)if(h[j]){k=j;break;} int inv=1; for(inv=1;inv<7;inv++)if(h[k]*inv%7==1)break; vector<int> idx;for(int j=0;j<4;j++)if(j!=k)idx.push_back(j);
        auto toq=[&](array<int,4> x){int xk=x[k]; array<int,3>q; for(int j=0;j<3;j++){int ii=idx[j]; q[j]=((x[ii]-xk*inv%7*h[ii])%7+7)%7;} return q;};
        set<array<int,3>> S;
        for(auto &d:D){auto q=toq(d); if(!(q[0]==0&&q[1]==0&&q[2]==0))S.insert(q);}
        // adjacency G: difference in S
        vector<array<int,3>> verts; for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int c=0;c<7;c++)verts.push_back({a,b,c});
        for(int i=0;i<N;i++){clear(Nw[i]); setbit(Nw[i],i);}
        // for each vertex i, non-neighbors (including self) in complement adjacency for max-clique-on-complement: allowed set Nbar[i]= {j: j==i or j not adj in G}
        for(int i=0;i<N;i++){
            for(int j=0;j<N;j++) if(j!=i){
                int da=(verts[j][0]-verts[i][0]+7)%7, db=(verts[j][1]-verts[i][1]+7)%7, dc=(verts[j][2]-verts[i][2]+7)%7;
                if(!S.count({da,db,dc})) setbit(Nw[i],j);
            }
        }
        int deg=pop(Nw[0])-1;
        printf("GRAPH %d rep %d %d %d %d degreeG %d edgesG %d\n",ri,h[0],h[1],h[2],h[3],N-1-deg,(N-1-deg)*N/2); fflush(stdout);
        mt19937_64 rng(seed);
        // randomized greedy clique in complement = independent in G
        int best=0; vector<int> bestset;
        auto t0=chrono::steady_clock::now();
        while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<hsecs){
            BS cand=fullset; vector<int> cur;
            while(!empty(cand)){
                // choose random set bit
                int bits=pop(cand); int r=rng()%bits; int v=-1; for(int wi=0;wi<W;wi++){int c=__builtin_popcountll(cand.w[wi]); if(r<c){int x=cand.w[wi]; while(r--){x&=x-1;} v=wi*64+__builtin_ctzll(x); break;} r-=c;}
                cur.push_back(v); cand=andb(cand,Nw[v]); clrbit(cand,v);
            }
            if((int)cur.size()>best){best=cur.size(); bestset=cur;}
            // greedy variants with random ordering + local additions
        }
        // local search improvement: try add missing, swap
        bool imp=true;
        while(imp){imp=false; for(int v=0;v<N;v++){bool in=false;for(int u:bestset)if(u==v){in=true;break;} if(in)continue; bool ok=true; for(int u:bestset)if(!((Nw[v].w[u>>6]>>(u&63))&1ULL)){ok=false;break;} if(ok){bestset.push_back(v);best++;imp=true;}}
            if(imp)continue;
            // try (1,1) swaps to allow additions
        }
        printf("HEUR best %d set",best); for(int v:bestset)printf(" %d",v); printf("\n"); fflush(stdout);
        // exact max clique in complement (branch and bound with greedy color bound)
        // implement recursive with vector of vertices and sequential colors
        long long nodes=0; bool timeout=false; auto tb=chrono::steady_clock::now();
        // We'll implement standard MCQ using bitsets:
        struct Frame{BS P; int depth;}; vector<int> cur; cur.reserve(30);
        function<void(BS,int)> expand = [&](BS P,int depth){
            nodes++;
            if(timeout) return;
            if((nodes&0x3FFF)==0){ if(chrono::duration<double>(chrono::steady_clock::now()-tb).count()>bsecs){timeout=true;return;} }
            if(empty(P)){ if((int)cur.size()>best){best=cur.size();bestset=cur;} return; }
            // greedy coloring of P (color classes are independent in complement): order by color classes; bound=color number
            vector<int> order; vector<int> bounds; BS Q=P; int color=0;
            while(!empty(Q)){
                color++; BS R=Q;
                while(!empty(R)){
                    int v=firstbit(R); clrbit(R,v); clrbit(Q,v);
                    order.push_back(v); bounds.push_back(color);
                    R=andb(R,Nw[v]); // remove neighbors of v in complement so same color is nonadjacent in complement (clique in G)
                }
            }
            for(int i=(int)order.size()-1;i>=0;i--){
                int v=order[i];
                if(depth+bounds[i]<=best) return;
                cur.push_back(v);
                expand(andb(P,Nw[v]),depth+1);
                cur.pop_back();
                if(timeout) return;
                clrbit(P,v);
            }
        };
        expand(fullset,0);
        double sec=chrono::duration<double>(chrono::steady_clock::now()-tb).count();
        printf("EXACT %s alpha %d nodes %lld time %.1f set",timeout?"TIMEOUT":"DONE",best,nodes,sec); for(int v:bestset)printf(" %d",v); printf("\n"); fflush(stdout);
    }
}
