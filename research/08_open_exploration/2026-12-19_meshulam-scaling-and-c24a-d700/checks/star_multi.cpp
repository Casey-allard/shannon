#include <bits/stdc++.h>
using namespace std;
static const int MAXN=343, MAXW=6, INF=1000;
struct State { array<uint64_t,MAXW> a{}; bool operator==(State const&o) const { return a==o.a; } };
struct Hash { size_t operator()(State const&s) const { uint64_t h=0x9e3779b97f4a7c15ULL; for(int i=0;i<MAXW;i++){ uint64_t x=s.a[i]; x += 0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; x^=x>>31; h^=x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);} return (size_t)h; } };
static int N,NW; static uint64_t ADJ[MAXN][MAXW];
static unordered_map<State,int,Hash> memo; static long long calls=0;
static inline bool has(const State&s,int u){ return (s.a[u>>6]>>(u&63))&1ULL; }
static inline int popc(const State&s){ int z=0; for(int i=0;i<NW;i++) z+=__builtin_popcountll(s.a[i]); return z; }
static inline bool nonzero(const State&s){ for(int i=0;i<NW;i++) if(s.a[i]) return true; return false; }
static inline State bor(State x,const State&y){ for(int i=0;i<NW;i++) x.a[i]|=y.a[i]; return x; }
static inline State band(State x,const State&y){ for(int i=0;i<NW;i++) x.a[i]&=y.a[i]; return x; }
static inline State bnot(State x){ for(int i=0;i<NW;i++) x.a[i]=~x.a[i]; return x; }
static inline void setbit(State &s,int u){ s.a[u>>6]|=1ULL<<(u&63); }
static inline void clearbit(State &s,int u){ s.a[u>>6]&=~(1ULL<<(u&63)); }

static State neigh(int u,const State&alive){ State z{}; for(int w=0;w<NW;w++) z.a[w]=ADJ[u][w]&alive.a[w]; return z; }
static vector<int> bits(const State&s){ vector<int> v; for(int w=0;w<NW;w++){ uint64_t x=s.a[w]; while(x){ int b=__builtin_ctzll(x); v.push_back((w<<6)|b); x&=x-1; } } return v; }

static int star(const State &alive){
    if(!nonzero(alive)) return 0;
    auto it=memo.find(alive); if(it!=memo.end()) return it->second;
    calls++;
    // isolated vertex => infinity
    for(int w=0;w<NW;w++){ uint64_t x=alive.a[w]; while(x){ int b=__builtin_ctzll(x); int u=(w<<6)|b; x&=x-1; State nu=neigh(u,alive); if(!nonzero(nu)){ memo[alive]=INF; return INF; } } }
    // first-alive Algorithm centre policy
    int u=-1; for(int w=0;w<NW||u<0;w++){ if(alive.a[w]) u=(w<<6)+__builtin_ctzll(alive.a[w]); }
    State Nu=neigh(u,alive);
    int worst=INF;
    vector<int> vb=bits(Nu);
    for(int v: vb){
        State Nv=neigh(v,alive);
        State X=Nu; for(int w=0;w<NW;w++) X.a[w] &= ~Nv.a[w];
        State base=alive; for(int w=0;w<NW;w++) base.a[w] &= ~(Nu.a[w]|Nv.a[w]); clearbit(base,u); clearbit(base,v);
        vector<int> xb=bits(X); int k=xb.size();
        if(k>24){ cerr<<"subset too large "<<k<<"\n"; return INF; }
        for(uint64_t m=0; m<(1ULL<<k); m++){
            State sub=base; for(int j=0;j<k;j++) if((m>>j)&1ULL) setbit(sub,xb[j]);
            int val=star(sub); if(val<worst) worst=val; if(worst==0) break;
        }
    }
    int res=1+worst; memo[alive]=res; return res;
}
static vector<vector<int>> tuples(int q,int n){ vector<vector<int>> a; int N2=1; for(int i=0;i<n;i++) N2*=q; for(int idx=0;idx<N2;idx++){ int x=idx;vector<int> t(n); for(int i=n-1;i>=0;i--){t[i]=x%q;x/=q;} a.push_back(t);} return a; }
static int dist(int a,int b,int q){int d=abs(a-b)%q;return min(d,q-d);}
int main(int argc,char**argv){
    if(argc<3){cerr<<"usage q n [quiet]\n";return 2;}
    int q=atoi(argv[1]),n=atoi(argv[2]); NW=(1<<30); int N2=1; for(int i=0;i<n;i++) N2*=q; N=N2; NW=(N+63)/64;
    auto T=tuples(q,n); memset(ADJ,0,sizeof(ADJ));
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ bool ok=true; for(int k=0;k<n;k++) if(dist(T[i][k],T[j][k],q)>1){ok=false;break;} if(ok){ADJ[i][j>>6]|=1ULL<<(j&63); ADJ[j][i>>6]|=1ULL<<(i&63);} }
    State ALL{}; for(int i=0;i<N;i++) setbit(ALL,i); memo.reserve(1<<20);
    auto t0=chrono::steady_clock::now(); int val=star(ALL); auto t1=chrono::steady_clock::now();
    cout<<"N="<<N<<" psi_star_first="<<val<<" states="<<memo.size()<<" sec="<<chrono::duration<double>(t1-t0).count()<<"\n";
    return 0;
}
