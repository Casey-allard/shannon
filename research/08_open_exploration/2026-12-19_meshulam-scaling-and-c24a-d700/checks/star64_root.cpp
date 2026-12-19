#include <bits/stdc++.h>
using namespace std;
static int N; static uint64_t ADJ[64]; static const int INF=1000;
static unordered_map<uint64_t,int> memo;
static int ROOTFIX=-1;
static long long calls=0;
static int star(uint64_t alive){
    if(alive==0) return 0;
    auto it=memo.find(alive); if(it!=memo.end()) return it->second;
    calls++;
    // isolated vertex => infinity (it can never be removed)
    for(int u=0;u<N;u++) if((alive>>u)&1ULL){ uint64_t du=ADJ[u]&alive; if(du==0){memo[alive]=INF; return INF;} }
    int best=-1;
    int ustart=0,uend=N;
    if(ROOTFIX>=0){ ustart=ROOTFIX; uend=ROOTFIX+1; ROOTFIX=-1; }
    for(int u=ustart;u<uend;u++){
        if(!((alive>>u)&1ULL)) continue;
        uint64_t Nu=ADJ[u]&alive; if(Nu==0) continue;
        int worst=INF;
        uint64_t vbits=Nu;
        while(vbits){
            int v=__builtin_ctzll(vbits); vbits&=vbits-1;
            uint64_t Nv=ADJ[v]&alive;
            uint64_t X=Nu & ~Nv;
            uint64_t base=alive & ~((1ULL<<u)|(1ULL<<v)|Nu|Nv);
            uint64_t sub=X;
            while(true){
                int val=star(base|sub);
                if(val<worst) worst=val;
                if(worst==0) break;
                if(sub==0) break;
                sub=(sub-1)&X;
            }
            if(1+worst<=best) break;
        }
        int cand=1+worst;
        if(cand>best) best=cand;
    }
    memo[alive]=best; return best;
}
static vector<vector<int>> tuples(int q,int n){
    vector<vector<int>> a; int N2=1; for(int i=0;i<n;i++) N2*=q;
    for(int idx=0;idx<N2;idx++){ int x=idx; vector<int> t(n); for(int i=n-1;i>=0;i--){t[i]=x%q;x/=q;} a.push_back(t);} return a;
}
static int dist(int a,int b,int q){int d=abs(a-b)%q;return min(d,q-d);}
int main(int argc,char**argv){
    if(argc<3){cerr<<"usage: q1 n1 [q2 n2]\n"; return 2;}
    int q1=atoi(argv[1]), n1=atoi(argv[2]); int q2=(argc>3)?atoi(argv[3]):0, n2=(argc>4)?atoi(argv[4]):0;
    auto T1=tuples(q1,n1); vector<vector<int>> T2; if(q2) T2=tuples(q2,n2);
    int N1=T1.size(), N2=T2.empty()?1:T2.size(); N=N1*N2; if(N>64){cerr<<"N>64\n"; return 2;}
    vector<vector<int>> all; all.reserve(N);
    for(auto&a:T1){ if(T2.empty()) all.push_back(a); else for(auto&b:T2){ auto c=a; c.insert(c.end(),b.begin(),b.end()); all.push_back(c);} }
    for(int i=0;i<N;i++) ADJ[i]=0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
        bool adj=true;
        for(int k=0;k<n1;k++) if(dist(all[i][k],all[j][k],q1)>1){adj=false;break;}
        if(adj && q2) for(int k=0;k<n2;k++) if(dist(all[i][n1+k],all[j][n1+k],q2)>1){adj=false;break;}
        if(adj){ADJ[i]|=1ULL<<j; ADJ[j]|=1ULL<<i;}
    }
    auto t0=chrono::steady_clock::now(); memo.reserve(1<<20);
    ROOTFIX=0; // C7^2 is vertex-transitive, so any fixed root gives the max root value
    int val=star((N==64)?~0ULL:((1ULL<<N)-1));
    auto t1=chrono::steady_clock::now(); double sec=chrono::duration<double>(t1-t0).count();
    cout<<"N="<<N<<" psi_star="<<val<<" states="<<memo.size()<<" calls="<<calls<<" sec="<<sec<<"\n";
    // emit JSON-like summary to stdout after marker
    cerr<<"RESULT N="<<N<<" value="<<val<<" states="<<memo.size()<<" sec="<<sec<<"\n";
    return 0;
}
