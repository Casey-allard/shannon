#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static const int D=8, N=5764801, NB=823543; // C7^8, base C7^7
static vector<array<int8_t,8>> OFFS; static int POW7[8];
static inline int baseOf(int v){return v % NB;} static inline int colOf(int v){return v / NB;}
static inline int encLocal(const int c[8],int off){int r=0;for(int k=7;k>=0;k--)r=r*7+c[k];return r;}
// neighbor without offset zero: construct using digit updates
static inline int addcoord(int v,const array<int8_t,8>&o){int t=v,idx=0;for(int k=0;k<8;k++){int d=t%7;t/=7;int q=d+o[k];if(q<0)q+=7;else if(q>=7)q-=7;idx+=q*POW7[k];}return idx;}
struct State{ vector<uint8_t> in; vector<uint16_t> tight; vector<int8_t> owner; vector<int> sol; State():in(N),tight(N),owner(N,-1){sol.reserve(30000);} int size()const{return (int)sol.size();}
 void addv(int v){in[v]=1;sol.push_back(v);owner[baseOf(v)]=colOf(v);for(auto&o:OFFS){int w=addcoord(v,o);if(w!=v)tight[w]++;}}
 void remv(int v){in[v]=0;int p=-1;for(int i=0;i<(int)sol.size();i++)if(sol[i]==v){p=i;break;}if(p>=0){sol[p]=sol.back();sol.pop_back();}owner[baseOf(v)]=-1;for(auto&o:OFFS){int w=addcoord(v,o);if(w!=v)tight[w]--;}}
};
static inline uint64_t xs(uint64_t&s){s^=s<<7;s^=s>>9;return s;}
int main(int argc,char**argv){
 if(argc<6){cerr<<"usage: functional_cpu_search d7seed iters threads seed out\n";return 1;}
 string seedf=argv[1]; long long iters=atoll(argv[2]); int nth=stoi(argv[3]); uint64_t seed=stoull(argv[4]); string outf=argv[5];
 POW7[0]=1;for(int i=1;i<8;i++)POW7[i]=POW7[i-1]*7;
 OFFS.clear();int tot=1;for(int i=0;i<8;i++)tot*=3; for(int code=0;code<tot;code++){int t=code;array<int8_t,8>o{};bool any=false;for(int k=0;k<8;k++){int q=t%3;t/=3;o[k]=q==0?0:(q==1?1:-1);if(o[k])any=true;}if(any)OFFS.push_back(o);} // 6560 offsets
 ifstream f(seedf); vector<int> raw; int x; while(f>>x)raw.push_back(x); vector<int> seedv; if(raw.size()%8==0){for(size_t i=0;i<raw.size();i+=8){int u=0;for(int k=0;k<7;k++)u+=raw[i+1+k]*POW7[k];seedv.push_back(u+raw[i]*NB);}} else if(raw.size()%7==0){for(size_t i=0;i<raw.size();i+=7){int u=0;for(int k=0;k<7;k++)u+=raw[i+k]*POW7[k];seedv.push_back(u);}} else {cerr<<"bad seed\n";return 1;}
 cerr<<"loaded "<<seedv.size()<<" colored seed points, offsets "<<OFFS.size()<<"\n";

 vector<int> gbest; int gbest_sz=0; omp_lock_t lk;omp_init_lock(&lk);
 #pragma omp parallel num_threads(nth)
 { int tid=omp_get_thread_num(); uint64_t rs=seed+0x9e3779b97f4a7c15ULL*(tid+1); State st; vector<int> order=seedv; shuffle(order.begin(),order.end(),mt19937_64(rs)); for(int v:order)st.addv(v);
   // initial maximal fill scan all N
   for(int v=0;v<N;v++) if(!st.in[v] && st.owner[baseOf(v)]<0 && st.tight[v]==0) st.addv(v);
   int best=st.size();vector<int> bestsol=st.sol;
   vector<int> cset; cset.reserve(9000);
   for(long long it=0;it<iters;it++){
    if(st.sol.empty())break; int v=st.sol[xs(rs)%st.sol.size()]; st.remv(v);
    cset.clear(); int u0=baseOf(v); for(int c=0;c<7;c++){int w=u0+c*NB;if(st.owner[u0]<0&&st.tight[w]==0)cset.push_back(w);} // if owner free after removal
    for(auto&o:OFFS){int w=addcoord(v,o);if(w==v)continue;if(st.owner[baseOf(w)]<0&&st.tight[w]==0)cset.push_back(w);}
    sort(cset.begin(),cset.end());cset.erase(unique(cset.begin(),cset.end()),cset.end());
    // shake/shuffle candidates then repeatedly add free random
    for(int i=(int)cset.size()-1;i>0;i--){int j=(int)(xs(rs)%(i+1));swap(cset[i],cset[j]);}
    for(int pass=0;pass<8;pass++){int added=0; for(int w:cset) if(!st.in[w]&&st.owner[baseOf(w)]<0&&st.tight[w]==0){st.addv(w);added++;} if(!added)break;}
    if(st.size()>best){best=st.size();bestsol=st.sol;}
    if(st.size()>gbest_sz){omp_set_lock(&lk);if(st.size()>gbest_sz){gbest_sz=st.size();gbest=st.sol;}omp_unset_lock(&lk);}
   }
   omp_set_lock(&lk);if(best>gbest_sz){gbest_sz=best;gbest=bestsol;}omp_unset_lock(&lk);
 }
 ofstream o(outf);for(int v:gbest){int c=colOf(v);o<<c;for(int k=0;k<7;k++){o<<" "<<(v%NB/POW7[k])%7;}
 o<<"\n";} cout<<"BEST "<<gbest_sz<<"\n"; return 0;}
