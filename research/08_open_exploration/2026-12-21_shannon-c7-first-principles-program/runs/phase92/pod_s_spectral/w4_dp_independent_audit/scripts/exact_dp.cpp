#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <unordered_map>
#include <string>
#include <fstream>
#include <iomanip>
#include <chrono>
#include <cstdint>
using namespace std;
typedef unsigned __int128 u128;
string s128(u128 x){ if(x==0) return "0"; string s; while(x){ s.push_back(char('0'+int(x%10))); x/=10;} reverse(s.begin(),s.end()); return s;}
int n,m; vector<array<int8_t,21>> D; vector<double> p; double UPI, LN7, LN1U, target; unordered_map<double,double> phicache;
static inline int val(int8_t x){return x<0?0:(x>0?2:1);} // -1->0,0->1,1->2
double phi(double C){
    if(C>=1.0-1e-15) return 0.0;
    if(C<=1.0/7.0+1e-15) return LN7;
    auto it=phicache.find(C); if(it!=phicache.end()) return it->second;
    double best=1e100;
    for(int mm=2;mm<=7;mm++){
        double v=mm*C-1.0; if(v<-1e-13) continue; if(v<0)v=0;
        for(int k=1;k<mm;k++){
            int l=mm-k; double dd=sqrt(v/(k*l)); double a=(1.0-k*dd)/mm; if(a<-1e-12) continue; if(a<0)a=0; double b=a+dd; if(b<=0)continue;
            double H=-k*b*log(b); if(l>0&&a>1e-300) H-=l*a*log(a); if(H<best)best=H;
        }
    }
    phicache[C]=best; return best;
}
struct State { uint32_t mask; array<double,21> cost; };
vector<State> states; vector<int> idx; long long nodes_visited=0, cost_ops=0;
void dfs(uint32_t mask, vector<vector<int>>& blocks, vector<double>& bmass, int nextbit, int depth){
    nodes_visited++;
    int id=states.size(); idx[mask]=id; State st; st.mask=mask; st.cost.fill(0.0);
    for(int j=0;j<n;j++) if(!((mask>>j)&1)){
        double c=0.0;
        for(size_t b=0;b<blocks.size();b++){
            double cm[3]={0,0,0};
            for(int r: blocks[b]) cm[val(D[r][j])]+=p[r];
            double gm=bmass[b]; double C=(cm[0]*cm[0]+cm[1]*cm[1]+cm[2]*cm[2])/(gm*gm);
            if(C<1.0-1e-15) c+=gm*phi(C);
            cost_ops++;
        }
        st.cost[j]=c;
    }
    states.push_back(st);
    for(int j=nextbit;j<n;j++){
        vector<vector<int>> nb; vector<double> nm;
        for(size_t b=0;b<blocks.size();b++){
            vector<int> ch[3]; double cmass[3]={0,0,0};
            for(int r: blocks[b]){int v=val(D[r][j]); ch[v].push_back(r); cmass[v]+=p[r];}
            for(int v=0;v<3;v++) if(ch[v].size()>=2){nb.push_back(move(ch[v])); nm.push_back(cmass[v]);}
        }
        if(!nb.empty()) dfs(mask|(1u<<j),nb,nm,j+1,depth+1);
    }
}
int main(int argc,char**argv){
    // args n Dfile outfile
    n=stoi(argv[1]); string f=argv[2]; string outf=argv[3];
    UPI=1.0/(2.0*cos(M_PI/7.0)); LN7=log(7.0); LN1U=log(1.0/UPI);
    ifstream in(f,ios::binary); in.read((char*)&m,sizeof(int)); D.resize(m); for(int i=0;i<m;i++){in.read((char*)D[i].data(),n); for(int j=0;j<n;j++) if(D[i][j]<0) D[i][j]=-1; else if(D[i][j]>0)D[i][j]=1;}
    p.resize(m); double Z=0; vector<int> wt(m);
    for(int i=0;i<m;i++){int w=0; for(int j=0;j<n;j++) if(D[i][j]!=0)w++; wt[i]=w; p[i]=pow(UPI,w); Z+=p[i];}
    double E=0; for(int i=0;i<m;i++){p[i]/=Z; E+=p[i]*wt[i];} target=E*LN1U;
    idx.assign(1u<<n,-1);
    vector<vector<int>> blocks(1); blocks[0].resize(m); iota(blocks[0].begin(),blocks[0].end(),0); vector<double> bmass(1,Z);
    auto t0=chrono::steady_clock::now();
    dfs(0u,blocks,bmass,0,0);
    double tcost=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    cerr<<"states "<<states.size()<<" nodes "<<nodes_visited<<" cost_ops "<<cost_ops<<" costtime "<<tcost<<"\n";
    int S=states.size(); vector<int> order(S); iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int a,int b){int pa=__builtin_popcount(states[a].mask),pb=__builtin_popcount(states[b].mask); if(pa!=pb)return pa<pb; return states[a].mask<states[b].mask;});
    const double INF=1e300; vector<double> dp(S,INF); vector<int> par(S,-1),parj(S,-1); dp[idx[0]]=0.0;
    double bestDone=INF; uint32_t bestMaskBefore=0; int bestJ=-1; int bestState=-1;
    auto t1=chrono::steady_clock::now();
    for(int id: order){
        if(dp[id]>=INF/2) continue; uint32_t mask=states[id].mask; double base=dp[id];
        for(int j=0;j<n;j++) if(!((mask>>j)&1)){
            uint32_t m2=mask|(1u<<j); double nv=base+states[id].cost[j];
            int id2=idx[m2];
            if(id2>=0){ if(nv < dp[id2]-1e-14){dp[id2]=nv; par[id2]=id; parj[id2]=j;} }
            else { if(nv < bestDone-1e-14){bestDone=nv; bestMaskBefore=m2; bestJ=j; bestState=id;} }
        }
    }
    // reconstruct via parent chain
    vector<int> prefix; int cur=bestState; while(cur>=0){ if(parj[cur]>=0) prefix.push_back(parj[cur]); cur=par[cur]; } reverse(prefix.begin(),prefix.end());
    prefix.push_back(bestJ);
    uint32_t used=0; for(int j:prefix) used|=(1u<<j); for(int j=0;j<n;j++) if(!((used>>j)&1)) prefix.push_back(j);
    // count optimal full orders via paths to states + separated completion r!
    vector<u128> fact(n+1); fact[0]=1; for(int i=1;i<=n;i++)fact[i]=fact[i-1]*(u128)i;
    vector<u128> ways(S); ways[idx[0]]=1; u128 total=0; double tol=1e-9;
    for(int id: order){
        if(ways[id]==0) continue; uint32_t mask=states[id].mask; double base=dp[id];
        for(int j=0;j<n;j++) if(!((mask>>j)&1)){
            uint32_t m2=mask|(1u<<j); double nv=base+states[id].cost[j]; int id2=idx[m2];
            if(id2>=0){ if(nv <= dp[id2]+tol) ways[id2]+=ways[id]; }
            else { if(nv <= bestDone+tol){ int rem=n-__builtin_popcount(m2); total += ways[id]*fact[rem]; } }
        }
    }
    double tdp=chrono::duration<double>(chrono::steady_clock::now()-t1).count();
    // only count may include nonoptimal prefixes if ways got tolerance; report also ways[bestState]
    ofstream out(outf);
    out<<setprecision(17);
    out<<"{\n \"n\": "<<n<<", \"m\": "<<m<<",\n \"target\": "<<target<<",\n \"best_cost_before_target\": "<<bestDone<<",\n \"min_Rphi\": "<<(bestDone-target)<<",\n \"optimal_order\": [";
    for(size_t i=0;i<prefix.size();i++){if(i)out<<",";out<<prefix[i];}
    out<<"],\n \"n_optimal_orders_tol1e-9\": \""<<s128(total)<<"\",\n \"n_optimal_paths_to_best_state\": \""<<s128(ways[bestState])<<"\",\n \"states_collision\": "<<S<<",\n \"dfs_nodes\": "<<nodes_visited<<",\n \"cost_ops\": "<<cost_ops<<",\n \"cost_time_s\": "<<tcost<<",\n \"dp_time_s\": "<<tdp<<"\n}\n";
    out.close();
    return 0;
}
