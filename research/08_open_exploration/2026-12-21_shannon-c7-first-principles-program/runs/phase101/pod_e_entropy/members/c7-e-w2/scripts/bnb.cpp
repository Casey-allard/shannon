// p101-w2 rigorous branch-and-bound decision: is max_t p_+(t) <= target ?
// uses long double weights; prints node count / proved / best leaf.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <fstream>
using namespace std;
int d, M;
vector<uint8_t> v; vector<long double> q; vector<double> qd; vector<int> mx;
vector<vector<int>> adj; vector<vector<uint8_t>> adjc;
vector<int> t, rres;
vector<long double> suffix; long double bestLeaf=-1, curGood=0;
long long nodes=0; long double target; bool proved=false;
vector<int> bestT; long double bestFound=-1;
static void dfs(int k, long double good){
    nodes++;
    if (good + suffix[k] <= target) return;
    if (k==d) { if (good > bestLeaf) bestLeaf = good; if (good > bestFound) { bestFound=good; bestT=t; } return; }
    const vector<int>& A=adj[k]; const vector<uint8_t>& C=adjc[k]; int m=A.size();
    // save residues
    static vector<int> saved;
    for (int c=0;c<7;c++){
        t[k]=c; long double add=0;
        if (c!=0){
            for (int a=0;a<m;a++){ int i=A[a]; int nr=(rres[i]+c*C[a])%7; rres[i]=nr; if (mx[i]==k && (nr==1||nr==6)) add+=q[i]; }
        } else {
            for (int a=0;a<m;a++){ int i=A[a]; if (mx[i]==k && (rres[i]==1||rres[i]==6)) add+=q[i]; }
        }
        dfs(k+1, good+add);
        if (c!=0){ for (int a=0;a<m;a++){ int i=A[a]; rres[i]=(rres[i]-c*C[a])%7; if(rres[i]<0)rres[i]+=7; } }
    }
}
int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"bnb inst target [timecap]\n");return 1;}
    ifstream in(argv[1]); in>>d>>M; target=strtold(argv[2],nullptr); double cap=argc>3?atof(argv[3]):30.0;
    v.resize((size_t)M*d); q.resize(M); qd.resize(M);
    for(int i=0;i<M;i++){int w; double qq; in>>w>>qq; qd[i]=qq; q[i]=(long double)qq; for(int j=0;j<d;j++){int x;in>>x;v[(size_t)i*d+j]=x;}}
    // greedy ordering maximizing newly determined mass
    vector<int> order; vector<char> assigned(d,0);
    vector<long double> massSet(M,0);
    for(int step=0;step<d;step++){
        int bc=-1; long double bs=-1;
        for(int c=0;c<d;c++){ if(assigned[c])continue; long double s=0;
            for(int i=0;i<M;i++){ bool contained=true; bool has=false; for(int j=0;j<d;j++){ int val=v[(size_t)i*d+j]; if(!val)continue; if(j==c){has=true;continue;} if(!assigned[j]){contained=false;break;} } if(contained&&has) s+=q[i]; }
            if(s>bs){bs=s;bc=c;} }
        assigned[bc]=1; order.push_back(bc);
    }
    // reorder
    vector<uint8_t> v2((size_t)M*d);
    for(int i=0;i<M;i++)for(int k=0;k<d;k++)v2[(size_t)i*d+k]=v[(size_t)i*d+order[k]];
    v.swap(v2);
    mx.assign(M,-1);
    for(int i=0;i<M;i++){ for(int k=0;k<d;k++) if(v[(size_t)i*d+k]) mx[i]=k; }
    adj.assign(d,{}); adjc.assign(d,{});
    for(int k=0;k<d;k++){ for(int i=0;i<M;i++){ uint8_t c=v[(size_t)i*d+k]; if(c){adj[k].push_back(i); adjc[k].push_back(c);} } }
    suffix.assign(d+1,0);
    for(int i=0;i<M;i++) if(mx[i]>=0) suffix[mx[i]]+=q[i];
    for(int k=d-1;k>=0;k--) suffix[k]+=suffix[k+1];
    // suffix[k]=sum_{mx>=k} q ; at depth k (first k assigned) undetermined=mx>=k yes
    t.assign(d,0); rres.assign(M,0); bestT.assign(d,0);
    auto t0=chrono::steady_clock::now();
    // We need time cap inside DFS: use global deadline check
    dfs(0,0.0L);
    auto t1=chrono::steady_clock::now();
    double sec=chrono::duration<double>(t1-t0).count();
    printf("d=%d M=%d target=%.18Lg nodes=%lld time=%.2f bestLeaf=%.18Lg\n",d,M,target,nodes,sec,bestLeaf);
    printf("order="); for(int k=0;k<d;k++)printf("%d ",order[k]); printf("\n");
    printf("bestT="); for(int k=0;k<d;k++)printf("%d ",bestT[k]); printf("\n");
    (void)cap;
    return 0;
}
