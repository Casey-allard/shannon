// Exact CSP: graph homomorphism Q[S0] -> Qbar (allowed differences A).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <array>
#include <deque>
#include <iostream>
#include <utility>
using namespace std;
int S0arr[]={0,2,3,6,8,11,13,14,15,18,21,23,25,29,30,33,34,36,37,40,42,45,48};
int n=23;
bool Sset[49], S0set[49], Arel[49][49];
int A[49], nA=0;
int X[49], Y[49]; // coordinates of vertex index
int adjH[23][23], degH[23];
uint64_t allowMask[49]; // for value y, bitmask of values y' allowed (y'-y in A)
int nbr[23][23], nn[23];
long long nodes=0; bool found=false; int sol[23];
bool propagate(vector<uint64_t>& dom, deque<pair<int,int>>& q){
    while(!q.empty()){
        auto [i,j]=q.front(); q.pop_front();
        uint64_t nd=0, d=dom[i];
        while(d){ int y=__builtin_ctzll(d); d&=d-1;
            // need exists y' in dom[j] with allowedMask[y] & dom[j]
            if(allowMask[y]&dom[j]) nd|=1ULL<<y;
        }
        if(nd!=dom[i]){
            dom[i]=nd; if(!nd) return false;
            for(int k=0;k<nn[i];k++){ int h=nbr[i][k]; if(h!=j) q.push_back({h,i}); }
        }
    }
    return true;
}
bool dfs(vector<uint64_t> dom){
    nodes++;
    if(nodes%1000000==0) cerr<<"nodes "<<nodes<<"\n";
    int best=-1,bd=100;
    for(int i=0;i<n;i++){ int c=__builtin_popcountll(dom[i]); if(c==0) return false; if(c>1&&c<bd){bd=c;best=i;} }
    if(best==-1){ for(int i=0;i<n;i++) sol[i]=__builtin_ctzll(dom[i]); return true; }
    uint64_t d=dom[best];
    while(d){ int y=__builtin_ctzll(d); d&=d-1;
        vector<uint64_t> nd=dom; nd[best]=1ULL<<y;
        deque<pair<int,int>> q;
        bool ok=true;
        for(int k=0;k<nn[best];k++){ int h=nbr[best][k]; q.push_back({h,best}); q.push_back({best,h}); }
        if(propagate(nd,q) && dfs(nd)) return true;
    }
    return false;
}
int main(){
    // build S from B3 quotient
    auto red=[&](array<int,3> v){ int t=((v[0]%7)+7)%7; return pair<int,int>{(((v[1]-t*2)%7)+7)%7,(((v[2]-t*3)%7)+7)%7}; };
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
        if(a==0&&b==0&&c==0) continue; auto p=red({a,b,c}); Sset[p.first*7+p.second]=true;
    }
    vector<int> vs; for(auto p:Sset) vs.push_back(p);
    for(int i=0;i<49;i++){ S0set[i]=Sset[i]||i==0; }
    for(int i=0;i<49;i++) if(!S0set[i]) A[nA++]=i;
    // coords
    for(int i=0;i<49;i++){ X[i]=i/7; Y[i]=i%7; }
    auto diff=[&](int p,int q){ return (((X[q]-X[p])%7+7)%7)*7 + (((Y[q]-Y[p])%7+7)%7); };
    for(int y=0;y<49;y++){ allowMask[y]=0; for(int k=0;k<nA;k++){ int a=A[k]; int xp=(X[y]+X[a])%7, yp=(Y[y]+Y[a])%7; int y2=xp*7+yp; allowMask[y]|=1ULL<<y2; } }
    // H edges: vertices are S0arr indices in Z7^2; edge if difference in Sset
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(i!=j){ int d=diff(S0arr[i],S0arr[j]); if(Sset[d]) nbr[i][nn[i]++]=j; }
    cerr<<"H edges "; int ec=0; for(int i=0;i<n;i++) for(int k=0;k<nn[i];k++) if(i<nbr[i][k]) ec++; cerr<<ec<<"\n";
    vector<uint64_t> dom(n, (1ULL<<49)-1);
    deque<pair<int,int>> q; for(int i=0;i<n;i++)for(int k=0;k<nn[i];k++) q.push_back({i,nbr[i][k]});
    bool ok=propagate(dom,q);
    cerr<<"initial AC ok="<<ok<<" domains"; for(int i=0;i<n;i++) cerr<<" "<<__builtin_popcountll(dom[i]); cerr<<"\n";
    if(ok && dfs(dom)){
        cout<<"FOUND\n";
        for(int i=0;i<n;i++){ int y=sol[i]; cout<<S0arr[i]<<" "<<y/7<<" "<<y%7<<"\n"; }
    } else cout<<"INFEASIBLE nodes="<<nodes<<"\n";
    return 0;
}
