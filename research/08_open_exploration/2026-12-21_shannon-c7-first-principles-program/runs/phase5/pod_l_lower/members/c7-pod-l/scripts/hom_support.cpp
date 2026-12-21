#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <array>
#include <deque>
#include <iostream>
#include <utility>
using namespace std;
bool Sset[49], S0set[49]; int A[49], nA=0; uint64_t allowMask[49];
int n; int S0arr[49]; int nbr[49][49], nn[49]; long long nodes; int sol[49];
bool propagate(vector<uint64_t>& dom, deque<pair<int,int>>& q){
    while(!q.empty()){ auto [i,j]=q.front();q.pop_front();uint64_t nd=0,d=dom[i];
        while(d){int y=__builtin_ctzll(d);d&=d-1; if(allowMask[y]&dom[j]) nd|=1ULL<<y;}
        if(nd!=dom[i]){dom[i]=nd;if(!nd) return false; for(int k=0;k<nn[i];k++){int h=nbr[i][k]; if(h!=j) q.push_back({h,i});}}
    } return true;
}
bool dfs(vector<uint64_t> dom){
    nodes++; int best=-1,bd=100;
    for(int i=0;i<n;i++){int c=__builtin_popcountll(dom[i]); if(!c) return false; if(c>1&&c<bd){bd=c;best=i;}}
    if(best==-1){for(int i=0;i<n;i++) sol[i]=__builtin_ctzll(dom[i]); return true;}
    uint64_t d=dom[best];
    while(d){int y=__builtin_ctzll(d);d&=d-1; vector<uint64_t> nd=dom; nd[best]=1ULL<<y; deque<pair<int,int>> q;
        for(int k=0;k<nn[best];k++){int h=nbr[best][k];q.push_back({h,best});q.push_back({best,h});}
        if(propagate(nd,q)&&dfs(nd)) return true;
    } return false;
}
int main(){
    auto red=[&](array<int,3> v){int t=((v[0]%7)+7)%7; return pair<int,int>{(((v[1]-t*2)%7)+7)%7,(((v[2]-t*3)%7)+7)%7};};
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){if(!a&&!b&&!c)continue; auto p=red({a,b,c}); Sset[p.first*7+p.second]=true;}
    for(int i=0;i<49;i++) S0set[i]=Sset[i]||i==0;
    for(int i=0;i<49;i++) if(!S0set[i]) A[nA++]=i;
    for(int y=0;y<49;y++){uint64_t m=0;int X=y/7,Y=y%7; for(int k=0;k<nA;k++){int a=A[k];int xp=(X+a/7)%7,yp=(Y+a%7)%7; m|=1ULL<<(xp*7+yp);} allowMask[y]=m;}
    if(scanf("%d",&n)!=1) return 1;
    for(int i=0;i<n;i++){ if(scanf("%d",&S0arr[i])!=1) return 1; nn[i]=0; }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(i!=j){int dx=((S0arr[j]/7-S0arr[i]/7)%7+7)%7, dy=((S0arr[j]%7-S0arr[i]%7)%7+7)%7; int d=dx*7+dy; if(Sset[d]) nbr[i][nn[i]++]=j;}
    int ec=0; for(int i=0;i<n;i++) for(int k=0;k<nn[i];k++) if(i<nbr[i][k]) ec++;
    vector<uint64_t> dom(n,(1ULL<<49)-1); deque<pair<int,int>> q; for(int i=0;i<n;i++)for(int k=0;k<nn[i];k++) q.push_back({i,nbr[i][k]});
    nodes=0; bool ok=propagate(dom,q); bool res=ok&&dfs(dom);
    printf("n %d edges %d feasible %d nodes %lld\n",n,ec,(int)res,nodes);
    if(res){ for(int i=0;i<n;i++) printf("%d %d %d\n",S0arr[i],sol[i]/7,sol[i]%7); }
}
