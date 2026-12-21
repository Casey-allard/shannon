// Exact CSP: H_m -> complement(Q) for size-22 row-fibre pattern m[49] (entries 0..2, sum22).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <deque>
#include <array>
using namespace std;
int A[49], nA=0; uint64_t allowMask[49]; bool Sset[49];
int h; int rows[64]; vector<int> nbr[64]; long long nodes=0; int sol[64]; long long node_limit=2000000;
bool propagate(vector<uint64_t>& dom, deque<pair<int,int>>& q){
    while(!q.empty()){auto [i,j]=q.front();q.pop_front();uint64_t nd=0,d=dom[i];
        while(d){int y=__builtin_ctzll(d);d&=d-1; if(allowMask[y]&dom[j]) nd|=1ULL<<y;}
        if(nd!=dom[i]){dom[i]=nd;if(!nd) return false; for(int k:nbr[i]){if(k!=j) q.push_back({k,i});}}
    } return true;
}
bool dfs(vector<uint64_t> dom){
    nodes++; if(nodes>node_limit) throw 1;
    int best=-1,bd=100;
    for(int i=0;i<h;i++){int c=__builtin_popcountll(dom[i]); if(!c) return false; if(c>1&&c<bd){bd=c;best=i;}}
    if(best==-1){for(int i=0;i<h;i++) sol[i]=__builtin_ctzll(dom[i]); return true;}
    uint64_t d=dom[best];
    while(d){int y=__builtin_ctzll(d);d&=d-1; vector<uint64_t> nd=dom; nd[best]=1ULL<<y; deque<pair<int,int>> q;
        for(int k:nbr[best]){q.push_back({k,best});q.push_back({best,k});}
        if(propagate(nd,q)&&dfs(nd)) return true;
    } return false;
}
int main(){
    // build S from B3 quotient
    auto red=[](int a,int b,int c){int t=((a%7)+7)%7; return pair<int,int>{(((b-t*2)%7)+7)%7,(((c-t*3)%7)+7)%7};};
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){if(!a&&!b&&!c)continue; auto p=red(a,b,c); Sset[p.first*7+p.second]=true;}
    int m[49]; for(int i=0;i<49;i++){ if(scanf("%d",&m[i])!=1) return 1; }
    for(int i=0;i<49;i++) if(i!=0 && !Sset[i]) A[nA++]=i; // nonzero nonedges; Sset excludes0 currently
    // allowMask[y]: values y'!=y with y'-y in A
    for(int y=0;y<49;y++){uint64_t mm=0;int X=y/7,Y=y%7; for(int k=0;k<nA;k++){int a=A[k];int xp=(X+a/7)%7,yp=(Y+a%7)%7; mm|=1ULL<<(xp*7+yp);} allowMask[y]=mm;}
    h=0; for(int x=0;x<49;x++) for(int c=0;c<m[x];c++) rows[h++]=x;
    for(int i=0;i<h;i++) for(int j=i+1;j<h;j++){ int a=rows[i], b=rows[j]; int dx=((b/7-a/7)%7+7)%7, dy=((b%7-a%7)%7+7)%7; int d=dx*7+dy; if(a==b || Sset[d]){nbr[i].push_back(j);nbr[j].push_back(i);} }
    vector<uint64_t> dom(h,(1ULL<<49)-1); dom[0]=1ULL; // WLOG first twin value 0 by target vertex-transitivity
    deque<pair<int,int>> q; for(int k:nbr[0]){q.push_back({k,0});}
    bool ok=propagate(dom,q);
    bool res=false;
    if(ok){ try{res=dfs(dom);}catch(...){ printf("LIMIT nodes %lld\n",nodes); return 0; } }
    printf("%s nodes %lld m",res?"SAT":"UNSAT",nodes); for(int i=0;i<49;i++) printf(" %d",m[i]); printf("\n");
    if(res){ // print points
        for(int i=0;i<h;i++){int x=rows[i], y=sol[i]; printf("PT %d %d\n",x,y);} }
    return 0;
}
