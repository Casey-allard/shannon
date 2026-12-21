#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
using namespace std;
int ncl; vector<vector<int>> cl; vector<vector<int>> vcl; vector<int> order; vector<int> clsum; int m[49];
long long sols=0,nodes=0,prints=0; auto t0=chrono::steady_clock::now();
void dfs(int pos,int need){
    nodes++;
    if((nodes&0xFFFFFF)==0){double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); fprintf(stderr,"nodes %lld sols %lld time %.1f\n",nodes,sols,sec); fflush(stderr);}
    if(need<0||need>2*(49-pos)) return;
    if(pos==49){if(need==0){sols++;} return;}
    int v=order[pos]; int maxv=min(2,need);
    for(int c: vcl[v]){ int r=4-clsum[c]; if(r<maxv) maxv=r; }
    if(pos==0 && maxv>0){ // m_0>=1; vertex 0 is order[0]
        for(int x=1;x<=maxv;x++){ for(int c:vcl[v]) clsum[c]+=x; m[v]=x; dfs(pos+1,need-x); for(int c:vcl[v]) clsum[c]-=x; }
    } else {
        for(int x=0;x<=maxv;x++){ for(int c:vcl[v]) clsum[c]+=x; m[v]=x; dfs(pos+1,need-x); for(int c:vcl[v]) clsum[c]-=x; }
    }
    m[v]=0;
}
int main(){
    FILE*f=fopen("outputs/cliques.txt","r"); fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){int k;fscanf(f,"%d",&k);cl[c].resize(k);for(int j=0;j<k;j++){fscanf(f,"%d",&cl[c][j]);vcl[cl[c][j]].push_back(c);}} fclose(f);
    // order: vertex0 first, rest descending vcl size
    vector<int> rest; for(int i=1;i<49;i++) rest.push_back(i);
    sort(rest.begin(),rest.end(),[&](int a,int b){return vcl[a].size()>vcl[b].size();});
    order.push_back(0); for(int v:rest) order.push_back(v);
    clsum.assign(ncl,0);
    dfs(0,22);
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    fprintf(stderr,"DONE nodes %lld sols %lld time %.1f\n",nodes,sols,sec);
    printf("nodes %lld sols %lld time %.1f\n",nodes,sols,sec);
}
