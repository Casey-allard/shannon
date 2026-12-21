// Enumerate all m in {0,1,2}^49 with sum22, clique sums<=4, m0>=1; dedupe by Aut(Q) canonical form.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <unordered_set>
#include <string>
#include <chrono>
using namespace std;
int ncl; vector<vector<int>> cl; vector<vector<int>> vcl; // vcl[v]: clique ids containing v
int nperm; vector<array<int,49>> perms;
int m[49]; long long sols=0,nodes=0; unordered_set<string> seen; vector<array<int,49>> reps;
string key(const int a[49]){ string s; s.resize(49); for(int i=0;i<49;i++) s[i]=char(a[i]); return s; }
int canon[49];
void try_rep(){
    // canonical min over perms: image action im[p[i]]=m[i]
    bool first=true; array<int,49> best;
    for(int q=0;q<nperm;q++){
        array<int,49> im; auto &p=perms[q];
        for(int i=0;i<49;i++) im[p[i]]=m[i];
        if(first||im<best){best=im;first=false;}
    }
    string k; k.resize(49); for(int i=0;i<49;i++) k[i]=char(best[i]);
    auto it=seen.insert(k);
    if(it.second){ reps.push_back(best); printf("ORBIT %zu m",reps.size()); for(int i=0;i<49;i++) printf(" %d",best[i]); printf("\n"); fflush(stdout); }
}
void dfs(int i,int need){
    nodes++;
    if(need<0||need>2*(49-i)) return;
    if(i==49){ if(need==0){ sols++; if(sols%10000==0){fprintf(stderr,"sols %lld nodes %lld orbits %zu\n",sols,nodes,reps.size()); fflush(stderr);} try_rep(); } return; }
    int maxv=min(2,need);
    for(int c=0;c<(int)vcl[i].size();c++){ int s=0; for(int x:cl[vcl[i][c]]) s+=m[x]; maxv=min(maxv,4-s); }
    if(i<=2 && nodes<20){ fprintf(stderr,"enter i=%d need=%d maxv=%d m0=%d m1=%d\n",i,need,maxv,m[0],m[1]); }
    if(i==0) { for(int v=1;v<=maxv;v++){ m[0]=v; dfs(1,need-v);} m[0]=0; }
    else { for(int v=0;v<=maxv;v++){ m[i]=v; dfs(i+1,need-v);} m[i]=0; }
}
int main(){
    auto t0=chrono::steady_clock::now();
    FILE*f=fopen("outputs/cliques.txt","r"); if(!f){perror("cliques");return 1;} fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){ int k; fscanf(f,"%d",&k); cl[c].resize(k); for(int j=0;j<k;j++){fscanf(f,"%d",&cl[c][j]); vcl[cl[c][j]].push_back(c);} } fclose(f);
    f=fopen("outputs/perms.txt","r"); fscanf(f,"%d",&nperm); perms.resize(nperm);
    for(int q=0;q<nperm;q++) for(int i=0;i<49;i++) fscanf(f,"%d",&perms[q][i]); fclose(f);
    fprintf(stderr,"cliques %d perms %d\n",ncl,nperm);
    dfs(0,22);
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    fprintf(stderr,"DONE sols %lld nodes %lld orbits %zu time %.1f\n",sols,nodes,reps.size(),sec);
    f=fopen("outputs/dfs_orbits.txt","w");
    fprintf(f,"%zu\n",reps.size());
    for(auto &r:reps){ for(int i=0;i<49;i++) fprintf(f,"%d ",r[i]); fprintf(f,"\n"); }
    fclose(f);
    return 0;
}
