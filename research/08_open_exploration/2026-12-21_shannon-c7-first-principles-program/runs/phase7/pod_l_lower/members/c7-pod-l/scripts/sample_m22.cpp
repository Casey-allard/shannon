#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <unordered_set>
#include <string>
#include <chrono>
#include <fstream>
using namespace std;
int ncl; vector<vector<int>> cl; vector<vector<int>> vcl; int nperm; vector<array<int,49>> perms;
string key(const array<int,49>&a){string s;s.resize(49);for(int i=0;i<49;i++)s[i]=char(a[i]);return s;}
unordered_set<string> known, found;
array<int,49> canonize(const int m[49]){ array<int,49> best; bool first=true; for(int q=0;q<nperm;q++){ array<int,49> im; auto&p=perms[q]; for(int i=0;i<49;i++) im[p[i]]=m[i]; if(first||im<best){best=im;first=false;} } return best; }
int main(int argc,char**argv){
    int attempts=argc>1?atoi(argv[1]):1000000; unsigned seed=argc>2?atoi(argv[2]):1; mt19937 rng(seed);
    FILE*f=fopen("outputs/cliques.txt","r"); fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){int k;fscanf(f,"%d",&k);cl[c].resize(k);for(int j=0;j<k;j++){fscanf(f,"%d",&cl[c][j]);vcl[cl[c][j]].push_back(c);}} fclose(f);
    f=fopen("outputs/perms.txt","r"); fscanf(f,"%d",&nperm); perms.resize(nperm); for(int q=0;q<nperm;q++)for(int i=0;i<49;i++)fscanf(f,"%d",&perms[q][i]); fclose(f);
    ifstream kin("outputs/known_canon.txt"); string line; while(getline(kin,line)){ if(line.size()<49) continue; array<int,49> a; const char*p=line.c_str(); for(int i=0;i<49;i++){a[i]=strtol(p,(char**)&p,10);} known.insert(key(a)); }
    fprintf(stderr,"known %zu\n",known.size());
    auto t0=chrono::steady_clock::now(); long long ok=0;
    vector<int> m(49), clsum(ncl);
    for(int att=0;att<attempts;att++){
        fill(m.begin(),m.end(),0); fill(clsum.begin(),clsum.end(),0); int sum=0;
        for(int step=0;step<22;step++){
            vector<int> cand;
            for(int v=0;v<49;v++) if(m[v]<2){ bool okv=true; for(int c:vcl[v]) if(clsum[c]+1>4){okv=false;break;} if(okv) cand.push_back(v); }
            if(cand.empty()) break;
            int v=cand[rng()%cand.size()]; m[v]++; sum++; for(int c:vcl[v]) clsum[c]++;
        }
        if(sum!=22) continue; ok++; if(ok%2000==0){ fprintf(stderr,"ok %lld found %zu attempts %d sec %.1f\n",ok,found.size(),att,chrono::duration<double>(chrono::steady_clock::now()-t0).count()); fflush(stderr); }
        int arr[49]; for(int i=0;i<49;i++) arr[i]=m[i]; auto ca=canonize(arr); string k=key(ca);
        if(!known.count(k) && !found.count(k)){ found.insert(k); printf("NEWCANON"); for(int i=0;i<49;i++) printf(" %d",ca[i]); printf("\n"); fflush(stdout); }
    }
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    fprintf(stderr,"attempts %d feasible22 %lld new_canonical_orbits %zu time %.1f\n",attempts,ok,found.size(),sec);
    return 0;
}
