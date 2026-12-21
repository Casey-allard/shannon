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
string key(const array<int,49>&a){string s;s.resize(49);for(int i=0;i<49;i++)s[i]=char(a[i]+'A');return s;}
string keyp(const int m[49]){array<int,49>a;for(int i=0;i<49;i++)a[i]=m[i];return key(a);}
array<int,49> canonize(const int m[49]){ array<int,49> best; bool first=true; for(int q=0;q<nperm;q++){ array<int,49> im; auto&p=perms[q]; for(int i=0;i<49;i++) im[p[i]]=m[i]; if(first||im<best){best=im;first=false;} } return best; }
unordered_set<string> known_raw;
void add_orbit(const int m[49]){
    int arr[49]; for(int i=0;i<49;i++)arr[i]=m[i]; auto ca=canonize(arr);
    for(int q=0;q<nperm;q++){ array<int,49> im; auto&p=perms[q]; for(int i=0;i<49;i++) im[p[i]]=ca[i]; known_raw.insert(key(im)); }
}
int main(int argc,char**argv){
    unsigned seed=argc>1?atoi(argv[1]):1; double secs=argc>2?atof(argv[2]):30.0; mt19937 rng(seed);
    FILE*f=fopen("outputs/cliques.txt","r"); fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){int k;fscanf(f,"%d",&k);cl[c].resize(k);for(int j=0;j<k;j++){fscanf(f,"%d",&cl[c][j]);vcl[cl[c][j]].push_back(c);}} fclose(f);
    f=fopen("outputs/perms.txt","r"); fscanf(f,"%d",&nperm); perms.resize(nperm); for(int q=0;q<nperm;q++)for(int i=0;i<49;i++)fscanf(f,"%d",&perms[q][i]); fclose(f);
    // load known canonical reps
    vector<array<int,49>> reps; ifstream kin("outputs/known_canon.txt"); string line;
    while(getline(kin,line)){ if(line.size()<40) continue; array<int,49> a; const char*p=line.c_str(); for(int i=0;i<49;i++)a[i]=strtol(p,(char**)&p,10); reps.push_back(a); add_orbit(a.data()); }
    fprintf(stderr,"known reps %zu raw %zu\n",reps.size(),known_raw.size()); fflush(stderr);
    auto t0=chrono::steady_clock::now(); long long steps=0,tries=0,newcnt=0;
    vector<int> m(49),clsum(ncl);
    // initialize random rep
    {auto &a=reps[rng()%reps.size()]; for(int i=0;i<49;i++)m[i]=a[i]; fill(clsum.begin(),clsum.end(),0); for(int i=0;i<49;i++) for(int c:vcl[i]) clsum[c]+=m[i];}
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
        for(int b=0;b<10000;b++){
            // pick i with m_i>0, j with m_j<2, i!=j
            int i,j; do{i=rng()%49;}while(m[i]==0); do{j=rng()%49;}while(m[j]>=2||j==i);
            bool ok=true; for(int c:vcl[j]) if(clsum[c]+1>4){ok=false;break;} tries++;
            if(!ok) continue;
            m[i]--; m[j]++; for(int c:vcl[i]) clsum[c]--; for(int c:vcl[j]) clsum[c]++; steps++;
            if(known_raw.find(keyp(m.data()))==known_raw.end()){
                auto ca=canonize(m.data()); known_raw.insert(keyp(m.data())); add_orbit(m.data()); newcnt++;
                printf("NEWORBIT %lld",newcnt); for(int k=0;k<49;k++) printf(" %d",ca[k]); printf("\n"); fflush(stdout);
            }
            // occasionally restart from a random known rep to explore components
            if((rng()&0xFFFFF)==0){ auto &a=reps[rng()%reps.size()]; for(int k=0;k<49;k++)m[k]=a[k]; fill(clsum.begin(),clsum.end(),0); for(int k=0;k<49;k++) for(int c:vcl[k]) clsum[c]+=m[k]; }
        }
        fprintf(stderr,"steps %lld tries %lld acc %.3f new %lld sec %.1f\n",steps,tries,(double)steps/(tries?tries:1),newcnt,chrono::duration<double>(chrono::steady_clock::now()-t0).count()); fflush(stderr);
    }
    fprintf(stderr,"DONE steps %lld new %lld\n",steps,newcnt);
    return 0;
}
