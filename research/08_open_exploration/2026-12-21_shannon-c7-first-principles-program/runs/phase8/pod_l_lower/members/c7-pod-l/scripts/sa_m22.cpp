// SA/tabu over m in {0,1,2}^49, sum22, minimizing clique-excess penalty; seeks NEW feasible patterns outside known raw orbit images.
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
#include <cmath>
using namespace std;
int ncl; vector<vector<int>> cl; vector<vector<int>> vcl; int nperm; vector<vector<int>> perms;
unordered_set<string> known_raw, found_new_raw;
inline string keym(const int m[49]){ string s; s.resize(49); for(int i=0;i<49;i++) s[i]=char(m[i]+'A'); return s; }
vector<int> canonize(const int m[49]){ vector<int> best; bool first=true; for(int q=0;q<nperm;q++){ vector<int> im(49); auto&p=perms[q]; for(int i=0;i<49;i++) im[p[i]]=m[i]; if(first||im<best){best=im;first=false;} } return best; }
void add_raw_orbit(const int m[49]){ for(int q=0;q<nperm;q++){ int im[49]; auto&p=perms[q]; for(int i=0;i<49;i++) im[p[i]]=m[i]; known_raw.insert(keym(im)); } }
int main(int argc,char**argv){
    unsigned seed=argc>1?atoi(argv[1]):1; double secs=argc>2?atof(argv[2]):30.0; mt19937 rng(seed); uniform_real_distribution<double> U(0.0,1.0);
    FILE*f=fopen("outputs/cliques.txt","r"); fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){int k;fscanf(f,"%d",&k);cl[c].resize(k);for(int j=0;j<k;j++){int v;fscanf(f,"%d",&v);cl[c][j]=v;vcl[v].push_back(c);}} fclose(f);
    f=fopen("outputs/perms.txt","r"); fscanf(f,"%d",&nperm); perms.assign(nperm,vector<int>(49)); for(int q=0;q<nperm;q++)for(int i=0;i<49;i++)fscanf(f,"%d",&perms[q][i]); fclose(f);
    vector<array<int,49>> reps; ifstream kin("outputs/known_canon.txt"); string line;
    while(getline(kin,line)){ if(line.size()<40) continue; array<int,49> a; const char*p=line.c_str(); for(int i=0;i<49;i++)a[i]=strtol(p,(char**)&p,10); reps.push_back(a); add_raw_orbit(a.data()); }
    fprintf(stderr,"known reps %zu raw %zu\n",reps.size(),known_raw.size()); fflush(stderr);
    auto t0=chrono::steady_clock::now(); long long steps=0,acc=0,restarts=0,zero_known=0; int bestP=100000;
    vector<int> m(49),clsum(ncl);
    auto init_random=[&](){ fill(m.begin(),m.end(),0); for(int k=0;k<22;k++){ int v=rng()%49; while(m[v]>=2) v=(v+1)%49; m[v]++; } };
    auto init_known=[&](){ auto&a=reps[rng()%reps.size()]; for(int i=0;i<49;i++)m[i]=a[i]; };
    auto compute_clsum=[&](){ fill(clsum.begin(),clsum.end(),0); for(int i=0;i<49;i++) for(int c:vcl[i]) clsum[c]+=m[i]; };
    int P=0;
    auto penalty=[&](){ int s=0; for(int c=0;c<ncl;c++) if(clsum[c]>4) s+=clsum[c]-4; return s; };
    auto check_state=[&](){
        int p=penalty();
        if(p==0){ string k=keym(m.data()); if(known_raw.find(k)==known_raw.end()){ auto ca=canonize(m.data()); known_raw.insert(k); add_raw_orbit(m.data());
            printf("NEWFEAS"); for(int i=0;i<49;i++) printf(" %d",ca[i]); printf("\n"); fflush(stdout); } else zero_known++; }
    };
    // initialize
    init_known(); compute_clsum(); P=penalty();
    double T=4.0;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
        // random transfer moves in batches
        for(int b=0;b<20000;b++){
            int i,j; do{i=rng()%49;}while(m[i]==0); do{j=rng()%49;}while(m[j]>=2||j==i);
            // apply decrement i then increment j; compute delta
            int oldP=P;
            for(int c:vcl[i]){ if(clsum[c]>4) P-=clsum[c]-4; clsum[c]--; if(clsum[c]>4) P+=clsum[c]-4; }
            for(int c:vcl[j]){ if(clsum[c]>4) P-=clsum[c]-4; clsum[c]++; if(clsum[c]>4) P+=clsum[c]-4; }
            int d=P-oldP;
            if(d<=0 || U(rng)<exp(-(double)d/T)){
                m[i]--; m[j]++; acc++;
                if(P==0) check_state();
                if(P<bestP){bestP=P;}
            } else {
                // undo increment j then decrement i
                for(int c:vcl[j]){ if(clsum[c]>4) P-=clsum[c]-4; clsum[c]--; if(clsum[c]>4) P+=clsum[c]-4; }
                for(int c:vcl[i]){ if(clsum[c]>4) P-=clsum[c]-4; clsum[c]++; if(clsum[c]>4) P+=clsum[c]-4; }
            }
            steps++;
        }
        // temperature schedule within restart; periodically reset
        T*=0.97; if(T<0.08){ restarts++; if(restarts%2==0){init_known();} else {init_random();} compute_clsum(); P=penalty(); T=4.0; }
        if(steps%200000==0){ double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); fprintf(stderr,"steps %lld acc %lld restarts %lld zeroKnown %lld P %d bestP %d sec %.1f\n",steps,acc,restarts,zero_known,P,bestP,sec); fflush(stderr); }
    }
    fprintf(stderr,"DONE steps %lld acc %lld restarts %lld zeroKnown %lld bestP %d\n",steps,acc,restarts,zero_known,bestP);
    return 0;
}
