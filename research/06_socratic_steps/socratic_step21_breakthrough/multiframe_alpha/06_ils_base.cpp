// Step 21 task-7: plateau-accepting ILS for maximum independent set on U_lowe_K{6,7,8} (m=1 graph).
// Adapted in structure from Track M m3_pow_ils.cpp (ARW-style perturb / repair / (1,2)-swap),
// but rebuilt for the base graph: explicit closed-neighbourhood lists from Z_7^5 coordinates.
#include <bits/stdc++.h>
using namespace std;
typedef uint32_t u32;
static int n;
static vector<vector<int>> NB;
static vector<uint8_t> ADJ;
static vector<uint8_t> insol;
static vector<uint16_t> tight;
static long long solsize;
static vector<pair<u32,char>> undo;
static bool logging_on;
static mt19937_64 rng;
static inline bool adjacent(u32 u, u32 v){ return ADJ[(size_t)u*n+v]; }
static inline void ins(u32 v){ insol[v]=1; solsize++; for(int u: NB[v]) tight[u]++; if(logging_on) undo.push_back({v,'i'}); }
static inline void rem(u32 v){ insol[v]=0; solsize--; for(int u: NB[v]) tight[u]--; if(logging_on) undo.push_back({v,'r'}); }
static void rollback(){ logging_on=false; for(size_t i=undo.size(); i--; ){ if(undo[i].second=='i') rem(undo[i].first); else ins(undo[i].first);} undo.clear(); }
static bool swap12(u32 x, vector<u32>& touched){
    static vector<u32> T; T.clear();
    for(int u: NB[x]) if(!insol[u] && tight[u]==1) T.push_back(u);
    if(T.size()<2) return false;
    shuffle(T.begin(), T.end(), rng);
    for(size_t i=0;i<T.size();i++) for(size_t j=i+1;j<T.size();j++)
        if(!adjacent(T[i],T[j])){
            rem(x); ins(T[i]); ins(T[j]);
            for(int u: NB[x]) if(!insol[u] && tight[u]==0){ ins(u); touched.push_back(u);}
            touched.push_back(T[i]); touched.push_back(T[j]); return true;
        }
    return false;
}
int main(int argc,char**argv){
    if(argc<7){ fprintf(stderr,"usage: K seed_coords.txt secs rngseed outprefix [KMAX]\n"); return 1; }
    int K=atoi(argv[1]); string seedpath=argv[2]; double secs=atof(argv[3]); unsigned long long sd=strtoull(argv[4],0,10); string out=argv[5]; int KMAX=argc>6?atoi(argv[6]):3;
    char path[512]; snprintf(path,512,"/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_lowe_K%d.txt",K);
    FILE* f=fopen(path,"r"); if(!f){perror("open frames"); return 2;}
    vector<array<int,5>> P; array<int,5> a;
    while(fscanf(f,"%d %d %d %d %d",&a[0],&a[1],&a[2],&a[3],&a[4])==5) P.push_back(a);
    fclose(f); n=P.size();
    map<array<int,5>,int> idx; for(int i=0;i<n;i++) idx[P[i]]=i;
    NB.assign(n,{}); ADJ.assign((size_t)n*n,0);
    for(int i=0;i<n;i++){ NB[i].push_back(i); ADJ[(size_t)i*n+i]=1; }
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        bool ok=true; for(int d=0;d<5;d++){ int z=abs(P[i][d]-P[j][d]); z=min(z,7-z); if(z>1){ok=false;break;} }
        if(ok){ NB[i].push_back(j); NB[j].push_back(i); ADJ[(size_t)i*n+j]=ADJ[(size_t)j*n+i]=1; }
    }
    rng.seed(sd);
    insol.assign(n,0); tight.assign(n,0); solsize=0;
    // seed coords
    f=fopen(seedpath.c_str(),"r"); if(!f){perror("seed"); return 3;}
    long long seedsz=0; vector<int> seedidx;
    while(fscanf(f,"%d %d %d %d %d",&a[0],&a[1],&a[2],&a[3],&a[4])==5){ auto it=idx.find(a); if(it==idx.end()){fprintf(stderr,"seed vertex not in graph\n"); return 4;} seedidx.push_back(it->second);}
    fclose(f);
    for(int v: seedidx){ if(insol[v]){fprintf(stderr,"dup seed\n"); return 5;} if(tight[v]){fprintf(stderr,"seed conflict\n"); return 6;} ins(v); seedsz++; }
    long long bad=0; for(int v=0;v<n;v++) if(insol[v]&&tight[v]!=1) bad++;
    FILE* lg=fopen((out+".log").c_str(),"w");
    fprintf(lg,"K=%d n=%d seed=%lld bad=%lld KMAX=%d\n",K,n,seedsz,bad,KMAX); fflush(lg);
    if(bad) return 7;
    // greedy fill free vertices in random order
    vector<int> ord(n); iota(ord.begin(),ord.end(),0); shuffle(ord.begin(),ord.end(),rng);
    for(int v: ord) if(!insol[v]&&tight[v]==0) ins(v);
    long long best=solsize;
    fprintf(lg,"after greedy fill: %lld\n",best); fflush(lg);
    auto t0=chrono::steady_clock::now(); auto lastsave=t0; bool dirty=true;
    auto save=[&](){ FILE* o=fopen((out+".best").c_str(),"w"); for(int v=0;v<n;v++) if(insol[v]) fprintf(o,"%d\n",v); fclose(o); dirty=false; };
    save();
    uniform_int_distribution<u32> pick(0,(u32)(n-1));
    long long it=0, acc=0, imp=0; double nextlog=0;
    vector<u32> removed, touched, queue;
    while(true){
        it++;
        if((it&1023)==0){ double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>secs) break; if(el>nextlog){ nextlog+=120; fprintf(lg,"it=%lld t=%.0f cur=%lld best=%lld acc=%lld imp=%lld\n",it,el,solsize,best,acc,imp); fflush(lg);} if(dirty && chrono::duration<double>(chrono::steady_clock::now()-lastsave).count()>300){save(); lastsave=chrono::steady_clock::now();} }
        u32 v=pick(rng); if(insol[v]||tight[v]==0||tight[v]>KMAX) continue;
        long long before=solsize;
        logging_on=true; undo.clear(); removed.clear(); touched.clear();
        for(int u: NB[v]) if(insol[u]) removed.push_back(u);
        for(u32 r: removed) rem(r);
        ins(v);
        for(u32 r: removed) for(int u: NB[r]) if(!insol[u]&&tight[u]==0){ ins(u); touched.push_back(u);}
        queue.clear();
        for(u32 r: removed) for(int u: NB[r]) if(!insol[u]&&tight[u]==1) for(int w: NB[u]) if(insol[w]) queue.push_back(w);
        size_t qi=0;
        while(qi<queue.size() && qi<4096){ u32 x=queue[qi++]; if(!insol[x]) continue; size_t tb=touched.size(); if(swap12(x,touched)){ for(size_t k=tb;k<touched.size();k++) for(int u: NB[touched[k]]) if(!insol[u]&&tight[u]==1) for(int w: NB[u]) if(insol[w]) queue.push_back(w); } }
        if(solsize<before){ rollback(); continue; }
        logging_on=false; undo.clear(); acc++;
        if(solsize>best){ best=solsize; imp++; dirty=true; fprintf(lg,"NEW BEST %lld at it=%lld t=%.1f\n",best,it,chrono::duration<double>(chrono::steady_clock::now()-t0).count()); fflush(lg); }
        if(best>=368){ save(); fprintf(lg,"FOUND 368 at it=%lld\n",it); fflush(lg); break; }
    }
    if(dirty) save();
    fprintf(lg,"DONE it=%lld best=%lld final=%lld acc=%lld imp=%lld\n",it,best,solsize,acc,imp); fclose(lg);
    return 0;
}