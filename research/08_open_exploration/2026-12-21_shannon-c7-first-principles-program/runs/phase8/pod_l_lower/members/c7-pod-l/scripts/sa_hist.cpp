// SA for fixed histogram a=#twos, b=22-2a ones, rest zeros; swap moves between levels v and v-1 preserving histogram.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <chrono>
#include <cmath>
using namespace std;
int ncl; vector<vector<int>> cl; vector<vector<int>> vcl;
int main(int argc,char**argv){
    int a=atoi(argv[1]); unsigned seed=atoi(argv[2]); double secs=atof(argv[3]); mt19937 rng(seed); uniform_real_distribution<double> U(0,1);
    FILE*f=fopen("outputs/cliques.txt","r"); fscanf(f,"%d",&ncl); cl.resize(ncl); vcl.assign(49,{});
    for(int c=0;c<ncl;c++){int k;fscanf(f,"%d",&k);cl[c].resize(k);for(int j=0;j<k;j++){fscanf(f,"%d",&cl[c][j]);vcl[cl[c][j]].push_back(c);}} fclose(f);
    int b=22-2*a; if(a<0||b<0||a+b>49){printf("bad hist\n");return 1;}
    vector<int> m(49),clsum(ncl);
    auto init=[&](){ fill(m.begin(),m.end(),0); vector<int> idx(49); for(int i=0;i<49;i++) idx[i]=i; shuffle(idx.begin(),idx.end(),rng); for(int k=0;k<a;k++)m[idx[k]]=2; for(int k=a;k<a+b;k++)m[idx[k]]=1; fill(clsum.begin(),clsum.end(),0); for(int i=0;i<49;i++) for(int c:vcl[i])clsum[c]+=m[i]; };
    auto pen=[&](){int s=0;for(int c=0;c<ncl;c++)if(clsum[c]>4)s+=clsum[c]-4;return s;};
    init(); int P=pen(); int bestP=P; auto t0=chrono::steady_clock::now(); double T=2.0; long long steps=0,acc=0; vector<int> list21,list10;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
        int v=1+(rng()%2?1:0); // choose swap 1<->0 or 2<->1? choose random level pair: 0->1 swap or 1->2 swap
        // choose hi value either 2 or1; pick i with m=hi, j with m=hi-1
        int hi=(a>0 && (b==0 || (rng()%2))) ? 2:1; if(hi==2 && a==0) hi=1;
        int i,j; do{i=rng()%49;}while(m[i]!=hi); do{j=rng()%49;}while(m[j]!=hi-1);
        int oldP=P;
        // i: hi->hi-1 (-1), j: hi-1->hi (+1)
        for(int c:vcl[i]){ if(clsum[c]>4)P-=clsum[c]-4; clsum[c]--; if(clsum[c]>4)P+=clsum[c]-4; }
        for(int c:vcl[j]){ if(clsum[c]>4)P-=clsum[c]-4; clsum[c]++; if(clsum[c]>4)P+=clsum[c]-4; }
        int d=P-oldP;
        if(d<=0 || U(rng)<exp(-(double)d/T)){m[i]--;m[j]++;acc++;if(P<bestP)bestP=P;if(P==0){printf("FEAS a %d\n",a);for(int k=0;k<49;k++)printf("%d ",m[k]);printf("\n");fflush(stdout);return 0;}}
        else { for(int c:vcl[j]){ if(clsum[c]>4)P-=clsum[c]-4; clsum[c]--; if(clsum[c]>4)P+=clsum[c]-4; } for(int c:vcl[i]){ if(clsum[c]>4)P-=clsum[c]-4; clsum[c]++; if(clsum[c]>4)P+=clsum[c]-4; } }
        steps++; T*=0.999995; if(T<0.05)T=2.0;
    }
    printf("a %d b %d bestP %d steps %lld acc %lld\n",a,b,bestP,steps,acc);
}
