// Exact Held-Karp subset DP over all 2^21 coordinate orders for fixed n21 D7721 law.
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <chrono>
#include <string>
#include <thread>
#include <mutex>
using namespace std;
static inline double phiM3(double C){
    if(C<=1.0/3.0+1e-14) return log(3.0);
    if(C>=1.0-1e-14) return 0.0;
    double best=1e100;
    for(int m=2;m<=3;m++){
        for(int k=1;k<m;k++){
            double pp=(double)k/m; double var=C/m-1.0/(m*m);
            if(var < -1e-13) continue;
            double d=sqrt(max(0.0,var)/(pp*(1.0-pp)));
            double b=1.0/m+(1.0-pp)*d; double a=1.0/m-pp*d;
            if(a < -1e-11 || b < -1e-11) continue;
            b=max(b,0.0); a=max(a,0.0); double H=0.0;
            if(b>0) H-=k*b*log(b); if(a>0) H-=(m-k)*a*log(a);
            best=min(best,H);
        }
    }
    return best;
}
int main(int argc,char**argv){
    string inf=argv[1], outpref=argv[2];
    int nthreads= argc>3?atoi(argv[3]):8;
    ifstream in(inf); int m,n; in>>m>>n;
    vector<array<unsigned char,21>> dig(m); vector<double> p(m);
    for(int r=0;r<m;r++){
        for(int c=0;c<n;c++){int x;in>>x;dig[r][c]=(unsigned char)x;}
        in>>p[r];
    }
    double Z=0; for(double x:p)Z+=x; for(double &x:p)x/=Z;
    const uint32_t N=1u<<21, FULL=N-1;
    uint64_t pow3[21]; pow3[0]=1; for(int i=1;i<n;i++)pow3[i]=pow3[i-1]*3ULL;
    vector<array<uint64_t,21>> contrib(m); for(int r=0;r<m;r++)for(int c=0;c<n;c++)contrib[r][c]=(uint64_t)dig[r][c]*pow3[c];
    auto t0=chrono::steady_clock::now();
    vector<uint8_t> hasEq(N,0);
    for(int r=0;r<m;r++)for(int s=r+1;s<m;s++){
        uint32_t eq=0;
        for(int c=0;c<n;c++) if(dig[r][c]==dig[s][c]) eq|=(1u<<c);
        hasEq[eq]=1;
    }
    vector<uint8_t> coll=hasEq;
    for(int c=0;c<n;c++){
        uint32_t bit=1u<<c;
        for(uint32_t mask=0;mask<N;mask++) if(!(mask&bit)) coll[mask] = coll[mask] | coll[mask|bit];
    }
    size_t totalC=0; for(auto x:coll)totalC+=x;
    cerr<<"collision_masks "<<totalC<<" of "<<N<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"s threads="<<nthreads<<"\n";
    // cost arrays 3 * N * n doubles (~1.06GB)
    vector<double> cphi((size_t)N*n,0.0), cr2((size_t)N*n,0.0), crj((size_t)N*n,0.0);
    double tcost0=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    auto worker=[&](int tid,int nt){
        const int HB=32768;
        vector<uint64_t> hkey(HB); vector<int32_t> hgid(HB); vector<uint32_t> stamp(HB,0); uint32_t gen=0;
        vector<double> gm(m+1),a0(m+1),a1(m+1),a2(m+1); vector<int> rowgid(m); vector<uint64_t> keys(m);
        size_t chunk=(size_t)(N+nt-1)/nt; uint32_t st=(uint32_t)min((size_t)N,(size_t)tid*chunk); uint32_t en=(uint32_t)min((size_t)N,(size_t)(tid+1)*chunk);
        if(st<en){
            uint32_t mask=st^(st>>1);
            for(int r=0;r<m;r++){uint64_t key=0; for(int c=0;c<n;c++)if((mask>>c)&1u)key+=contrib[r][c]; keys[r]=key;}
            uint32_t prev=mask;
            for(uint32_t i=st;i<en;i++){
                if(i>st){
                    uint32_t nm=i^(i>>1); uint32_t diff=nm^prev; int bit=__builtin_ctz(diff); bool add=(nm&diff)!=0;
                    for(int r=0;r<m;r++) keys[r]+= add?contrib[r][bit]:-contrib[r][bit];
                    prev=nm; mask=nm;
                }
                if(!coll[mask]) continue;
                gen++;
                int ng=0;
                for(int r=0;r<m;r++){
                    uint64_t k=keys[r]; uint32_t h=(uint32_t)((k*11400714819323198485ULL)>> (64-15)) & (HB-1);
                    while(stamp[h]==gen && hkey[h]!=k) h=(h+1)&(HB-1);
                    if(stamp[h]!=gen){stamp[h]=gen;hkey[h]=k;hgid[h]=ng;gm[ng]=0.0;ng++;}
                    int g=hgid[h]; rowgid[r]=g; gm[g]+=p[r];
                }
                if(ng==m) continue;
                size_t off=(size_t)mask*n;
                for(int j=0;j<n;j++){
                    if((mask>>j)&1u) continue;
                    for(int g=0;g<ng;g++){a0[g]=a1[g]=a2[g]=0.0;}
                    for(int r=0;r<m;r++){
                        int g=rowgid[r]; double pp=p[r]; unsigned char v=dig[r][j];
                        if(v==0)a0[g]+=pp; else if(v==1)a1[g]+=pp; else a2[g]+=pp;
                    }
                    double sphi=0.0,sr2=0.0,srjsum=0.0;
                    for(int g=0;g<ng;g++){
                        double M=gm[g]; if(M<=0)continue;
                        double C=(a0[g]*a0[g]+a1[g]*a1[g]+a2[g]*a2[g])/(M*M);
                        if(C<1.0/7.0)C=1.0/7.0; if(C>1.0)C=1.0;
                        sphi+=M*phiM3(C); sr2+=M*(-log(C)); srjsum+=M*C;
                    }
                    cphi[off+j]=sphi; cr2[off+j]=sr2; crj[off+j]=-log(max(srjsum,1e-300));
                }
            }
            // record chunk done
        }
    };
    vector<thread> threads; for(int tid=0;tid<nthreads;tid++) threads.emplace_back(worker,tid,nthreads); for(auto &th:threads) th.join();
    double tcost=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); cerr<<"cost_done "<<tcost<<"s\n";
    auto run=[&](const vector<double>& cost,const string& nm,double target){
        auto tt=chrono::steady_clock::now();
        vector<double> dp(N,1e300); vector<unsigned char> par(N,255); vector<double> cnt(N,0.0);
        dp[0]=0.0; cnt[0]=1.0; const double tol=1e-11;
        for(uint32_t mask=0;mask<FULL;mask++){
            double base=dp[mask]; if(base>=1e299)continue; size_t off=(size_t)mask*n;
            uint32_t rem=(~mask)&FULL;
            while(rem){int j=__builtin_ctz(rem); rem&=rem-1; uint32_t T=mask|(1u<<j); double v=base+cost[off+j];
                if(v<dp[T]-tol){dp[T]=v;cnt[T]=cnt[mask];par[T]=(unsigned char)j;}
                else if(fabs(v-dp[T])<=tol){cnt[T]+=cnt[mask];}
            }
        }
        vector<int> order; uint32_t T=FULL; int guard=0;
        while(T && guard++<64){int j=par[T]; if(j<0||j>=n)break; order.push_back(j); T^=(1u<<j);} reverse(order.begin(),order.end());
        if((int)order.size()!=n){order.clear();T=FULL;while(T){bool f=false;for(int j=0;j<n;j++)if((T>>j)&1u){uint32_t S=T^(1u<<j);if(fabs(dp[S]+cost[(size_t)S*n+j]-dp[T])<=1e-9){order.push_back(j);T=S;f=true;break;}}if(!f)break;}reverse(order.begin(),order.end());}
        ofstream o(outpref+"_"+nm+".json"); o<<setprecision(17); o<<"{\"metric\":\""<<nm<<"\",\"min_cost\":"<<dp[FULL]<<",\"min_minus_target\":"<<dp[FULL]-target<<",\"n_optimal_orders_tol1e-11\":"<<cnt[FULL]<<",\"order\":["; for(size_t k=0;k<order.size();k++){if(k)o<<",";o<<order[k];} o<<"]}\n"; o.close();
        double el=chrono::duration<double>(chrono::steady_clock::now()-tt).count();
        cerr<<nm<<" done mincost="<<setprecision(17)<<dp[FULL]<<" minus_target="<<dp[FULL]-target<<" count="<<cnt[FULL]<<" order="; for(int x:order)cerr<<x<<" "; cerr<<" sec="<<el<<"\n";
    };
    run(cphi,"phi",4.4136727443008965); run(cr2,"R2",4.4136727443008965); run(crj,"RJ",4.4136727443008965);
    cerr<<"TOTAL "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"s\n";
    return 0;
}
