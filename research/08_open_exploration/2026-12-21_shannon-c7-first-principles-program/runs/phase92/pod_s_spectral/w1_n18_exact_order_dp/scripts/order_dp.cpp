// Exact Held-Karp subset DP over all 2^18 coordinate orders for fixed D2069 probability law.
// Cost(S,j) computed from full D rows grouped by prefix S and digit j; DP minimizes sum costs for phi,R2,RJ.
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <chrono>
#include <string>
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
    ifstream in(inf); int m,n; in>>m>>n;
    vector<array<unsigned char,18>> dig(m); vector<double> p(m),wraw(m);
    for(int r=0;r<m;r++){
        for(int c=0;c<18;c++){int x;in>>x;dig[r][c]=(unsigned char)x;}
        in>>wraw[r];
    }
    double Z=0; for(double x:wraw) Z+=x; for(double &x:wraw) x/=Z; p=wraw;
    const uint32_t N=1u<<18, FULL=N-1;
    vector<int32_t> pow3(18); pow3[0]=1; for(int i=1;i<18;i++) pow3[i]=pow3[i-1]*3;
    // precompute digit contributions
    vector<array<int32_t,18>> contrib(m); for(int r=0;r<m;r++) for(int c=0;c<18;c++) contrib[r][c]=(int32_t)dig[r][c]*pow3[c];
    // collision masks via row pairs equality masks and submask marking (dedup eq masks)
    vector<uint8_t> coll(N,0); vector<uint8_t> seenEq(N,0);
    for(int r=0;r<m;r++) for(int s=r+1;s<m;s++){
        uint32_t eq=0; for(int c=0;c<18;c++) if(dig[r][c]==dig[s][c]) eq|=(1u<<c);
        if(seenEq[eq]) continue; seenEq[eq]=1;
        uint32_t sub=eq; while(true){coll[sub]=1; if(sub==0) break; sub=(sub-1)&eq;}
    }
    size_t totalC=0; for(auto x:coll) totalC+=x; cerr<<"collision_masks "<<totalC<<" of "<<N<<"\n";
    // cost arrays: 3 * N * n doubles ~113MB
    vector<double> cphi((size_t)N*n,0.0), cr2((size_t)N*n,0.0), crj((size_t)N*n,0.0);
    vector<int32_t> keys(m,0); vector<int> rowgid(m);
    const int HB=8192; vector<uint32_t> hkey(HB); vector<int> hgid(HB);
    vector<double> gm(m+1,0), a0(m+1), a1(m+1), a2(m+1);
    uint32_t prevGray=0; auto t0=chrono::steady_clock::now();
    for(uint32_t i=0;i<N;i++){
        uint32_t mask=i^(i>>1); // Gray order, update keys incrementally
        if(i>0){
            uint32_t diff=mask^prevGray; int bit=__builtin_ctz(diff); bool add=(mask&diff)!=0;
            for(int r=0;r<m;r++) keys[r] += add? contrib[r][bit] : -contrib[r][bit];
        }
        prevGray=mask;
        if(!coll[mask]) continue; // all row prefixes unique => all missing costs zero
        // hash group rows by key
        fill(hkey.begin(),hkey.end(),0xFFFFFFFFu);
        int ng=0;
        for(int r=0;r<m;r++){
            uint32_t k=(uint32_t)keys[r]; uint32_t h=(k*2654435761u)&(HB-1);
            while(hkey[h]!=0xFFFFFFFFu && hkey[h]!=k) h=(h+1)&(HB-1);
            if(hkey[h]==0xFFFFFFFFu){hkey[h]=k;hgid[h]=ng;gm[ng]=0.0;ng++;}
            int g=hgid[h]; rowgid[r]=g; gm[g]+=p[r];
        }
        if(ng==m) continue; // singleton groups => zero cost
        for(int j=0;j<n;j++){
            if((mask>>j)&1u) continue;
            // masses per group per digit (3 values)
            for(int g=0;g<ng;g++){a0[g]=a1[g]=a2[g]=0.0;}
            for(int r=0;r<m;r++){
                int g=rowgid[r]; double pp=p[r]; unsigned char v=dig[r][j];
                if(v==0)a0[g]+=pp; else if(v==1)a1[g]+=pp; else a2[g]+=pp;
            }
            double sphi=0.0, sr2=0.0, srjsum=0.0;
            for(int g=0;g<ng;g++){
                double M=gm[g]; if(M<=0) continue;
                double C=(a0[g]*a0[g]+a1[g]*a1[g]+a2[g]*a2[g])/(M*M);
                if(C<1.0/7.0) C=1.0/7.0; if(C>1.0) C=1.0;
                sphi += M*phiM3(C);
                sr2 += M*(-log(C));
                srjsum += M*C;
            }
            size_t idx=(size_t)mask*n+j; cphi[idx]=sphi; cr2[idx]=sr2; crj[idx]= -log(max(srjsum,1e-300));
        }
        if((i&8191u)==0u){double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); cerr<<"costprogress "<<i<<" "<<el<<"s ng="<<ng<<"\n";}
    }
    double tcost=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); cerr<<"cost_done "<<tcost<<"s\n";
    auto run=[&](const vector<double>& cost,const string& nm){
        vector<double> dp(N,1e300); vector<unsigned long long> cnt(N,0); vector<unsigned char> par(N,255);
        dp[0]=0.0; cnt[0]=1; const double tol=1e-11;
        for(uint32_t mask=0;mask<FULL;mask++){
            double base=dp[mask]; if(base>=1e299) continue; size_t off=(size_t)mask*n;
            for(int j=0;j<n;j++){
                if((mask>>j)&1u) continue; uint32_t T=mask|(1u<<j); double v=base+cost[off+j];
                if(v<dp[T]-tol){dp[T]=v;cnt[T]=cnt[mask];par[T]=(unsigned char)j;}
                else if(fabs(v-dp[T])<=tol){cnt[T]+=cnt[mask];}
            }
        }
        vector<int> order; uint32_t T=FULL; int guard=0;
        while(T && guard++<64){
            int j=par[T]; if(j<0||j>=n) break; order.push_back(j); T ^= (1u<<j);
        }
        reverse(order.begin(),order.end());
        if((int)order.size()!=n){ // fallback reconstruct via dp greedy from full backwards using cost of prefix? use stored dp and test j last
            order.clear(); T=FULL;
            while(T){ bool found=false; for(int j=0;j<n;j++) if((T>>j)&1u){uint32_t S=T^(1u<<j); if(fabs(dp[S]+cost[(size_t)S*n+j]-dp[T])<=1e-9){order.push_back(j);T=S;found=true;break;}} if(!found) break; }
            reverse(order.begin(),order.end());
        }
        ofstream o(outpref+"_"+nm+".json"); o<<setprecision(17); o<<"{\"metric\":\""<<nm<<"\",\"min_cost\":"<<dp[FULL]<<",\"n_optimal_orders_tol1e-11\":"<<cnt[FULL]<<",\"order\":["; for(size_t k=0;k<order.size();k++){if(k)o<<",";o<<order[k];} o<<"]}\n";
        cerr<<nm<<" done mincost="<<setprecision(17)<<dp[FULL]<<" count="<<cnt[FULL]<<" order="; for(int x:order)cerr<<x<<" "; cerr<<" dp0?\n";
    };
    run(cphi,"phi"); run(cr2,"R2"); run(crj,"RJ");
    cerr<<"TOTAL "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"s\n";
    return 0;
}
