// Positive tensor norm certificate. Compile without fast math or contraction.
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <cstdlib>
#include <limits>
#include <cfenv>
using namespace std;
using V=array<double,3>;
using M=array<V,3>;
using Tensor=array<M,27>;
static Tensor A;
static bool asymmetric;
static long long nodes,bulk,near0,near1;
static double dot(const V& x,const V& y){
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];
}
static double sum(const V& x){return x[0]+x[1]+x[2];}
static V scale(V x,double s){for(double& t:x)t*=s;return x;}
static void require(bool b){if(!b){cerr<<"invalid enclosure\n";abort();}}
// Upper estimate for d^(4.97258...), truncating exponent down.
static double dual(double d){
    require(d>=0 && d<=1);
    double y=d*d; y*=y;
    double f=.97258019;
    for(int i=0;i<28;i++){
        d=sqrt(d); f*=2;
        if(f>=1){y*=d;f-=1;}
    }
    return y;
}
struct Cone {
    M rays,upper;
    int l=0,r=1;
    double width=0;
    bool zero=true,one=true;
    Cone(M x,int k):rays(x){
        V normal{};
        double q=k==2?1.251725:1.5;
        const V p={.301416609168,.483434706180,.215148684652};
        const V inv=k==2?V{2.60670485435,1.78723480997,3.41250393738}
                         :V{2.22444606496,1.62345946546,2.78510049070};
        for(int i=0;i<3;i++){
            V g{};
            double t=0;
            for(int j=0;j<3;j++){
                require(ldexp(x[i][j],48)==floor(ldexp(x[i][j],48)));
                require(x[i][j]==0 || (x[i][j]>=1e-18 && x[i][j]<=2));
                g[j]=x[i][j]*inv[j];
                normal[j]+=x[i][j];
                if(j)t+=x[i][j];
            }
            double avg=dot(p,g);
            for(double& v:g)v*=v;
            one &= dot(p,g)<1.03239*avg*avg;
            // q >= 5/4; (sum of off-origin ratios)^5 < 1e-16.
            zero &= t<.00062*x[i][0];
        }
        double a=0;
        for(double v:normal)a+=pow(v,q);
        for(double& v:normal)v=pow(v,q-1)*pow(a,1/q-1)*(1-2e-7);
        double check=0;
        for(double v:normal){
            require(v==0 || (v>=1e-18 && v<=1));
            check+=k==2?dual(v):v*v*v;
        }
        if(!(check<.999999999)){
            normal=scale(normal,.999999/check);
            check=0;
            for(double v:normal){
                require(v==0 || (v>=1e-18 && v<=1));
                check+=k==2?dual(v):v*v*v;
            }
        }
        require(check<.999999999);
        for(int i=0;i<3;i++){
            upper[i]=scale(x[i],(1+1e-12)/dot(x[i],normal));
            for(double t:upper[i])require(t==0 || (t>=1e-20 && t<=4));
            for(int j=0;j<i;j++){
                double e=0;
                for(int h=0;h<3;h++){
                    double d=pow(upper[i][h],q/2)-pow(upper[j][h],q/2);
                    e+=d*d;
                }
                if(e>width){l=j;r=i;width=e;}
            }
        }
    }
};
// Q maps l^q to itself. Verify Q^t (Qh)^(q-1) <= h^(q-1).
static bool bound(const M& Q){
    V h={1,1,1};
    for(;;){
        V lhs{},v{},rhs{};
        for(int i=0;i<3;i++){
            double t=dot(Q[i],h);
            v[i]=asymmetric?t*sqrt(t):t;
            rhs[i]=asymmetric?h[i]*sqrt(h[i]):h[i];
        }
        for(int i=0;i<3;i++)
            for(int j=0;j<3;j++)lhs[j]+=Q[i][j]*v[i];
        if(lhs[0]<.999999999*rhs[0] && lhs[1]<.999999999*rhs[1] &&
           lhs[2]<.999999999*rhs[2])return true;
        if(!(dot(lhs,h)<.99999999*dot(rhs,h)))return false;
        double best=max({lhs[0],lhs[1],lhs[2]});
        for(int i=0;i<3;i++){
            double u=max(1e-24,lhs[i]/best);
            h[i]=asymmetric?cbrt(u*u):u;
            require(h[i]>1e-26 && h[i]<=2);
        }
    }
}
static bool interior(const array<Cone,3>& c){
    for(auto x:c[0].upper){
        array<M,9> B{};
        for(int i=0;i<3;i++)for(int j=0;j<9;j++)
            for(int k=0;k<3;k++)for(int l=0;l<3;l++)
                B[j][k][l]+=x[i]*A[9*i+j][k][l];
        for(auto y:c[1].upper){
            array<M,3> C{};
            for(int i=0;i<3;i++)for(int j=0;j<3;j++)
                for(int k=0;k<3;k++)for(int l=0;l<3;l++)
                    C[j][k][l]+=y[i]*B[3*i+j][k][l];
            for(auto z:c[2].upper){
                M Q{};
                for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)
                    Q[j][k]+=z[i]*C[i][j][k];
                if(!bound(Q))return false;
            }
        }
    }
    return true;
}
static void prove(array<Cone,3>& c){
    ++nodes;
#ifndef LINE_TILT
    if(c[0].zero&&c[1].zero&&c[2].zero){++near0;return;}
#endif
    if(c[0].one&&c[1].one&&c[2].one){++near1;return;}
    if(interior(c)){++bulk;return;}
    int k=0;
    for(int i=1;i<3;i++)if(c[i].width>c[k].width)k=i;
    auto old=c[k];
    V mid{};
    for(int i=0;i<3;i++)mid[i]=(old.rays[old.l][i]+old.rays[old.r][i])/2;
    for(int j:{old.l,old.r}){
        M x=old.rays;x[j]=mid;
        c[k]=Cone(x,k);
        prove(c);
    }
    c[k]=old;
}
int main(){
    require(numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST);
    M m={V{1,0,0},V{0,1,0},V{0,0,1}};
    for(int i=0;i<5;i++){
        for(auto& Q:A)for(auto& row:Q)for(auto& t:row){
            long long a;
            require(bool(cin>>a) && a>=0 && a<10000000000000LL);
            t=a*1.000000000001e-12;
        }
        asymmetric=i>=3;
        nodes=bulk=near0=near1=0;
        array<Cone,3> c={Cone(m,0),Cone(m,1),Cone(m,2)};
        prove(c);
        require(nodes==2*(bulk+near0+near1)-1);
        cout<<i<<" nodes "<<nodes<<" interior "<<bulk<<" delta "<<near0<<" constant "<<near1<<endl;
    }
}
