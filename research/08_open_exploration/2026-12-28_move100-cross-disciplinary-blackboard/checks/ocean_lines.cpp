// A line fixes four notes. Delete exactly the old words touching the selected
// lines and seek enough separated replacements to increase total weight.
#include <cstdlib>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <bitset>
using namespace std;
constexpr int N=16807;
using Mask=bitset<367>;
struct Row {int x,p; Mask conflicts;};
int coord[N][5];
bool apart(int x,int y,int d=-1,int e=-1) {
    for(int k=0;k<5;k++)if(k!=d && k!=e) {
        int a=abs(coord[x][k]-coord[y][k]);
        if(2<=a && a<=5)return true;
    }
    return false;
}
bool refill(const vector<int>& cand,int need){
    if(need<=0)return true;
    for(int i=0;i+need<=int(cand.size());i++){
        vector<int> sub;
        for(int j=i+1;j<int(cand.size());j++)if(apart(cand[i],cand[j]))sub.push_back(cand[j]);
        if(refill(sub,need-1)){cout<<" add "<<cand[i];return true;}
    }
    return false;
}
int main(){
    for(int i=0;i<N;i++)for(int k=0,j=i;k<5;k++,j/=7)coord[i][k]=j%7;
    char role;int n,m;
    int cases=0;
    while(cin>>role>>n>>m){
        cases++;
        assert(n>0 && n<=367 && m>=n && m<=N);
        vector<int> S(n), A(m);
        bitset<N> usable;
        for(int& x:S)cin>>x;
        for(int& x:A){cin>>x;usable.set(x);}
        vector<Row>L;
        // Each possible refill belongs to its first blocker. A legal
        // refill must have every blocker among the deleted words.
        vector<vector<Row>> buckets(n);
        auto make=[&](int x,int p){
            Mask b;
            for(int j=0;j<n;j++)if(!apart(x,S[j],p))b.set(j);
            assert(b.any());
            return Row{x,p,b};
        };
        for(int x:A){
            auto r=make(x,-1);
            for(int j=0;j<n;j++)if(r.conflicts[j]){buckets[j].push_back(r);break;}
            for(int k=0,t=1;k<5;k++,t*=7)if(!coord[x][k]){
                int l=1;
                while(l<7 && usable[x+t*l])l++;
                if(l==7)L.push_back(make(x,k));
            }
        }
        int tested=0;
        for(int i=0;i<int(L.size());i++)for(int j=0;j<=i;j++){
            auto a=L[i],b=L[j];
            if(i!=j && !apart(a.x,b.x,a.p,b.p))continue;
            tested++;
            Mask M=a.conflicts|b.conflicts;
            vector<int> cand;
            for(int k=0;k<n;k++)if(M[k])for(auto &r:buckets[k])
                if((r.conflicts&~M).none() && apart(r.x,a.x,a.p) && apart(r.x,b.x,b.p))
                    cand.push_back(r.x);
            // A free note is worth t. For t in (3, 3.5), one line
            // saves three full words and two lines save six.
            if(refill(cand,int(M.count())-(i==j?3:6))){
                cout<<" HIT "<<role<<" "<<a.x<<" "<<a.p<<" "<<b.x<<" "<<b.p<<endl;return 1;
            }
        }
        cout<<role<<" "<<n<<" "<<m<<" "<<L.size()<<" "<<tested<<endl;
    }
    assert(cin.eof() && cases==28);
}
