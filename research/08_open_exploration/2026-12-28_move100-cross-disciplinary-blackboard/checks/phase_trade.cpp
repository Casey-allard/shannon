// Read the 367 little-endian base-seven words, one integer per line.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Requires assertions
#endif
using namespace std;
using Mask = bitset<367>;
struct Prefix { int x; Mask conflict; };
bool close_words(int x, int y) {
    while (x || y) {
        int d = abs(x%7-y%7);
        if (d>1 && d<6) return false;
        x/=7; y/=7;
    }
    return true;
}
bool exists(const vector<Prefix>& choices, int need, int budget) {
    if (need==1) return !choices.empty();
    vector<Prefix> next;
    next.reserve(choices.size());
    for (int i=0; i+need<=(int)choices.size(); ++i) {
        const auto& p=choices[i];
        int left=budget-int(p.conflict.count());
        next.clear();
        for (int j=i+1;j<(int)choices.size();++j) {
            const auto& q=choices[j];
            auto rest=q.conflict & ~p.conflict;
            if (int(rest.count())<=left && !close_words(p.x,q.x))
                next.push_back({q.x,rest});
        }
        if ((int)next.size()>=need-1 && exists(next,need-1,left)) return true;
    }
    return false;
}
int main(){
    array<int,367> w;
    for(int &x:w) {assert(cin>>x); assert(x>=0 && x<16807);}
    int extra;
    assert(!(cin>>extra));
    for(int i=0;i<367;i++) for(int j=0;j<i;j++) assert(!close_words(w[i],w[j]));
    for(int p=1;p<=2401;p*=7) {
        vector<Prefix> roots;
        for(int x=0;x<2401;x++) {
            Mask hits;
            for(int j=0;j<367;j++)
                if(close_words(x,w[j]%p+w[j]/(7*p)*p)) hits.set(j);
            roots.push_back({x,hits});
        }
        sort(roots.begin(),roots.end(),[](const Prefix& a,const Prefix& b){
            return a.conflict.count()<b.conflict.count();
        });
        assert(roots[0].conflict.count()==6);
        for(auto [need,budget]:{pair{2,6},pair{3,10},pair{4,13},pair{5,17},pair{6,21},pair{7,24}}) {
            auto candidates=roots;
            while(!candidates.empty() && int(candidates.back().conflict.count())>budget)
                candidates.pop_back();
            assert(!exists(candidates,need,budget));
            cout<<p<<" PASS "<<need<<" "<<budget<<endl;
        }
    }
}
