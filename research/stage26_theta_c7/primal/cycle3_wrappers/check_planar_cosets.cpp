// Exact two- and three-layer coset decisions. Build with -O3 -std=c++20.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr int max_vertices = 1029;
constexpr int blocks = (max_vertices + 63) / 64;
using Bits = std::array<std::uint64_t, blocks>;
using Row = std::array<int, 7>;
using Syndrome = std::array<int, 4>;
constexpr std::array<Row, 4> planes = {{
    {0,1,2,4,7,14,29}, {0,1,2,4,7,15,29},
    {0,1,2,4,7,15,31}, {0,1,2,7,10,19,31}
}};

void require(bool okay) {
    if (!okay) throw std::runtime_error("certificate check failed");
}

int mod7(int value) {
    int remainder = value % 7;
    return remainder < 0 ? remainder + 7 : remainder;
}

int encode(const Syndrome& s) {
    return ((s[0]*7+s[1])*7+s[2])*7+s[3];
}

std::vector<Row> extra_rows(const Row& plane) {
    // Points 0 and 1 are distinct. Find a third noncollinear point.
    int third = 2;
    while (third < 7) {
        int determinant = (plane[1]/7-plane[0]/7)*(plane[third]%7-plane[0]%7)
                        - (plane[third]/7-plane[0]/7)*(plane[1]%7-plane[0]%7);
        if (mod7(determinant) != 0) break;
        ++third;
    }
    require(third != 7);
    std::vector<int> free;
    for (int i=2; i<7; ++i)
        if (i != third) free.push_back(i);
    std::vector<Row> result;
    for (int id=1; id<2401; ++id) {
        Row e{};
        int digits = id;
        for (int j=3; j>=0; --j) {
            e[free[j]] = digits % 7;
            digits /= 7;
        }
        for (int col : free) {
            if (!e[col]) continue;
            if (e[col] == 1) result.push_back(e);
            break;
        }
    }
    require(result.size() == 400);
    return result;
}

std::array<bool, 2401> forbidden(const Row& plane, const Row& extra) {
    std::array<bool, 2401> result{};
    int zero = 0;
    for (int id=0; id<2187; ++id) {
        int digits=id;
        Syndrome s{};
        for (int j=0; j<7; ++j) {
            int a=digits%3-1;
            digits/=3;
            s[0]+=a; s[1]+=a*(plane[j]/7); s[2]+=a*(plane[j]%7); s[3]+=a*extra[j];
        }
        for (int& x : s) x=mod7(x);
        int q=encode(s);
        result[q]=true;
        zero+=(q==0);
    }
    require(zero==1);
    return result;
}

class CliqueDecision {
    std::vector<Bits> neighbors;
    int words, target;
    bool search(Bits choices, int size) const {
        if (size == target) return true;
        // Greedily partition the choices into sets of mutually incompatible vertices.
        std::array<short,max_vertices> ordered{}, color_bound{};
        Bits remaining=choices;
        int length=0, colors=0;
        for (;;) {
            int first=0;
            while (first<words && remaining[first]==0) ++first;
            if (first==words) break;
            ++colors;
            Bits same_color=remaining;
            for (int j=first; j<words; ++j) {
                while (same_color[j]) {
                    int bit=std::countr_zero(same_color[j]);
                    int v=64*j+bit;
                    ordered[length]=v; color_bound[length++]=colors;
                    auto mask=std::uint64_t(1)<<bit;
                    remaining[j]^=mask; same_color[j]^=mask;
                    for (int k=j; k<words; ++k) same_color[k]&=~neighbors[v][k];
                }
            }
        }
        for (int i=length-1; i>=0; --i) {
            if (size+color_bound[i]<target) return false;
            int v=ordered[i];
            Bits child{};
            for (int j=0; j<words; ++j) child[j]=choices[j]&neighbors[v][j];
            if (search(child,size+1)) return true;
            choices[v/64]^=std::uint64_t(1)<<(v%64);
        }
        return false;
    }
public:
    CliqueDecision(const std::vector<int>& active,
                   const std::vector<std::vector<short>>& difference,
                   const std::array<bool,2401>& bad, int goal)
        : neighbors(active.size()), words((active.size()+63)/64), target(goal) {
        for (int i=0; i<int(active.size()); ++i)
            for (int j=0; j<int(active.size()); ++j)
                if (!bad[difference[active[i]][active[j]]])
                    neighbors[i][j/64]|=std::uint64_t(1)<<(j%64);
    }
    bool anchored() const {
        Bits initial{};
        for (int i=0; i<int(neighbors.size()); ++i) initial[i/64]|=std::uint64_t(1)<<(i%64);
        return search(initial,1);
    }
};

class Layers {
    std::vector<std::vector<short>> difference;
public:
    explicit Layers(const std::vector<int>& selected) {
        std::vector<Syndrome> vertices;
        for (int s : selected)
            for (int j=0; j<343; ++j) vertices.push_back({s,j/49,j/7%7,j%7});
        difference.assign(vertices.size(), std::vector<short>(vertices.size()));
        for (int i=0; i<int(vertices.size()); ++i) for (int j=0; j<int(vertices.size()); ++j) {
            Syndrome d{};
            for (int k=0; k<4; ++k) d[k]=mod7(vertices[i][k]-vertices[j][k]);
            difference[i][j]=encode(d);
        }
    }
    bool admits(const std::array<bool,2401>& bad, int layer, int target) const {
        std::vector<int> active;
        for (int v=0; v<int(difference.size()); ++v)
            if (!bad[difference[343*layer][v]]) active.push_back(v);
        // Relabel by decreasing degree in the root neighborhood, to tighten coloring.
        std::vector<std::pair<int,int>> order;
        for (int v : active) {
            int degree=0;
            for (int w : active) degree+=!bad[difference[v][w]];
            order.emplace_back(-degree,v);
        }
        std::sort(order.begin(),order.end());
        for (int i=0; i<int(active.size()); ++i) active[i]=order[i].second;
        return CliqueDecision(active,difference,bad,target).anchored();
    }
};
}

int main() {
    Layers two({0,3});
    std::array<std::vector<int>,4> ten;
    int nine=0;
    for (int family=0; family<4; ++family) {
        auto rows=extra_rows(planes[family]);
        for (int index=0; index<400; ++index) {
            auto bad=forbidden(planes[family],rows[index]);
            require(!two.admits(bad,0,11));
            if (two.admits(bad,0,10)) ten[family].push_back(index);
            if (two.admits(bad,0,9)) ++nine;
        }
    }
    std::array<std::vector<int>,4> expected = {{{8},{25},{},{0,8,253}}};
    require(ten==expected && nine==44);
    int checks=0;
    for (int third : {1,4,5}) {
        Layers three({0,3,third});
        for (int family=0; family<4; ++family) {
            auto rows=extra_rows(planes[family]);
            for (int index : ten[family]) {
                auto bad=forbidden(planes[family],rows[index]);
                for (int root=0; root<3; ++root) {
                    require(!three.admits(bad,root,11));
                    ++checks;
                }
            }
        }
    }
    std::cout<<"Two layers: 1600 checked, 0 admit 11, 5 admit 10, 44 admit 9.\n";
    std::cout<<"Three layers over the five 10-coset quotients: "<<checks<<" anchored tests, 0 admit 11.\n";
}
