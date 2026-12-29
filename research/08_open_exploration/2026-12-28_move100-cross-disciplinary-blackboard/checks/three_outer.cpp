// g++ -std=c++17 -O3. Read the exact outward table from three_weights.py.
// Enumerate maximal cliques in the graph of separated partial patterns.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_set>
#include <vector>

#ifdef NDEBUG
#error Assertions required
#endif

using Wide = __uint128_t;
using Bits = std::bitset<216>;
using Word = std::uint64_t;
constexpr Word scale = 100000000000ULL;
constexpr Wide one = Wide(scale) * scale * scale;
struct Hash {
    std::size_t operator()(Wide x) const {
        return Word(x >> 64) * 13804153ULL ^ Word(x) * 170459412379ULL;
    }
};

Bits adjacent[216];
Wide term[216];
std::unordered_set<Wide, Hash> polynomials;
Word total = 0;

void enumerate(Bits candidates, Bits excluded, Wide polynomial, int depth) {
    if (candidates.none()) {
        if (excluded.none()) {
            ++total;
            polynomials.insert(polynomial);
        }
        return;
    }
    Bits both = candidates | excluded;
    int fewest = 217, pivot = 0;
    for (int i = both._Find_first(); i < 216; i = both._Find_next(i)) {
        int size = (candidates & ~adjacent[i]).count();
        if (size < fewest) {
            fewest = size;
            pivot = i;
            if (!fewest) return;
        }
    }
    Bits branch = candidates & ~adjacent[pivot];
    for (int i = branch._Find_first(); i < 216; i = branch._Find_next(i)) {
        // Each pattern consumes at least 8 of the 125 cyclic box outputs.
        assert(depth < 15);
        enumerate(candidates & adjacent[i], excluded & adjacent[i],
                  polynomial + term[i], depth + 1);
        candidates.reset(i);
        excluded.set(i);
    }
}

using Weights = std::array<Word, 3>;
Weights price[115];
struct Range { int first, last; };
using Region = std::array<Range, 3>;

void verify(Region region, const std::vector<Wide>& list) {
    std::array<Weights, 3> upper{};
    int split = 0, length = 1;
    for (int i = 0; i < 3; ++i) {
        auto [lo, hi] = region[i];
        if (hi - lo > length) {
            length = hi - lo;
            split = i;
        }
        for (int n = lo; n < hi; ++n)
            for (int j = 0; j < 3; ++j)
                upper[i][j] = std::max(upper[i][j], price[n][j]);
    }
    Wide value[27];
    for (int i = 0; i < 27; ++i)
        value[i] = Wide(upper[0][i / 9]) * upper[1][i / 3 % 3] * upper[2][i % 3];
    std::vector<Wide> unresolved;
    for (Wide poly : list) {
        Wide sum = 0;
        for (int i = 0; i < 27; ++i)
            sum += value[i] * ((poly >> (4 * i)) & 15);
        if (sum > one) unresolved.push_back(poly);
    }
    if (unresolved.empty()) return;
    assert(length > 1);
    Region other = region;
    int mid = region[split].first + length / 2;
    region[split].last = other[split].first = mid;
    verify(region, unresolved);
    verify(other, unresolved);
}

int main() {
    for (auto& row : price) {
        std::cin >> row[0] >> row[1];
        assert(std::cin && row[0] && row[1] && row[0] < scale && row[1] < scale);
        row[2] = scale;
    }
    std::string extra;
    assert(!(std::cin >> extra));
    for (int i = 0; i < 216; ++i) {
        int index = 0;
        for (int p : {1, 6, 36}) {
            int x = i / p % 6;
            index = index * 3 + (x == 5 ? 2 : (x == 2 || x == 3 ? 0 : 1));
            for (int j = 0; j < 216; ++j) {
                int y = j / p % 6;
                int d = std::abs(x - y);
                if (x != 5 && y != 5 && (d == 2 || d == 3)) adjacent[i].set(j);
            }
        }
        term[i] = Wide(1) << (4 * index);
    }
    enumerate(~Bits(), Bits(), 0, 0);
    assert(total == 167089496 && polynomials.size() == 21167);
    Region all = {{{0,115},{0,115},{0,115}}};
    verify(all, std::vector<Wide>(polynomials.begin(), polynomials.end()));
    std::cout << "PASS " << total << " maximal families and "
              << polynomials.size() << " weight polynomials\n";
}
