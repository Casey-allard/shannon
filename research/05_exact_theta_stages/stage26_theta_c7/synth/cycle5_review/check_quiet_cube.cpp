// Independent exhaustive upper certificate for the quiet three-use problem at 9/16.
// Anchor a largest slice and try every possible cyclic size profile of total 27.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using Mask = std::uint64_t;
using Profile = std::array<int, 7>;

class QuietCube {
    std::array<std::vector<std::pair<int, int>>, 343> neighbors;
    std::array<int, 343> load{};
    std::array<std::vector<Mask>, 10> anchors;
    std::vector<std::array<int, 49>> square_symmetries;
    std::uint64_t starts = 0;
    int profiles = 0;

    static int weight(int x, int y) {
        int diff = (x - y + 7) % 7;
        if (diff == 0) return 16;
        return diff == 1 || diff == 6 ? 9 : 0;
    }

    void shift_load(int word, int sign) {
        for (auto [observer, amount] : neighbors[word]) load[observer] += sign * amount;
    }

    bool fits(int word) const {
        for (auto [observer, amount] : neighbors[word])
            if (load[observer] + amount > 4096) return false;
        return true;
    }

    bool canonical_anchor(Mask mask) const {
        for (const auto &perm : square_symmetries) {
            Mask image = 0;
            for (Mask rest = mask; rest; rest &= rest - 1)
                image |= Mask(1) << perm[__builtin_ctzll(rest)];
            if (image < mask) return false;
        }
        return true;
    }

    // Test the square in one cube slice. The central plane sees 16 times
    // its square loads, and the two neighboring planes see 9 times those.
    void collect_anchors(int start, Mask mask, int size) {
        if (size >= 4 && canonical_anchor(mask)) anchors[size].push_back(mask);
        if (size == 9) return;
        for (int point = start; point < 49; ++point) {
            if (!fits(point)) continue;
            shift_load(point, 1);
            collect_anchors(point + 1, mask | (Mask(1) << point), size + 1);
            shift_load(point, -1);
        }
    }

    static bool canonical_profile(const Profile &sizes) {
        for (int start = 0; start < 7; ++start) {
            for (int step : {1, 6}) {
                Profile image{};
                for (int i = 0; i < 7; ++i) image[i] = sizes[(start + i*step) % 7];
                if (image > sizes) return false;
            }
        }
        return true;
    }

    // Build one slice by increasing labels. The only geometric pruning is an
    // actual overloaded observer after adding the proposed word.
    bool complete(const Profile &sizes, int slice, int need, Mask available) {
        if (need == 0) {
            if (slice == 6) return true;
            Mask next = 0;
            for (int j = 0; j < 49; ++j)
                if (fits(49*(slice+1) + j)) next |= Mask(1) << j;
            return complete(sizes, slice+1, sizes[slice+1], next);
        }
        while (__builtin_popcountll(available) >= need) {
            int j = __builtin_ctzll(available);
            available &= available-1;
            int word = 49*slice + j;
            if (!fits(word)) continue;
            shift_load(word, 1);
            bool found = complete(sizes, slice, need-1, available);
            shift_load(word, -1);
            if (found) return true;
        }
        return false;
    }

    void visit_profiles(Profile &sizes, int pos, int left) {
        if (pos == 7) {
            if (left || sizes[0]+sizes[6] > 10 || !canonical_profile(sizes)) return;
            ++profiles;
            for (Mask mask : anchors[sizes[0]]) {
                ++starts;
                for (Mask rest = mask; rest; rest &= rest-1) shift_load(__builtin_ctzll(rest), 1);
                if (complete(sizes, 0, 0, 0)) throw std::runtime_error("27-word completion");
                for (Mask rest = mask; rest; rest &= rest-1) shift_load(__builtin_ctzll(rest), -1);
            }
            return;
        }
        for (int size = 0; size <= std::min(8, left); ++size) {
            if (left-size > 8*(6-pos) || (pos && sizes[pos-1]+size > 10)) continue;
            sizes[pos] = size;
            visit_profiles(sizes, pos+1, left-size);
        }
    }

public:
    void run() {
        for (int x = 0; x < 343; ++x) {
            for (int y = 0; y < 343; ++y) {
                int w = weight(x/49, y/49)*weight(x/7%7, y/7%7)*weight(x%7, y%7);
                if (w) neighbors[x].emplace_back(y, w);
            }
        }
        for (int sx : {1, 6}) for (int sy : {1, 6})
            for (int dx = 0; dx < 7; ++dx) for (int dy = 0; dy < 7; ++dy)
                for (bool swap : {false, true}) {
                    std::array<int, 49> perm{};
                    for (int i = 0; i < 49; ++i) {
                        int x = (sx*(i/7) + dx)%7, y = (sy*(i%7) + dy)%7;
                        perm[i] = swap ? 7*y+x : 7*x+y;
                    }
                    square_symmetries.push_back(perm);
                }
        collect_anchors(0, 0, 0);
        if (!anchors[9].empty()) throw std::runtime_error("quiet square has size nine");
        for (int size = 4; size <= 9; ++size)
            std::cout << "size " << size << ", square orbits " << anchors[size].size() << '\n';
        // Adjacent slices project injectively to an ordinary independent
        // square code. Its size is at most floor(theta(C7)^2) = 10.
        Profile sizes{};
        visit_profiles(sizes, 0, 27);
        if (profiles != 2349 || starts != 141008) throw std::runtime_error("coverage mismatch");
        std::cout << profiles << " size profiles, " << starts << " starting states, zero completions.\n";
    }
};

int main() {
    QuietCube search;
    search.run();
}
