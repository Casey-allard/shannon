// Exhaust all continuations of prescribed consecutive quiet-cube slices.
// Input per seed: pinned_count, that many 49-bit masks, then seven slice sizes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using Mask = std::uint64_t;

struct Entry {
    int observer;
    int weight;
};

struct CubeSearch {
    std::array<std::array<Entry, 27>, 343> entries{};
    std::array<int, 343> load{};
    std::array<Mask, 7> slices{};
    std::array<int, 7> sizes{};
    std::uint64_t complete_row_states = 0;

    CubeSearch() {
        for (int i = 0; i < 343; ++i) {
            int count = 0;
            for (int x = -1; x <= 1; ++x) {
                for (int y = -1; y <= 1; ++y) {
                    for (int z = -1; z <= 1; ++z) {
                        const int a = (i/49 + x + 7) % 7;
                        const int b = (i/7%7 + y + 7) % 7;
                        const int c = (i%7 + z + 7) % 7;
                        const int weight = (x ? 9 : 16) * (y ? 9 : 16) * (z ? 9 : 16);
                        entries[i][count++] = {49*a + 7*b + c, weight};
                    }
                }
            }
        }
    }

    bool fits(int word) const {
        for (const auto &entry : entries[word]) {
            if (load[entry.observer] + entry.weight > 4096) return false;
        }
        return true;
    }

    void adjust(int word, int sign) {
        for (const auto &entry : entries[word]) load[entry.observer] += sign * entry.weight;
    }

    bool extend_slice(int index) {
        ++complete_row_states;
        if (index == 7) return true;
        Mask candidates = 0;
        for (int j = 0; j < 49; ++j) {
            if (fits(49*index + j)) candidates |= Mask{1} << j;
        }
        return choose_words(index, candidates, sizes[index]);
    }

    bool choose_words(int index, Mask candidates, int needed) {
        if (!needed) return extend_slice(index + 1);
        while (__builtin_popcountll(candidates) >= needed) {
            const int j = __builtin_ctzll(candidates);
            const Mask bit = Mask{1} << j;
            candidates ^= bit;
            const int word = 49*index + j;
            if (!fits(word)) continue;
            slices[index] |= bit;
            adjust(word, 1);
            if (choose_words(index, candidates, needed - 1)) return true;
            adjust(word, -1);
            slices[index] ^= bit;
        }
        return false;
    }

    bool read_and_extend(int pinned) {
        if (pinned < 1 || pinned > 7) throw std::runtime_error("invalid pinned count");
        load.fill(0);
        slices.fill(0);
        for (int i = 0; i < pinned; ++i) {
            if (!(std::cin >> slices[i]) || (slices[i] >> 49))
                throw std::runtime_error("invalid slice mask");
        }
        for (int &size : sizes) {
            if (!(std::cin >> size) || size < 0 || size > 49)
                throw std::runtime_error("invalid slice size");
        }
        for (int i = 0; i < pinned; ++i) {
            if (__builtin_popcountll(slices[i]) != sizes[i])
                throw std::runtime_error("wrong prescribed size");
            for (int j = 0; j < 49; ++j) {
                if (slices[i] >> j & 1) adjust(49*i + j, 1);
            }
        }
        if (*std::max_element(load.begin(), load.end()) > 4096)
            throw std::runtime_error("nonquiet seed");
        return extend_slice(pinned);
    }
};

int main() {
    CubeSearch search;
    int pinned;
    int inputs = 0;
    while (std::cin >> pinned) {
        ++inputs;
        if (search.read_and_extend(pinned)) {
            std::cout << "completion";
            for (Mask slice : search.slices) std::cout << ' ' << slice;
            std::cout << '\n';
            return 1;
        }
    }
    if (!std::cin.eof()) throw std::runtime_error("invalid input");
    std::cout << "inputs=" << inputs << " complete_row_states=" << search.complete_row_states
              << " completions=0\n";
}
