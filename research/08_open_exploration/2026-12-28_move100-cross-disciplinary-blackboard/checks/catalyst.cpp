// Input from catalyst.py. Bits 7*x+y encode square positions.
#include <cstdlib>
#include <iostream>
using Mask = unsigned long long;
constexpr Mask full = (1ULL << 49) - 1;
constexpr int order[] = {0, 2, 4, 5, 3, 1, 6};
Mask square, allowed[49], used[7];
int counts[7];

bool extend(int k, Mask available, int remaining) {
    if (!remaining) {
        if (k == 6) return true;
        int v = order[k + 1];
        Mask next = k < 2 ? square : full;
        for (int i = 0; i <= k; ++i) {
            int d = std::abs(v - order[i]);
            if (d >= 2 && d <= 5)
                for (Mask a = used[order[i]]; a; a &= a - 1)
                    next &= allowed[__builtin_ctzll(a)];
        }
        return extend(k + 1, next, counts[v]);
    }
    int u = order[k];
    while (__builtin_popcountll(available) >= remaining) {
        Mask bit = available & -available;
        available -= bit;
        used[u] |= bit;
        if (extend(k, available & allowed[__builtin_ctzll(bit)], remaining - 1))
            return true;
        used[u] ^= bit;
    }
    return false;
}

int main() {
    for (int i = 0; i < 49; ++i)
        for (int j = 0; j < 49; ++j) {
            int x = std::abs(i / 7 - j / 7), y = std::abs(i % 7 - j % 7);
            if ((x >= 2 && x <= 5) || (y >= 2 && y <= 5))
                allowed[i] |= 1ULL << j;
        }
    while (std::cin >> square) {
        for (int &a : counts)
            if (!(std::cin >> a)) return 1;
        for (Mask &a : used) a = 0;
        std::cout << extend(0, square, counts[order[0]]) << '\n';
    }
}
