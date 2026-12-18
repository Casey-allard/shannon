#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>

using Integer = std::int64_t;
using Profile = std::array<int, 7>;
constexpr Integer scale = 1000000;
constexpr Integer weight = 554958;
constexpr Integer cardinality = 55;

struct Minimum {
    Integer count = 0;
    Integer value = std::numeric_limits<Integer>::max();
    Profile witness{};

    void test(Integer candidate, const Profile& profile) {
        ++count;
        if (candidate < value) {
            value = candidate;
            witness = profile;
        }
    }
};

void visit(int position, int remaining, Profile& profile, Minimum& axis, Minimum& diagonal) {
    if (position < 6) {
        int lower = std::max(0, remaining - 16 * (6 - position));
        int upper = std::min(16, remaining);
        for (int entry = lower; entry <= upper; ++entry) {
            profile[position] = entry;
            visit(position + 1, remaining - entry, profile, axis, diagonal);
        }
        return;
    }
    profile[6] = remaining;
    Integer squares = 0, neighbors = 0, distance_two = 0;
    bool axis_allowed = true;
    for (int i = 0; i < 7; ++i) {
        const int current = profile[i], next = profile[(i + 1) % 7];
        squares += current * current;
        neighbors += current * next;
        distance_two += current * profile[(i + 2) % 7];
        axis_allowed = axis_allowed && current + next <= 16;
    }
    if (axis_allowed) {
        Integer numerator = 7 * (scale * squares + 2 * weight * neighbors)
                          - (scale + 2 * weight) * cardinality * cardinality;
        axis.test(numerator, profile);
    }
    Integer zero = scale + 2 * weight;
    Integer numerator = 7 * ((scale*scale + 2*weight*weight) * squares
                           + 4*scale*weight * neighbors + 2*weight*weight * distance_two)
                      - zero*zero * cardinality * cardinality;
    diagonal.test(numerator, profile);
}

int main() {
    Profile profile{};
    Minimum axis, diagonal;
    visit(0, cardinality, profile, axis, diagonal);
    for (const Minimum& result : {axis, diagonal}) {
        std::cout << result.count << ' ' << result.value;
        for (int x : result.witness) std::cout << ' ' << x;
        std::cout << '\n';
    }
}
