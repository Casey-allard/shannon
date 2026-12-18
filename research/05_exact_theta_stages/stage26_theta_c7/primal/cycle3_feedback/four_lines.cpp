#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using Integer = __int128_t;
using Small = std::int64_t;
using Counts = std::array<int, 7>;

constexpr Small denominator = 1000000;
constexpr Small edge5 = 618033;
constexpr Small edge7 = 554958;
constexpr Small row5 = denominator + 2 * edge5;
constexpr Small row7 = denominator + 2 * edge7;
constexpr int size = 55;

void require(bool condition, const char* message) {
    if (!condition) throw std::logic_error(message);
}

Integer power(Integer base, int exponent) {
    Integer result = 1;
    for (int i = 0; i < exponent; ++i) result *= base;
    return result;
}

void check_positive_definite(int length, Small edge) {
    // For odd q, C_q and the path on q-1 vertices both have least
    // adjacency eigenvalue -2 cos(pi/q), by the Fourier and sine bases.
    // Sylvester's criterion checks positivity on the path in integers.
    std::array<Integer, 8> path{};
    path[0] = 1;
    path[1] = denominator;
    for (int k = 2; k < length; ++k) {
        path[k] = denominator * path[k - 1] - Integer(edge) * edge * path[k - 2];
        require(path[k] > 0, "nonpositive path minor");
    }
}

struct Minimum {
    Small value = std::numeric_limits<Small>::max();
    Counts histogram{};
    int examined = 0;

    void observe(Small cost, const Counts& counts) {
        ++examined;
        if (cost < value) {
            value = cost;
            histogram = counts;
        }
    }
};

void evaluate(const Counts& n, Minimum& diagonal, Minimum& axis) {
    Counts centered{};
    bool slice_caps = true;
    for (int j = 0; j < 7; ++j) {
        centered[j] = 7 * n[j] - size;
        if (n[j] + n[(j + 1) % 7] > 16) slice_caps = false;
    }
    Small linear_cost = 0, squared_cost = 0;
    for (int j = 0; j < 7; ++j) {
        Small filtered = denominator * centered[j]
                         + edge7 * (centered[(j + 1) % 7] + centered[(j + 6) % 7]);
        linear_cost += centered[j] * filtered;
        squared_cost += filtered * filtered;
    }
    diagonal.observe(squared_cost, n);
    if (slice_caps) axis.observe(linear_cost, n);
}

void enumerate(Counts& n, int index, int remaining, Minimum& diagonal, Minimum& axis) {
    if (index == 7) {
        if (remaining == 0 && n[1] <= n[6]) evaluate(n, diagonal, axis);
        return;
    }
    // A rotation puts a minimum in position zero. Reflection orients its
    // neighbors. Residual rotations may repeat a tuple, which is harmless.
    int minimum = index ? n[0] : 0;
    int maximum = std::min(index ? 16 : size / 7, remaining);
    for (int value = minimum; value <= maximum; ++value) {
        int slots = 6 - index;
        int rest = remaining - value;
        if (rest < slots * (index ? n[0] : value) || rest > slots * 16) continue;
        n[index] = value;
        enumerate(n, index + 1, rest, diagonal, axis);
    }
}

void print_minimum(const char* name, const Minimum& result) {
    std::cout << name << " cases " << result.examined << " minimum " << result.value
              << " attained at";
    for (int count : result.histogram) std::cout << " " << count;
    std::cout << "\n";
}

std::string decimal(Integer value) {
    require(value >= 0, "unexpected negative result");
    std::string digits;
    do {
        digits.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    } while (value);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

int main() {
    check_positive_definite(5, edge5);
    check_positive_definite(7, edge7);
    require(17 * Integer(row7) * row5 * row5 > 175 * power(denominator, 3),
            "single-heptagon cap of 16 did not follow");
    Counts counts{};
    Minimum diagonal, axis;
    enumerate(counts, 0, size, diagonal, axis);
    print_minimum("axis", axis);
    print_minimum("diagonal", diagonal);
    Integer lower = Integer(row5) * row5
                    * (7 * Integer(row7) * row7 * size * size
                       + 2 * Integer(row7) * axis.value + 2 * diagonal.value);
    Integer divisor = 8575 * power(denominator, 4);
    require(lower > size * divisor, "four-line energy failed to exceed 55");
    std::cout << "energy lower bound " << decimal(lower) << "/" << decimal(divisor)
              << "\nexcess numerator " << decimal(lower - size * divisor)
              << "\nalpha(C5^2 x C7^2) <= 54\n";
}
