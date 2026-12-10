// Independently enumerate every opposite ten-code pair and its downhill plane.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>

using Mask = std::uint64_t;
using Triple = std::array<int, 3>;
constexpr int side = 7;
constexpr int sites = side * side;
constexpr Mask square_mask = (Mask{1} << sites) - 1;

int site(int row, int column) { return side * row + column; }
Mask bit(int i) { return Mask{1} << i; }
int count(Mask mask) { return __builtin_popcountll(mask); }
int distance7(int a, int b) {
    const int difference = std::abs(a - b);
    return std::min(difference, side - difference);
}
bool confusable(int a, int b) {
    return distance7(a / side, b / side) <= 1 && distance7(a % side, b % side) <= 1;
}

int rotate_row(int mask) { return ((mask << 1) & 127) | (mask >> 6); }
int row_neighborhood(int mask) {
    return mask | rotate_row(mask) | (mask >> 1) | ((mask & 1) << 6);
}

void enumerate_rows(int row, int previous, int first, Mask code,
                    const std::array<std::vector<int>, 3>& choices,
                    std::set<Mask>& codes) {
    // The unique deficient edge is between rows zero and one.
    constexpr int row_sizes[side] = {1, 1, 2, 1, 2, 1, 2};
    if (row == side) {
        if (row_neighborhood(previous) & first) return;
        for (int shift = 0; shift < side; ++shift) {
            codes.insert(code);
            code = ((code << side) & square_mask) | (code >> (sites - side));
        }
        return;
    }
    for (int mask : choices[row_sizes[row]]) {
        if ((mask & row_neighborhood(previous)) == 0) {
            enumerate_rows(row + 1, mask, row == 0 ? mask : first,
                           code | (Mask(mask) << (side * row)), choices, codes);
        }
    }
}

std::vector<Mask> all_codes() {
    std::array<std::vector<int>, 3> choices;
    for (int mask = 1; mask < 128; ++mask) {
        if (count(mask) <= 2 && (mask & rotate_row(mask)) == 0) {
            choices[count(mask)].push_back(mask);
        }
    }
    std::set<Mask> codes;
    enumerate_rows(0, 0, 0, 0, choices, codes);
    assert(codes.size() == 980);
    return {codes.begin(), codes.end()};
}

std::vector<int> phase_labels(const std::vector<Mask>& codes) {
    std::vector<int> parents(codes.size());
    for (unsigned i = 0; i < codes.size(); ++i) parents[i] = i;
    auto root = [&](int i) {
        while (parents[i] != i) i = parents[i];
        return i;
    };
    int edges = 0;
    for (unsigned i = 0; i < codes.size(); ++i) {
        for (unsigned j = 0; j < i; ++j) {
            if (count(codes[i] & codes[j]) == 9) {
                parents[root(i)] = root(j);
                ++edges;
            }
        }
    }
    for (int& p : parents) p = root(p);
    assert(edges == 2156 && std::set<int>(parents.begin(), parents.end()).size() == 2);
    return parents;
}

int gram(const Triple& p, const Triple& q) {
    constexpr int coefficients[3] = {1, -2, 1};
    int value = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            value += coefficients[i] * coefficients[j] * confusable(p[i], q[j]);
        }
    }
    return value;
}

void check_mixed_supports(const std::vector<Mask>& codes, const std::vector<int>& phase) {
    std::vector<Triple> triples;
    std::vector<Mask> supports;
    for (int a = 0; a < sites; ++a) {
        for (int b = 0; b < sites; ++b) {
            for (int c = a + 1; c < sites; ++c) {
                if (confusable(a, b) && confusable(b, c) && !confusable(a, c)) {
                    triples.push_back({a, b, c});
                    supports.push_back(bit(a) | bit(b) | bit(c));
                    assert(gram(triples.back(), triples.back()) == -2);
                }
            }
        }
    }
    assert(triples.size() == 784);
    std::vector<std::vector<bool>> negative_plane(triples.size());
    for (unsigned i = 0; i < triples.size(); ++i) {
        for (unsigned j = 0; j < i; ++j) {
            negative_plane[i].push_back(std::abs(gram(triples[i], triples[j])) <= 1);
        }
    }

    int opposite_pairs = 0;
    for (unsigned i = 0; i < codes.size(); ++i) {
        for (unsigned j = 0; j < i; ++j) {
            if (phase[i] == phase[j]) continue;
            const Mask allowed = codes[i] | codes[j];
            std::vector<unsigned> previous;
            bool found = false;
            for (unsigned k = 0; k < triples.size() && !found; ++k) {
                if ((supports[k] & allowed) != supports[k]) continue;
                for (unsigned other : previous) {
                    if (negative_plane[k][other]) {
                        found = true;
                        break;
                    }
                }
                previous.push_back(k);
            }
            assert(found);
            ++opposite_pairs;
        }
    }
    assert(opposite_pairs == 240100);
    std::cout << "980 codes, 2156 swap edges, 784 induced paths, 240100 opposite pairs checked.\n";
}

void check_vacancy_path(const std::vector<Mask>& codes, const std::vector<int>& phase) {
    Mask start = 0;
    for (int i : {site(0,0), site(0,2), site(1,4), site(2,0), site(2,2),
                  site(3,5), site(4,1), site(4,3), site(5,6), site(6,4)}) start |= bit(i);
    Mask code = start ^ bit(site(3,5));
    const std::array<std::array<int, 2>, 3> moves = {{
        {site(5,6), site(4,6)}, {site(6,4), site(6,5)}, {site(4,3), site(5,3)}
    }};
    for (auto move : moves) {
        int from = move[0], to = move[1];
        assert((code & bit(from)) && !(code & bit(to)) && confusable(from, to));
        code ^= bit(from);
        for (int i = 0; i < sites; ++i) {
            if (code & bit(i)) assert(!confusable(i, from) && !confusable(i, to));
        }
        code |= bit(to);
        assert(count(code) == 9);
    }
    const Mask finish = code | bit(site(3,4));
    auto a = std::find(codes.begin(), codes.end(), start);
    auto b = std::find(codes.begin(), codes.end(), finish);
    assert(a != codes.end() && b != codes.end());
    assert(phase[a - codes.begin()] != phase[b - codes.begin()]);
    std::cout << "Three one-word vacancy slides reach the opposite phase.\n";
}

int main() {
    const auto codes = all_codes();
    const auto phase = phase_labels(codes);
    check_mixed_supports(codes, phase);
    check_vacancy_path(codes, phase);
}
