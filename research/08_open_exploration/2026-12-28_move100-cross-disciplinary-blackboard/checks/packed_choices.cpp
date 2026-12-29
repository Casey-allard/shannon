#include <array>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>

#include <vector>

// Exact C5^4 closed-box conflict and incremental independent-set filter.
// A box is {base_i, base_i+1} in every coordinate. Two words share a box
// exactly when each coordinate differs by -1, 0, or +1 modulo 5.
namespace {
constexpr int N = 625, DIM = 4, WORDS = (N + 63) / 64;
using Bits = std::array<std::uint64_t, WORDS>;
using Graph = std::array<Bits, N>;
using Word = std::array<int, DIM>;

int encode(const Word& w) { return ((w[0] * 5 + w[1]) * 5 + w[2]) * 5 + w[3]; }
Word decode(int x) {
  Word w{};
  for (int i = DIM - 1; i >= 0; --i) { w[i] = x % 5; x /= 5; }
  return w;
}
void set(Bits& b, int i) { b[i >> 6] |= std::uint64_t{1} << (i & 63); }
bool has(const Bits& b, int i) { return (b[i >> 6] >> (i & 63)) & 1U; }

Graph from_closed_boxes() {
  Graph g{};
  for (int base = 0; base < N; ++base) {
    const Word a = decode(base);
    std::array<int, 16> box{};
    for (int bits = 0; bits < 16; ++bits) {
      Word w{};
      for (int d = 0; d < DIM; ++d) w[d] = (a[d] + ((bits >> d) & 1)) % 5;
      box[bits] = encode(w);
    }
    for (int x : box) for (int y : box) set(g[x], y);
  }
  return g;
}

Graph from_ternary_shifts() {
  Graph g{};
  for (int x = 0; x < N; ++x) {
    const Word a = decode(x);
    for (int code = 0; code < 81; ++code) {
      int q = code;
      Word w{};
      for (int d = DIM - 1; d >= 0; --d) {
        const int shift = q % 3 - 1; q /= 3;
        w[d] = (a[d] + shift + 5) % 5;
      }
      set(g[x], encode(w));
    }
  }
  return g;
}

std::uint64_t weight(int x, int b) {
  const Word w = decode(x);
  int k = 0;
  for (int v : w) if (v == 2 || v == 3) ++k;
  std::uint64_t z = 1;
  while (k--) z *= static_cast<std::uint64_t>(b);
  return z;
}
struct Trace { std::vector<int> chosen; std::uint64_t sum = 0; };

using Sparse = std::array<std::array<std::uint16_t, 81>, N>;
Trace run_packed(const Graph& g, int b, int start) {
  Bits blocked{}; Trace t;
  for (int i = 0; i < N; ++i) {
    int x = (i + start) % N;
    if (has(blocked, x)) continue;
    t.chosen.push_back(x); t.sum += weight(x, b);
    for (int j = 0; j < WORDS; ++j) blocked[j] |= g[x][j];
  }
  return t;
}
Trace run_scalar(const Sparse& g, int b, int start) {
  std::array<unsigned char, N> blocked{}; Trace t;
  for (int i = 0; i < N; ++i) {
    int x = (i + start) % N;
    if (blocked[x]) continue;
    t.chosen.push_back(x); t.sum += weight(x, b);
    for (int y : g[x]) blocked[y] = 1;
  }
  return t;
}

template<class F> double timed_ns(F&& f, int reps, std::uint64_t& sink) {
  const auto start = std::chrono::steady_clock::now();
  for (int r = 0; r < reps; ++r) sink += f(r % N);
  const auto end = std::chrono::steady_clock::now();
  return std::chrono::duration<double, std::nano>(end - start).count() / reps;
}
}

int main(int argc, char** argv) {
  const int reps = argc > 1 ? std::max(1, std::atoi(argv[1])) : 2000;
  const Graph box = from_closed_boxes();
  const Graph ternary = from_ternary_shifts();
  Sparse sparse{};
  std::uint64_t edges = 0;
  for (int x = 0; x < N; ++x) {
    if (box[x] != ternary[x]) { std::cerr << "mask mismatch at " << x << '\n'; return 2; }
    int k = 0;
    for (int y = 0; y < N; ++y) if (has(ternary[x], y)) sparse[x].at(k++) = y;
    if (k != 81) return 4;
    for (auto z : box[x]) edges += __builtin_popcountll(z);
  }
  std::cout << "n=" << N << " words=" << WORDS << " directed-mask-ones=" << edges
            << " box_masks_equal_ternary_masks=yes reps=" << reps << '\n';
  for (int b : {2, 3}) {
    for (int r = 0; r < N; ++r) {
      const Trace p = run_packed(box, b, r), s = run_scalar(sparse, b, r);
      if (p.chosen != s.chosen || p.sum != s.sum) return 3;
    }
    const Trace p = run_packed(box, b, 0);
    std::uint64_t sink = 0;
    const double pn = timed_ns([&](int r) { return run_packed(box, b, r).sum; }, reps, sink);
    const double sn = timed_ns([&](int r) { return run_scalar(sparse, b, r).sum; }, reps, sink);
    std::cout << "b=" << b << " start0_selected=" << p.chosen.size() << " exact_weight_sum=" << p.sum
              << " trace_equal=yes packed_ns/trace=" << std::fixed << std::setprecision(1) << pn
              << " scalar_ns/trace=" << sn << " speedup=" << (sn / pn) << " sink=" << sink << '\n';
  }
}
