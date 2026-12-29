// Wick accelerator. Unresolved cases go to the LP in asymmetric.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Mask = unsigned __int128;
using Row = array<int, 18>;
using Point = array<int, 3>;
int lee(int a) {
  a = abs(a) % 7;
  return min(a, 7 - a);
}
bool A(int a, int b) { return max({lee(b), lee(a + b), lee(a - b)}) <= 2; }
int dot2(int a, int b, int x) { return a * (x / 7) + b * (x % 7); }
int dp[49][49];
vector<Point> differences;
int centered[7];
bool check(const Row &h) {
  Mask match[3][49] = {};
  int i = 0;
  for (int a = -2; a <= 2; ++a)
    for (int b = -2; b <= 2; ++b)
      for (int c = -2; c <= 2; ++c) {
        for (int j = 0; j < 3; ++j) {
          int r = 2 * j;
          int u = a * h[r] + b * h[6 + r] + c * h[12 + r];
          int v = a * h[r + 1] + b * h[7 + r] + c * h[13 + r];
          for (int z = 0; z < 49; ++z)
            if (A(z / 7 - u, z % 7 - v))
              match[j][z] |= Mask(1) << i;
        }
        ++i;
      }
  assert((match[0][0] & match[1][0] & match[2][0]) == (Mask(1) << 62));
  vector<Point> L, E;
  for (int a = 0; a <= 27; ++a)
    if (a <= 3 || a >= 7)
      for (int b = 0; b < 49; ++b) {
        if (!a && b > 27)
          break;
        if (!a && b > 3 && b < 7)
          continue;
        auto pair_mask = match[0][a] & match[1][b];
        for (int c = 0; c < 49; ++c) {
          if (!a && !b && c > 27)
            break;
          if (!a && !b && c > 3 && c < 7)
            continue;
          if (!(pair_mask & match[2][c]))
            L.push_back({a, b, c});
        }
      }
  for (auto x : differences) {
    bool ok = true;
    for (int r = 0; r < 18; r += 6) {
      int d = 0;
      for (int j = 0; j < 3; ++j)
        d += dot2(h[r + 2 * j], h[r + 2 * j + 1], x[j]);
      if (lee(d) > 1) {
        ok = false;
        break;
      }
    }
    if (ok)
      E.push_back(x);
  }
  if (E.empty())
    return false;
  int n = E.size(), m = L.size();
  vector<int> val(m * n);
  vector<float> mat(m * n), y(n, 0);
  for (int k = 0; k < m; ++k) {
    auto x = L[k];
    for (int j = 0; j < n; ++j) {
      auto d = E[j];
      int a = (dp[x[0]][d[0]] + dp[x[1]][d[1]] + dp[x[2]][d[2]]) % 7;
      val[k * n + j] = centered[a];
      mat[k * n + j] = centered[a] * 1.e-6f;
    }
  }
  // Proposals only. Exact integer test on every pass.
  for (int pass = 0; pass < 50; ++pass) {
    for (int k = 0; k < m; ++k) {
      const float *v = &mat[k * n];
      float s = 0;
#pragma omp simd reduction(+ : s)
      for (int j = 0; j < n; ++j)
        s += y[j] * v[j];
      if (s < 1) {
        float step = (1 - s) * 2.f / n;
#pragma omp simd
        for (int j = 0; j < n; ++j)
          y[j] += step * v[j];
      }
    }
    vector<long long> z(n);
    long long norm = 0;
    for (int j = 0; j < n; ++j) {
      if (!isfinite(y[j]) || abs(y[j]) > 100)
        return false;
      z[j] = llround(y[j] * 1.e6);
      norm += abs(z[j]);
    }
    if (norm > 1000000000000LL)
      return false;
    bool ok = true;
    for (int k = 0; k < m; ++k) {
      long long s = 0;
      for (int j = 0; j < n; ++j)
        s += z[j] * val[k * n + j];
      if (s <= 3 * norm) {
        ok = false;
        break;
      }
    }
    if (ok)
      return true;
  }
  return false;
}
int main() {
  for (auto &x : centered) {
    cin >> x;
    assert(cin && abs(x) <= 1100000);
  }
  for (int a = 0; a < 49; ++a)
    for (int b = 0; b < 49; ++b)
      dp[a][b] = dot2(a / 7, a % 7, b) % 7;
  for (int i = 1; i < 117649; ++i) {
    Point x{i / 2401, i / 49 % 49, i % 49};
    int weight = 0, neg = 0;
    bool ok = true;
    for (auto t : x) {
      int a = t / 7, b = t % 7;
      if (lee(a) > 2 || lee(a) + lee(b) > 3)
        ok = false;
      weight += (a != 0) + (b != 0);
      neg = 49 * neg + 7 * ((7 - a) % 7) + (7 - b) % 7;
    }
    if (ok && weight <= 4 && i < neg)
      differences.push_back(x);
  }
  int n;
  cin >> n;
  assert(cin && n > 0);
  vector<Row> inputs(n);
  for (auto &h : inputs)
    for (auto &x : h) {
      cin >> x;
      assert(cin && abs(x) <= 3);
    }
  vector<int> result(n);
#pragma omp parallel for schedule(dynamic, 8)
  for (int i = 0; i < n; ++i)
    result[i] = check(inputs[i]);
  for (int x : result)
    cout << x;
  cout << endl;
}
