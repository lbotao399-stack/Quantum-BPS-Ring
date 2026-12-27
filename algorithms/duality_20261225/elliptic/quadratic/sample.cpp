// Produce a candidate polynomial for the identity in CERTIFICATE.md.
// The independent exact check in verify.py is required for the proof.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr U p = 67108859;
struct F {
  uint32_t v;
  F() : v(0) {}
  F(int64_t a) : v(a >= 0 ? a % p : p - (-a - 1) % p - 1) {}
  F operator-() const { return F(p - v); }
  friend F operator+(F a, F b) { return F(a.v + b.v); }
  friend F operator-(F a, F b) { return F(a.v + p - b.v); }
  friend F operator*(F a, F b) { return F(U(a.v) * b.v); }
  friend F operator/(F a, F b) { return a * b.inv(); }
  F &operator+=(F b) { return *this = *this + b; }
  F &operator-=(F b) { return *this = *this - b; }
  F &operator*=(F b) { return *this = *this * b; }
  F pow(int n) const {
    F x = *this, c = 1;
    for (; n; x = x * x, n >>= 1)
      if (n & 1)
        c *= x;
    return c;
  }
  F inv() const {
    if (!v)
      throw "singular sample";
    return pow(p - 2);
  }
};
ostream &operator<<(ostream &os, F a) { return os << a.v; }
struct Term {
  int i, k, a, b, c;
  vector<array<int, 3>> perm;
  Term(int z, int x, int j, int h, int l) : i(z), k(x), a(j), b(h), c(l) {
    array<int, 3> v{a, b, c};
    do
      perm.push_back(v);
    while (next_permutation(v.begin(), v.end()));
  }
};
constexpr int N = 416;
vector<Term> vec;
void init() {
  for (int i = 0; i < 4; i++)
    for (int a = 0; a <= 10; a++)
      for (int b = a; b <= 10; b++)
        for (int c = b; c <= 10; c++) {
          int k = 19 - i - a - b - c;
          if (0 <= k && k <= 5)
            vec.emplace_back(i, k, a, b, c);
        }
  assert(vec.size() == N);
  reverse(vec.begin(), vec.end());
}
using Row = array<F, N + 1>;
struct Matrix {
  Row a[N];
  bool has[N] = {};
  int r = 0;

  // Each accumulator is below 417 p^2 < 2^61.
  void add(Row &row) {
    U h[N + 1];
    for (int i = 0; i <= N; ++i)
      h[i] = row[i].v;
    for (int i = 0; i < N; i++)
      if (h[i] && (h[i] %= p)) {
        if (!has[i]) {
          F v = F(h[i]).inv();
          for (int j = i; j <= N; j++)
            a[i][j] = v * F(h[j]);
          has[i] = true;
          r++;
          return;
        } else {
          U s = p - h[i];
          for (int j = i + 1; j <= N; j++)
            h[j] += s * a[i][j].v;
        }
      }
    if (h[N] % p)
      throw "inconsistent interpolation";
  }
  Row solve() {
    Row x;
    x[N] = -1;

    for (int i = N - 1; i >= 0; i--) {
      if (!has[i])
        continue;
      U c = 0;
      for (int j = i + 1; j <= N; j++)
        c += U(a[i][j].v) * x[j].v;
      x[i] = -F(c);
    }
    return x;
  }
};
struct Solver {
  Matrix mat;
  F q, t, u, r, s, iq, ir;
  Solver(F q, F t, F u)
      : q(q), t(t), u(u), r(q / t), s(1 / t), iq(1 / q), ir(t / q) {}
  F H(F x, F y) { return (y - x * iq) * (y - r * x) / ((y - x) * (y - x * s)); }
  F d(F x, F y) { return (x - t * y) * (x - s * y); }
  F R(F x) { return (x - 1) / (x - r); }
  // Restrictions on triples, growth at 0 and infinity, and x=tZ with Z in Y.
  void wheel() {
    vector<F> nodes{q, ir, t * t, s};
    for (int z = 0; z < 4; z++) {
      for (int l = 0; l < 4; l++) {
        for (int j = 0; j < 4; j++) {
          if ((j == 1 && l == 2) || (j == 0 && l == 3))
            continue;
          F all[3] = {1, t, nodes[l]};
          Row row[11];
          for (int h = 0; h < N; h++) {
            auto &v = vec[h];
            if (v.i != z)
              continue;
            if (j == 3) {
              for (auto &a : v.perm)
                row[v.k][h] += t.pow(a[1]) * nodes[l].pow(a[2]);
            } else {
              F x = all[j].pow(v.k);
              F b = all[(j + 1) % 3], c = all[(j + 2) % 3];
              for (auto &a : v.perm)
                row[a[2]][h] += x * b.pow(a[0]) * c.pow(a[1]);
            }
          }
          for (auto &f : row)
            mat.add(f);
        }
      }
      // growth in (x,a)=(ta,a)
      Row edge[2][11];
      for (int h = 0; h < N; h++) {
        auto &v = vec[h];
        if (v.i != z)
          continue;
        for (auto &a : v.perm)
          if (a[1] <= a[2] && (a[0] + v.k == 0 || a[0] + v.k == 15))
            edge[(a[0] + v.k) / 15][a[1]][h] += t.pow(v.k);
      }
      for (auto &a : edge)
        for (auto &f : a)
          mat.add(f);
    }
    Row zero[11][11];
    for (int h = 0; h < N; h++) {
      auto &v = vec[h];
      for (auto &a : v.perm)
        if (a[1] <= a[2])
          zero[a[1]][a[2]][h] += t.pow(v.k);
    }
    for (int j = 0; j <= 10; j++)
      for (int l = j; l <= 10; l++)
        mat.add(zero[j][l]);
  }
  F G(F x, F y) { return (x - t * y) * (x - q * y); }
  // Evaluate the four-variable identity with Z=1.
  Row top(array<F, 4> x) {
    F h[4][4], dh[4][4], re[4], S[4], phi = 0, phif = 0;
    F denominator = -q * q * t.pow(5), u4 = u * u;
    Row ret;
    F powx[4][11];
    for (int i = 0; i < 4; i++) {
      re[i] = R(x[i]);
      u4 *= re[i];
      powx[i][0] = 1;
      for (int k = 1; k <= 10; k++)
        powx[i][k] = powx[i][k - 1] * x[i];
      for (int j = 0; j < 4; j++)
        if (j != i) {
          h[i][j] = H(x[i], x[j]);
          dh[i][j] = d(x[i], x[j]);
          if (j < i)
            denominator *= dh[i][j];
        }
    }
    F g31[2] = {}, g22[2] = {}, g211[2] = {}, g1111[2] = {};
    for (int i = 0; i < 4; i++) {
      F a = 1, b = 1, w = 1;
      for (int j = 0; j < 4; j++)
        if (j != i) {
          a *= h[i][j];
          b *= h[j][i];
          w *= dh[i][j] * (x[j] - r);
          for (int k = j + 1; k < 4; k++)
            if (k != i)
              w *= dh[j][k] * dh[j][k];
        }
      g31[0] += a;
      g31[1] += b;
      S[i] = (a - u * re[i] * b) / w;
      int j = (i + 1) % 4, k = (i + 2) % 4, l = (i + 3) % 4;
      for (int v = 0; v < N; v++) {
        auto &z = vec[v];
        F f = 0;
        for (auto &y : z.perm)
          f += powx[j][y[0]] * powx[k][y[1]] * powx[l][y[2]];
        ret[v] += S[i] * powx[i][z.k] * f;
      }
    }
    // Ordered cuts into blocks give the shuffle functions. Splitting the
    // same four arguments into halves gives the finite determinant.
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        int k = 0;
        while (k == i || k == j)
          k++;
        int l = 6 - i - j - k;
        F a = h[k][i] * h[l][i] * h[k][j] * h[l][j];
        F b = h[i][k] * h[i][l] * h[j][k] * h[j][l];
        F h1 = h[i][j] + h[j][i], h2 = h[k][l] + h[l][k];
        g22[0] += a;
        g211[0] += a * h2;
        g1111[0] += a * h1 * h2;
        g22[1] += b;
        g211[1] += b * h2;
        g1111[1] += b * h1 * h2;
        F A = x[i], B = x[j], C = x[k], D = x[l];
        F weight =
            (G(A, D) * G(B, C) - G(A, C) * G(B, D)) / ((A - B) * (C - D));
        weight *= (A - t * B) * (B - t * A) * (C - t * D) * (D - t * C);
        for (F e : {A, B})
          for (F f : {C, D})
            weight *= (f - r * e) * (f - t * e) / (f - e);
        phi += weight;
        phif += weight * re[k] * re[l];
      }
    F c1 = (1 - t) / (1 - q), c2 = (1 - t * t) / (1 - q * q),
      c4 = (1 - t.pow(4)) / (1 - q.pow(4));
    F v = 0;
    for (int j = 0; j < 2; j++) {
      F g = g1111[j], b = g211[j], l = g22[j];
      F p14 = g / c1.pow(4);
      F p12p2 = (2 * b - g) / (c1 * c1 * c2);
      F p22 = (4 * l - 4 * b + g) / (c2 * c2);
      F p4 = (4 - 4 * g31[j] - 2 * l + 4 * b - g) / c4;
      F sg = j ? 1 : -1;
      F z =
          c1 * c1 * (p14 + 2 * sg * p12p2 + p22) / 4 * (1 - u) * (1 - u * ir) +
          c2 * (p22 + sg * p4) / 2 * (1 + u) * (1 + u * ir);
      v += z * (j ? -u4 * phi : phif);
    }
    ret[N] = v / denominator;
    return ret;
  }
  void run() {
    wheel();
    assert(mat.r == 332);
    mt19937 gen(4371);
    for (int i = 0; i < 81; i++) {
      array<F, 4> x;
      for (auto &u : x)
        u = gen() % p;
      Row w = top(x);
      mat.add(w);
    }
    assert(mat.r == 409);
  }
};
int main() {
  init();
  ios::sync_with_stdio(false);
  for (const auto &a : vec)
    cout << a.i << ' ' << a.k << ' ' << a.a << ' ' << a.b << ' ' << a.c << '\n';
  int q, t, u;
  while (cin >> q >> t >> u) {
    Solver s(q, t, u);
    s.run();
    Row x = s.mat.solve();
    for (int j = 0; j < N; j++)
      cout << x[j] << (j == N - 1 ? '\n' : ' ');
  }
}
