// Quadratic products on the complete nine-letter source in the free Cartan.
#include "lowering.hpp"
#include "rank.hpp"
#include <fstream>
#include <iostream>
#include <set>
using K = pair<Shape, int>;
static void save(string name, const Mat &M) {
  ofstream out(name, ios::binary);
  out.write(reinterpret_cast<const char *>(M.buf.data()), M.size());
  assert(out);
  cout << name << " " << M.m << " " << M.n << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  assert(unitary == 3 && !fold && (P == 251 || P == 239));
  ifstream f(argv[2]);
  map<K, int> need;
  map<K, Matrices> history;
  string name;
  int y, h;
  while (f >> name >> y >> h) {
    for (char &c : name)
      c -= 64;
    need[{name, y}] = h;
  }
  assert(f.eof());
  Shape a{6, 3, 3, 2};
  for (auto &t : diagrams) {
    Paths R(t, 0);
    int d = degree(t);
    for (int y = 2; y <= d; ++y) {
      if (!need.count({t, y}))
        continue;
      auto space = R.spaces(y);
      int n = size_of(space);
      Mat B(n, 0);
      if (d == y && len(t) == 1 && d <= 3) {
        assert(n == 1);
        B = eye(n);
      } else if (n) {
        for (auto &[q, H] : history) {
          auto &[s, i] = q;
          int k = d - degree(s);
          if (k < 1 || k > 3 || y != i + (k == 1 ? 0 : k) || !horizontal(s, t))
            continue;
          Paths L(s, 0);
          auto Z = zeros(space, H.begin()->second.n);
          multiply(L, R, i, k, 0, H, Z);
          Mat M = hcat(B, gather(Z));
          B = select_cols(M, Factor(Mat(M)).cols);
          if (B.n == n)
            break;
        }
      }
      assert(B.n == need.at({t, y}));
      if (B.n)
        history[{t, y}] = scatter(B, space);
      if (t == a && y == 9)
        save("source", B);
      if (y == 9 && d == 13 && inside(t, a)) {
        Paths L(a, 0);
        auto v = L.spaces(9);
        int m = size_of(v);
        auto Z = zeros(space, m);
        auto V = scatter(eye(m), v);
        Lowering{L, R, {}}.run(V, Z);
        save(serial(t) + ".marked", B);
        save(serial(t) + ".down", gather(Z));
        auto W = zeros(v, n);
        multiply(R, L, 9, 1, 0, scatter(eye(n), space), W);
        save(serial(t) + ".up", gather(W));
      }
      if (y == 11 && d == 16 && horizontal(a, t)) {
        Paths L(a, 0);
        auto v = L.spaces(9);
        int m = size_of(v);
        auto Z = zeros(space, m);
        auto V = scatter(eye(m), v);
        multiply(L, R, 9, 2, 0, V, Z);
        save(serial(t) + ".marked", B);
        save(serial(t) + ".quadratic", gather(Z));
      }
    }
    flush_slots();
  }
}
