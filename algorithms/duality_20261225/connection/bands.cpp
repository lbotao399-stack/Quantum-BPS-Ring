// Single rank-profile calculation on the projected rank-four identity bands.
#include "../../so9_sp4_marked_20261221/ideal/matrices.cpp"

int main(int argc, char **argv) {
  assert(argc == 5 || argc == 6);
  P = atoi(argv[2]);
  assert(P == 251 || P == 239);
  readin(argv[1]);
  int n = argc - 3;
  vector<Space> X, Y;
  Vec x(n), y(n), rg, cg;
  int rows = 0, cols = 0;
  for (int i = 0; i < n; ++i) {
    auto t = shape(argv[i + 3]);
    int d = degree(t);
    if (i)
      assert(d + 1 == degree(X.back().t));
    X.emplace_back(t, d - 2);
    Y.emplace_back(t, d - 1);
    y[i] = rows;
    rows += Y.back().n;
    rg.insert(rg.end(), Y.back().n, i);
  }
  for (int i = n - 1; i >= 0; --i) {
    x[i] = cols;
    cols += X[i].n;
    cg.insert(cg.end(), X[i].n, i);
  }
  Mat M(rows, cols);
  auto fill = [&](int i, int j, Mode k) {
    auto a = action(X[i], Y[j], k);
    M.sub(y[j], x[i], a.m, a.n).assign(a);
  };
  for (int i = 0; i < n; ++i) {
    fill(i, i, SPLIT);
    if (i + 1 < n)
      fill(i, i + 1, FIRST);
    // The direct two-interaction action vanishes on Taylor excess two.
  }
  double t0 = now();
  Factor f(std::move(M));
  vector<Vec> p(n, Vec(n));
  for (int k = 0; k < f.r; ++k) {
    int i = cg[f.cols[k]], j = rg[f.rows[k]];
    assert(i <= j);
    p[i][j]++;
  }
  cout << "profile " << rows << " " << cols << " " << f.r;
  for (int i = 0; i < n; ++i)
    for (int j = i; j < n; ++j)
      cout << " " << p[i][j];
  cout << " cpu " << now() - t0 << " rss " << resident() << endl;
}
