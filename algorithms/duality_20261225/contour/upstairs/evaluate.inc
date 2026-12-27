// Each input file specifies the list of requested columns on this type.
// A block of coefficients pulls them back to requests on one predecessor.
void compute(Shape t, int y) {
  string label = serial(t) + "-" + to_string(y);
  ifstream plan(label);
  if (!plan)
    return;
  int m;
  plan >> m;
  assert(plan && m > 0);
  Paths output(t, 0);
  auto space = output.spaces(y);
  int rows = size_of(space);
  Mat result(rows, m);
  int tests = 0;
  string s;
  auto power = [](int h) -> const Mat & {
    if (!gen.count(h))
      gen[h] = scalar(h);
    return gen.at(h);
  };
  while (plan >> s) {
    if (s == "test") {
      int j;
      plan >> j;
      assert(j == tests && j < m);
      tests++;
    } else if (s == "power") {
      int j;
      Q value;
      plan >> j >> value;
      assert(len(t) == 1 && t[0] == y && j >= 0 && j < m);
      result.col(j, 1).plus(power(y), value);
    } else {
      auto u = decode(s);
      int h = degree(t) - degree(u), k, n, count;
      plan >> k >> n >> count;
      assert(h > 0 && (h == 1 || h % 2 == 0) && horizontal(u, t));
      assert(k + (h == 1 ? 0 : h) == y);
      auto &parent = history.at({u, k});
      assert(parent.n == n);
      Mat B(n, m);
      for (int a = 0; a < count; a++) {
        int i, j;
        plan >> i >> j;
        assert(0 <= i && i < n && 0 <= j && j < m && !B[i][j]);
        plan >> B[i][j];
      }
      if (rows && !parent.x.empty()) {
        Paths input(u, 0);
        auto term = [&](int j, const Q &factor) {
          auto z = zeros(space, n);
          multiply(input, output, k, h, j, parent.x, z);
          addmul(result, gather(z), B, factor);
        };
        if (h == 1)
          term(0, 1);
        else {
          const auto &a = power(h);
          for (int i = 0; i < a.m; i++)
            if (a[i][0] != 0)
              term(i, a[i][0]);
        }
      }
    }
    assert(plan);
  }
  assert(plan.eof());
  if (tests) {
    assert(!result.col(0, tests).any());
    cout << "exact null " << label << " " << tests << " " << rows << endl;
    ofstream f(label + ".count");
    f << tests << " " << rows << endl;
    assert(f);
  }
  history[{t, y}] = {m, scatter(result, space)};
}
