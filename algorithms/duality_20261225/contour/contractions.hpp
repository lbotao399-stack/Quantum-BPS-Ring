// The falling packet contains two or three slots. Move the removed
// pair last, project, then move the replacement before the spectator.
Shape finish(Shape s, const Shape &path) {
  for (int j : path) {
    if (j == len(s))
      s += char(0);
    ++s[j];
    assert(!j || s[j - 1] >= s[j]);
  }
  return s;
}
Q lower_coeff(const Step &p, const Step &q, const Shape &mid, int add) {
  static map<tuple<Step, Step, Shape>, Q> memo;
  auto [it, fresh] = memo.try_emplace({p, q, mid});
  if (!fresh)
    return it->second;
  auto &s = p[0];
  int n = degree(p.back()) - degree(s);
  Vec order;
  for (int i = 2; i < n; ++i)
    order.push_back(i);
  order.push_back(0);
  order.push_back(1);
  Line in, out;
  for (auto &[a, b] : join(p, false))
    in[a] = b.first;
  for (auto &[a, b] : reorder(s, in, order)) {
    auto x = a.substr(0, n - 2);
    if (finish(s, x) != mid || !b)
      continue;
    Q v = b * strip(mid, p.back(), true).at(a.substr(n - 2)).second;
    for (auto &[h, w] : strip(mid, q.back(), false))
      out[x + h] += v * w.first;
  }
  order.clear();
  for (int j = 0; j < add; ++j)
    order.push_back(n - 2 + j);
  for (int i = 0; i < n - 2; ++i)
    order.push_back(i);
  return it->second = coeff(reorder(s, out, order), join(q, false), false);
}
void down(Paths &L, Paths &R, const Shape &mid, const Matrices &src,
          Matrices &dst) {
  int add = degree(R.t) - degree(mid);
  assert(add == 1);
  Shape v(1, 2);
  if (!dst.count(v))
    return;
  for (auto &[w, X] : src)
    for (auto &[key, pos] : L.layout(w).entry) {
      auto &[s, a] = key;
      if (!inside(s, mid))
        continue;
      auto data = X.row(pos.x, pos.size());
      bool pair = w.size() == 2;
      assert(w == Shape(2, 2) || w == Shape(1, 3));
      for (auto &[head, H] : L.pull(s, a, w, w.front())) {
        auto &[z, b, edge] = head;
        Step p{s};
        if (pair)
          p.push_back(z);
        p.push_back(L.t);
        for (auto &[qkey, tar] : R.layout(v).entry) {
          auto &[r, c] = qkey;
          if (!inside(s, r) || (pair && b != c))
            continue;
          for (auto &[o, G] : R.pull(r, c, v, 2)) {
            auto &[l, d, g] = o;
            assert(!d);
            auto submit = [&](Step q, View U, Q x) {
              q.push_back(R.t);
              Q factor =
                  lower_coeff(p, q, mid, add) * x * (pair ? 4 : -6 * add);
              if (factor)
                tensor_add(dst.at(v).row(tar.x, tar.size()), data, factor, U,
                           mm(G.D, H.E));
            };
            assert(add == 1);
            if (pair)
              submit({s, r}, single(one(r, c, which(s, r)), s, a, c, 0), 1);
            else if (a == c) {
              assert(r == s);
              submit({s}, View{}, 1);
            }
          }
        }
      }
    }
}
void test(Paths &p, int y, const Mat &M) {
  if (unitary != 4 || y != 12 || serial(p.t) != "FCCA")
    return;
  auto t = decode("FCCB");
  Paths q(t, 0);
  auto v = q.spaces(12);
  int k = size_of(v);
  auto X = scatter(eye(k), v);
  for (auto mid : {decode("ECCA"), decode("FCBA")}) {
    assert(vertical(mid, t) && horizontal(mid, p.t));
    auto Z = zeros(p.spaces(y), k);
    down(q, p, mid, X, Z);
    writefile("FCCA." + serial(mid), gather(Z));
  }
  writefile("FCCA.raw", M);
}
