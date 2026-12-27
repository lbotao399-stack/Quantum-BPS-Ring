// Quartic on scalar words: turn one singleton into two identical
// singletons and a double, on the same plane.
void first(Paths &L, Paths &R, const Matrices &src, Matrices &dst) {
  Shape tail(1, 2);
  if (src.empty())
    return;
  assert(src.size() == 1 && src.count(Shape{}));
  if (!dst.count(tail))
    return;
  auto &t = L.t;
  auto &v = R.t;
  for (int i : corners(t)) {
    auto s = drop(t, i);
    int weight = centre(centre(ntab(s) * inv(ntab(t))) * degree(t));
    auto H = one(t, 0, i);
    Line paths;
    for (auto &[a, x] : join({s, t, v}, true))
      paths[a] = x.first;
    paths = reorder(s, paths, {1, 2, 0, 3});
    for (auto [a, h, x, n] : index1(s, 0).choices) {
      for (auto &[key, pos] : R.layout(tail).entry) {
        auto &[r, c] = key;
        if (!inside(s, r) || degree(r) - degree(s) != 2)
          continue;
        assert(pos.h == 1);
        for (auto [m, b, z] : triples.at({a, 0})) {
          if (b != c)
            continue;
          for (auto &q : grow(s, r, 1)) {
            if (!dim(q, m))
              continue;
            int f = coeff(paths, join({s, q, r, v}, false), false);
            if (!f)
              continue;
            Mat D(single(one(q, m, which(s, q)), s, a, m, 0));
            D = mm(single(one(r, c, which(q, r)), q, m, c, 0), D);
            D = mm(D, H->E.row(x, n));
            addmul(dst.at(tail).row(pos.x, pos.size()), D, src.at(Shape{}),
                   centre(centre(f * weight) * z));
          }
        }
      }
    }
  }
}
