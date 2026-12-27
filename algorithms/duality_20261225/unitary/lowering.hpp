#pragma once
#include "rank.hpp"
#include <set>

// Right contraction on each alternating packet, including the spectator
// permutation.
struct Lowering {
  Paths &high, &low;
  map<tuple<Shape, Shape, int, Shape>, Mat> cache;
  const Mat &through(const Shape &p, const Shape &q, int b, const Shape &w) {
    auto [it, fresh] = cache.try_emplace({p, q, b, w});
    Mat &M = it->second;
    if (!fresh)
      return M;
    M = Mat(low.rest(q, b, w).n, high.rest(p, b, w).n);
    if (!M.n || !M.m)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1);
      M[0][0] = 1;
      return M;
    }
    for (auto &[head, f] : high.pull(p, b, w, w[0])) {
      auto &[s, c, h] = head;
      for (auto &[key, g] : low.pull(q, b, w, w[0])) {
        auto &[t, d, k] = key;
        if (c != d || h != k || !inside(t, s))
          continue;
        int z = exchange(q, p, s, t, 1, w[0]);
        if (z)
          addmul(M, g.D, mm(through(s, t, c, w.substr(1)), f.E), z);
      }
    }
    return M;
  }
  void run(const Matrices &src, Matrices &dst) {
    for (auto &[w, X] : src)
      for (auto &[key, a0] : high.layout(w).entry) {
        auto &[s, a] = key;
        auto input = X.row(a0.x, a0.size());
        if (!input.any())
          continue;
        for (int i : set<int>(w.begin(), w.end())) {
          Shape r = remove_one(w, i), u = i == 2 ? r : add_one(r, i - 1);
          if (!dst.count(u))
            continue;
          int z = sign(passed(w, i) * (i - 1) +
                       (i == 2 ? 0 : passed(u, i - 1) * (i - 2))) *
                  multiplicity(w, i) * i * (i - 1);
          for (auto &[head, f] : high.pull(s, a, w, i)) {
            auto &[p, b, h] = head;
            if (i == 2) {
              for (auto &[slot, b0] : low.layout(u).entry) {
                auto &[q, c] = slot;
                if (c != b || !inside(s, q) || degree(q) != degree(s) + 1 ||
                    !inside(q, p))
                  continue;
                int m = split(s, p, 1, 1).at(q).first;
                auto &T = through(p, q, b, r);
                if (m && T.any())
                  tensor_add(dst.at(u).row(b0.x, b0.size()), input, mod(z * m),
                             single(one(q, c, which(s, q)), s, a, c, h),
                             mm(T, f.E));
              }
            } else {
              auto &layout = low.layout(u).entry;
              if (!layout.count(key))
                continue;
              auto b0 = layout.at(key);
              for (auto &[out, g] : low.pull(s, a, u, i - 1)) {
                auto &[q, c, k] = out;
                if (b != c || h != k || !inside(q, p))
                  continue;
                int m = split(s, p, i - 1, 1).at(q).first;
                auto &T = through(p, q, b, r);
                if (m && T.any())
                  tensor_add(dst.at(u).row(b0.x, b0.size()), input, mod(z * m),
                             View{}, mm(g.D, mm(T, f.E)));
              }
            }
          }
        }
      }
  }
};
