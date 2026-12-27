#pragma once
#include "slots.cpp"

// Exchange horizontal strips by moving one appended box at a time.
// The first box of a symmetric strip is weighted by its content formula.
// Project to a new intermediate shape after each one-box crossing.
int onecross(const Shape &z, const Shape &s, const Shape &x, const Shape &u) {
  static map<tuple<Shape, Shape, Shape, Shape>, int> memo;
  auto [it, isnew] = memo.try_emplace({z, s, x, u}, 0);
  if (!isnew)
    return it->second;
  auto A =
      move_blocks(z, lift(z, s, x, false, false), degree(s) - degree(z), 1);
  it->second = coeff(A, lift(z, u, x, false, false), false);
  return it->second;
}
int stripcross(const Shape &z, const Shape &s, const Shape &t, const Shape &w) {
  if (s == t)
    return z == w;
  if (z == s)
    return t == w;
  static map<tuple<Shape, Shape, Shape, Shape>, int> memo;
  auto [it, isnew] = memo.try_emplace({z, s, t, w}, 0);
  if (!isnew)
    return it->second;
  int c = 0, h = degree(t) - degree(s);
  for (auto &x : grow(s, t, 1)) {
    int i = which(s, x);
    int a = inv(h), d = content(x, i);
    for (int j = 0; j < len(t); j++)
      for (int l = width(s, j); l < t[j]; l++) {
        int k = l - j - d;
        if (k)
          a = centre(centre(a * (k + 1)) * inv(k));
      }
    if (!a)
      continue;
    for (auto &u : grow(z, w, 1)) {
      if (!horizontal(u, x))
        continue;
      int b = onecross(z, s, x, u);
      if (b)
        c = centre(c + centre(a * b) * stripcross(u, x, t, w));
    }
  }
  return it->second = c;
}
