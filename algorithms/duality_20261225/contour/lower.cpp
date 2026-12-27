// Remove two alternating slots and add one symmetric slot by a scalar current.
int lower_strip(const Step &p, const Step &q, const Shape &mid) {
  static map<tuple<Step, Step, Shape>, int> memo;
  auto [pos, added] = memo.try_emplace({p, q, mid});
  int &ret = pos->second;
  if (!added)
    return ret;
  const auto &s = p.front();
  int n = degree(p.back()) - degree(s);
  assert(degree(p.back()) - degree(mid) == 2 &&
         degree(q.back()) - degree(mid) == 1);
  Vec order;
  for (int i = 2; i < n; ++i)
    order.push_back(i);
  order.push_back(0);
  order.push_back(1);
  Line in, out;
  for (const auto &[a, b] : join(p, false))
    in[a] = b.first;
  const auto &removed = strip(mid, p.back(), true);
  const auto &single_slot = strip(mid, q.back(), false);
  assert(single_slot.size() == 1);
  for (const auto &[a, b] : reorder(s, in, order)) {
    if (!b)
      continue;
    Shape t = a.substr(0, n - 2);
    if (finish(s, t) != mid)
      continue;
    int z = centre(b * removed.at(a.substr(n - 2)).second);
    auto w = t + single_slot.begin()->first;
    out[w] = centre(out[w] + z);
  }
  if (out.empty())
    return 0;
  order = {n - 2};
  for (int i = 0; i < n - 2; i++)
    order.push_back(i);
  return ret = coeff(reorder(s, out, order), join(q, false), false);
}

void lower_quadratic(Paths &L, Paths &R, const Shape &mid, const Matrices &src,
                     Matrices &dst) {
  const Shape doubles(2, 2), triple(1, 3);
  for (auto &[w, X] : src)
    for (auto &[key, source] : L.layout(w).entry) {
      auto &[s, a] = key;
      View data = X.row(source.x, source.size());
      if (!data.any() || !inside(s, mid))
        continue;
      for (int m : set<int>(w.begin(), w.end())) {
        assert(m >= 2 && m <= 4);
        int weight =
            sign(passed(w, m) * (m - 1) + m) * multiplicity(w, m) * m * (m - 1);
        auto rem = remove_one(w, m);
        for (auto &[head, H] : L.pull(s, a, w, m)) {
          auto &[z, b, edge] = head;
          auto send = [&](Step p, int spectator, View E) {
            const Shape &tail = m == 2 ? rem : m == 3 ? doubles : triple;
            assert(E.m == 1);
            if (!dst.count(tail))
              return;
            for (auto &[out, pos] : R.layout(tail).entry) {
              auto &[r, c] = out;
              if (m == 2 &&
                  (!inside(s, r) || degree(r) != degree(s) + 1 || c != b))
                continue;
              if (m > 2 && (s != r || a != c))
                continue;
              for (auto &[o, G] : R.pull(r, c, tail, tail.front())) {
                auto &[l, d, g] = o;
                if (d != (m == 2 ? spectator : b))
                  continue;
                assert(G.D.n == 1);
                Step q{s};
                if (m == 2)
                  q.push_back(r);
                if (tail == doubles)
                  q.push_back(l);
                q.push_back(R.t);
                int v = lower_strip(p, q, mid);
                if (!v)
                  continue;
                View A{};
                Handle hold;
                if (m == 2) {
                  hold = one(r, c, which(s, r));
                  A = single(hold, s, a, c, 0);
                }
                tensor_add(dst.at(tail).row(pos.x, pos.size()), data,
                           centre(v * weight), A, mm(G.D, E));
              }
            }
          };
          if (rem == doubles) {
            for (auto &[head2, J] : L.pull(z, b, rem, 2)) {
              auto &[l, d, g] = head2;
              send({s, z, l, L.t}, d, mm(J.E, H.E));
            }
          } else if (!rem.empty()) {
            send({s, z, L.t}, 0, H.E);
          } else {
            assert(m == 4 && b == 0 && z == L.t);
            send({s, L.t}, 0, H.E);
          }
        }
      }
    }
}
