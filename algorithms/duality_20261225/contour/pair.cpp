// Include after moment.cpp. The ordered removed packet has exterior symmetry.
int recouple_packet(const Step &p, const Step &q, const Shape &mid,
                    bool split) {
  static map<tuple<Step, Step, Shape, bool>, int> memo;
  auto [pos, added] = memo.try_emplace({p, q, mid, split});
  int &ret = pos->second;
  if (!added)
    return ret;
  const auto &s = p.front();
  int n = degree(p.back()) - degree(s);
  int k = degree(p.back()) - degree(mid);
  assert(k == 2 || k == 3);
  Vec order;
  for (int i = k; i < n; ++i)
    order.push_back(i);
  for (int i = 0; i < k; ++i)
    order.push_back(i);
  Line in, out;
  for (const auto &[a, b] : join(p, false))
    in[a] = b.first;
  const auto &removed = strip(mid, p.back(), true);
  const auto &triple = strip(mid, q.back(), false);
  for (const auto &[a, b] : reorder(s, in, order)) {
    if (!b)
      continue;
    Shape t = a.substr(0, n - k);
    if (finish(s, t) != mid)
      continue;
    int z = centre(b * removed.at(a.substr(n - k)).second);
    for (const auto &[h, c] : triple)
      out[t + h] = centre(out[t + h] + z * c.first);
  }
  if (out.empty())
    return 0;
  order = {n - k, n - k + 1, n - k + 2};
  for (int i = 0; i < n - k; i++)
    order.push_back(i);
  if (split)
    swap(order[2], order[3]);
  return ret = coeff(reorder(s, out, order), join(q, false), false);
}

// A tail consists of packets with at least two slots. Extract a chosen
// packet in front. After the deletion at most two double spectators remain.
void packet_action(Paths &L, Paths &R, const Shape &mid, const Matrices &src,
                   Matrices &dst) {
  int k = degree(L.t) - degree(mid);
  assert(k == 2 || k == 3);
  const Shape doubles(2, 2), triple(1, 3);
  for (auto &[w, X] : src)
    for (auto &[key, source] : L.layout(w).entry) {
      auto &[s, a] = key;
      View data = X.row(source.x, source.size());
      if (!data.any() || !inside(s, mid))
        continue;
      for (int m : set<int>(w.begin(), w.end())) {
        if (m < k)
          continue;
        int count = sign(passed(w, m) * (m - 1)) * multiplicity(w, m);
        for (int j = 0; j < k; j++)
          count *= m - j;
        auto rem = remove_one(w, m);
        for (auto &[head, H] : L.pull(s, a, w, m)) {
          auto &[z, b, edge] = head;
          auto send = [&](Step p, int spectator, View E, bool split) {
            int singles = m == k ? 3 : split ? 1 : 2;
            const Shape &tail = m == k                  ? rem
                                : (m == k + 1 || split) ? doubles
                                                        : triple;
            int weight = count * (m == k       ? 1
                                  : split      ? -6
                                  : m == k + 1 ? 3 * sign(m)
                                               : 3);
            assert(E.m == 1);
            if (!dst.count(tail))
              return;
            for (auto &[out, pos] : R.layout(tail).entry) {
              auto &[r, c] = out;
              if (degree(r) != degree(s) + singles || !inside(s, r))
                continue;
              if (m == k && c != b)
                continue;
              for (auto &[o, G] : R.pull(r, c, tail, tail.front())) {
                auto &[l, d, g] = o;
                if (m == k && d != spectator)
                  continue;
                if (m > k && !split && d != b)
                  continue;
                assert(G.D.n == 1);
                for (auto [i, j, y] : triples.at({a, b})) {
                  if (singles == 2 && j != c)
                    continue;
                  if (singles == 1 && (i != c || j != d))
                    continue;
                  auto combine = [&](Step q, Mat A) {
                    if (tail == doubles)
                      q.push_back(l);
                    q.push_back(R.t);
                    int v = recouple_packet(p, q, mid, split);
                    if (v)
                      tensor_add(dst.at(tail).row(pos.x, pos.size()), data,
                                 centre(centre(v * y) * weight), A, mm(G.D, E));
                  };
                  for (auto &x : grow(s, r, 1)) {
                    if (!dim(x, i))
                      continue;
                    Mat A(single(one(x, i, which(s, x)), s, a, i, 0));
                    if (singles == 1) {
                      assert(x == r);
                      combine({s, r}, std::move(A));
                      continue;
                    }
                    for (auto &v : grow(x, r, 1)) {
                      if (!dim(v, j))
                        continue;
                      Mat B = mm(single(one(v, j, which(x, v)), x, i, j, 0), A);
                      if (singles == 2) {
                        assert(v == r);
                        combine({s, x, r}, std::move(B));
                        continue;
                      }
                      combine(
                          {s, x, v, r},
                          mm(single(one(r, c, which(v, r)), v, j, c, 0), B));
                    }
                  }
                }
              }
            }
          };
          if (rem == doubles) {
            for (auto &[head2, J] : L.pull(z, b, rem, 2)) {
              auto &[l, d, g] = head2;
              send({s, z, l, L.t}, d, mm(J.E, H.E), false);
            }
          } else if (!rem.empty()) {
            send({s, z, L.t}, 0, H.E, false);
          } else {
            assert(m == k + 2 && b == 0 && z == L.t);
            for (bool split : {false, true})
              send({s, L.t}, 0, H.E, split);
          }
        }
      }
    }
}
