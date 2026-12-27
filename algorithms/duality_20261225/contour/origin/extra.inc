if (d == y + 2 && y >= 12) {
  for (auto &[key, v] : history) {
    auto &[s, k] = key;
    if (k != y - 2 || degree(s) != d - 3 || !horizontal(s, t))
      continue;
    auto Z = zeros(space, v.n);
    Paths q(s, 0);
    vary(q, p, v.x, Z);
    sources.push_back({key, 3});
    M = hcat(M, gather(Z));
  }
}
if (label == "GECA-14") {
  auto key = make_pair(Shape{8, 4, 1, 1}, 12);
  auto &v = history.at(key);
  auto Z = zeros(space, v.n);
  Paths q(key.first, 0);
  moment(q, p, Shape{7, 4, 1, 1}, v.x, Z);
  sources.push_back({key, -1});
  M = hcat(M, gather(Z));
}
if (label == "FEEB-16") {
  // Two different relations, with the same unique intermediate FECA.
  auto key = make_pair(P == 251 ? Shape{6, 5, 3, 1, 1} : Shape{7, 5, 3, 1}, 14);
  auto &v = history.at(key);
  auto Z = zeros(space, v.n);
  Paths q(key.first, 0);
  moment(q, p, Shape{6, 5, 3, 1}, v.x, Z);
  sources.push_back({key, -1});
  M = hcat(M, gather(Z));
}
