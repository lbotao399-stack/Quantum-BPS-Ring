// Independent lower bounds on identities and on their detectable complement.
#include "paths.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

Mat read_matrix(const string &path) {
  ifstream f(path, ios::binary);
  int m, n;
  f.read((char *)&m, sizeof(int));
  f.read((char *)&n, sizeof(int));
  assert(f && m >= 0 && n >= 0);
  Mat A(m, n);
  f.read((char *)A.buf.data(), A.size());
  assert(f && f.peek() == EOF);
  return A;
}
Vec picks(const string &tag) {
  ifstream f("pick/" + tag);
  assert(f);
  Vec v;
  int x;
  while (f >> x)
    v.push_back(x);
  assert(f.eof());
  return v;
}
int rank_of(View X) { return Factor(Mat(X)).r; }
Mat span(View X) { return select_cols(X, Factor(Mat(X)).cols); }
Mat leftnull(View X) { return tr(Factor(tr(X)).kernel()); }
using Spaces = map<string, Mat>;

// Each row tests against every actual rank-three identity, even if there
// are several independent identities, divisors or remainders at that weight.
Mat probe(const string &tag, const string &lower, const Spaces &three) {
  auto D = read_matrix("del/" + tag + "-" + lower);
  const auto &R = three.at(lower + (lower == "FCC" ? "-10" : "-12"));
  return mm(leftnull(R), D);
}
void compare(const string &tag, View relations, View diag, View products,
             const Spaces &three) {
  Mat probes(diag.m, 0);
  bool detected = false;
  for (string low : {"EDCB", "FCCB", "FDCA", "GCCA", "GDC", "HCC", "FCC"}) {
    if (!ifstream("del/" + tag + "-" + low))
      continue;
    Mat B = probe(tag, low, three);
    assert(!mm(B, relations).any());
    auto H = mm(B, diag);
    if (!H.any())
      continue;
    cout << " " << low << "=" << rank_of(H);
    probes = hcat(probes, span(tr(B)));
    if (products.n) {
      auto W = mm(B, products);
      assert(!W.col(0, 1).any());
      detected |= W.any();
      cout << "/" << int(W.any());
    }
  }
  int lower = rank_of(mm(tr(probes), diag));
  assert(lower + relations.n == diag.n);
  cout << " joint " << lower;
  if (products.n) {
    assert(products.n == 2 &&
           detected ==
               (tag == "HECB-16" || tag == "GFCB-16" || tag == "GEDB-16"));
    assert(rank_of(mm(leftnull(relations), products)) == int(detected));
    cout << " product " << int(detected);
  }
}
Spaces build(int gauge, const Spaces &three) {
  ifstream seq("l8"), rules("rules" + to_string(gauge));
  assert(seq && rules);
  map<string, int> target;
  string l;
  int a;
  while (rules >> l >> a)
    target[l] = a;
  Mat axes = read_matrix("axes.bin");
  Spaces spaces;
  int count = 0, free = 0, full = 0, known = 0, mixed = 0;
  while (getline(seq, l)) {
    istringstream rec(l);
    int y, r, m, n;
    string t;
    rec >> t >> y >> r >> m >> n;
    assert(rec);
    if (!n || (gauge == 3 && y > 12))
      continue;
    int size = 0;
    for (char c : t)
      size += c - 64;
    int level = 2 * size;
    for (int i = 3; i < len(t); i++)
      level += t[i] - 64;
    auto tag = t + "-" + to_string(y);
    auto sel = picks(tag);
    assert(int(sel.size()) == n);
    auto B = read_matrix("r" + to_string(gauge) + "/" + tag);
    Mat X = select_cols(B, sel);
    auto ker = Factor(Mat(X)).kernel();
    assert(ker.n == n - X.m);
    // Exact diagonal dimensions in this range are checked by the driver.
    if (level <= (gauge == 3 ? 30 : 34) && !target.count(tag)) {
      spaces[tag] = std::move(ker);
      continue;
    }
    auto Z = read_matrix("r8/" + tag);
    assert(Z.m == n && Z.n == m && B.n == m);
    int off = 0;
    ifstream f("source/" + tag);
    assert(f);
    string s;
    int j, h;
    vector<Mat> parts;
    Mat C(n, 0);
    int before = -1;
    auto join = [&](bool reverse_order) {
      int total = 0;
      for (auto &p : parts)
        total += p.n;
      Mat E(n, total);
      int at = 0;
      for (int i = 0; i < int(parts.size()); i++) {
        const auto &p = parts[reverse_order ? parts.size() - 1 - i : i];
        E.col(at, p.n).assign(p);
        at += p.n;
      }
      return E;
    };
    while (f >> s >> j >> h) {
      auto lab = s + "-" + to_string(j);
      const auto &R = spaces.at(lab);
      if (h < 0 && tag == "FEEB-16") {
        assert(s == (P == 251 ? "FECAA" : "GECA"));
        before = rank_of(join(false));
        assert(before == 237);
        cout << "FEEB before " << s << " " << before << endl;
      }
      if (R.n) {
        parts.push_back(mm(Z.col(off, R.m), R));
        assert(!mm(B.col(off, R.m), R).any());
      }
      if (lab == "FECB-14" && h == 2) {
        C = mm(Z.col(off, R.m), axes);
        assert(!mm(B.col(off, R.m), axes).any());
      }
      off += R.m;
    }
    assert(f.eof() && off + (t.size() == 1 && t[0] - 64 == y) == m);
    auto E = span(join(P == 239));
    auto M = invert(select_cols(Z, sel));
    Mat L = mm(M, E);
    assert(!mm(X, L).any());
    if (tag == "FFCA-14" && gauge == 4) {
      Mat H = probe(tag, "FDCA", three);
      assert(L.n == 83 && rank_of(mm(H, ker)) == 1 && !mm(H, L).any());
      L = mm(ker, Factor(mm(H, ker)).kernel());
      assert(L.n == 84);
    }
    if (target.count(tag))
      assert(L.n == target[tag]);
    else if (size < 18)
      assert(L.n == ker.n);
    if (tag == "FECB-14" && gauge == 4) {
      assert(L.n == 131 && ker.n == 133);
      assert(!mm(X, axes).any() && rank_of(hcat(L, axes)) == ker.n);
    }
    if (size == 18) {
      assert(y == 16 && gauge == 4 && level <= 38);
      if (tag == "FEEB-16")
        assert(before == 237 && L.n == 238);
      count++;
      free += n;
      full += X.m;
      known += L.n;
      mixed += (C.n != 0);
      cout << t << " " << level << " " << n << " " << X.m << " " << L.n;
      compare(tag, L, ker, mm(M, C), three);
      cout << endl;
    }
    spaces[tag] = std::move(L);
  }
  if (gauge == 4) {
    cout << "total " << count << " " << free << " " << full << " " << known
         << " " << free - full - known << " channels " << mixed << endl;
    assert(count == 20 && mixed == 5 && free == 22988 && full == 10005 &&
           known == 12945);
  }
  return spaces;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  P = atoi(argv[1]);
  assert(P == 251 || P == 239);
  Spaces three = build(3, {});
  build(4, three);
}
