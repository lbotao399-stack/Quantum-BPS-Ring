// All matrices on the same nine-plane pivot columns.
// The four-plane problems may use the lower multiplicities through 34.
// Rank five starts only with the terminal singleton relations.
#include "matrix.hpp"

Mat concatenate(const vector<Mat> &blocks, int rows) {
  int n = 0;
  for (auto &b : blocks)
    n += b.n;
  Mat A(rows, n);
  n = 0;
  for (auto &b : blocks) {
    A.col(n, b.n).assign(b);
    n += b.n;
  }
  return A;
}

Mat deletion(const Spaces &lower, string tag, string t) {
  int n = -2;
  for (char c : t)
    n += c - 64;
  const auto &R = lower.at(t + "-" + to_string(n));
  return mm(leftnull(R), read_matrix("del/" + tag + "-" + t));
}

void detect(string tag, View K, View R, const Spaces &lower) {
  bool two = tag == "HECB-16";
  vector<Mat> probes;
  vector<string> tags = two ? vector<string>{"FECB"}
                            : vector<string>{"FECB", "FEE", "HEC", "EEEA"};
  for (auto &t : tags) {
    auto M = deletion(lower, tag, t);
    assert(!mm(M, R).any());
    probes.push_back(span(tr(mm(M, K))));
    assert(probes.back().n == ((t == "FECB" || t == "FEE") ? 2 : 1));
    cout << " " << t << "=" << probes.back().n;
  }
  int h = rank_of(concatenate(probes, K.n));
  cout << " joint " << h << " gap " << K.n - R.n - h << endl;
  assert(h == (two ? 2 : 6));
}

Spaces build(int rank, const Spaces &lower, bool first) {
  ifstream seq("l9"), rules("rules" + to_string(rank));
  assert(seq);
  map<string, int> target;
  string line;
  int n;
  while (rules >> line >> n)
    target[line] = n;
  Mat axes = read_matrix("axes.bin");
  int second_steps = 0, tested = 0;
  Spaces spaces;
  while (getline(seq, line)) {
    istringstream rec(line);
    int y, rows, m;
    string t;
    rec >> t >> y >> rows >> m >> n;
    assert(rec);
    auto tag = t + "-" + to_string(y);
    auto path = "r" + to_string(rank) + "/" + tag;
    if (!n || !ifstream(path))
      continue;
    int size = 0;
    for (char c : t)
      size += c - 64;
    auto sel = picks(tag);
    assert(int(sel.size()) == n);
    auto B = read_matrix(path);
    // An empty diagonal can omit zero quartic columns at the right.
    if (!B.m)
      B = Mat(0, m);
    auto X = select_cols(B, sel);
    auto K = Factor(Mat(X)).kernel();
    assert(K.n == n - X.m);
    // For five planes the only imported kernels are at excess zero.
    int level = 2 * size;
    for (int i = 3; i < len(t); ++i)
      level += t[i] - 64;
    bool earlier = (rank == 3 && level <= 30) || (rank == 4 && level <= 34);
    if (size == y || (rank == 2 && tag != "DCC-8") ||
        (earlier && !target.count(tag))) {
      spaces[tag] = std::move(K);
      continue;
    }
    auto Z = read_matrix("r9/" + tag);
    assert(Z.m == n && Z.n == m && B.n == m);
    int at = 0;
    ifstream f("source/" + tag);
    string s;
    int j, h;
    vector<Mat> blocks;
    while (f >> s >> j >> h) {
      const auto &R = spaces.at(s + "-" + to_string(j));
      if (R.n && (first || h != 3 || size == y + 2)) {
        blocks.push_back(mm(Z.col(at, R.m), R));
        assert(!mm(B.col(at, R.m), R).any());
      }
      at += R.m;
    }
    assert(f.eof() && at == m);
    if (P == 239)
      reverse(blocks.begin(), blocks.end());
    Mat L = mm(invert(select_cols(Z, sel)), span(concatenate(blocks, n)));
    assert(!mm(X, L).any());
    if (rank == 2) {
      assert(tag == "DCC-8" && n == 7 && X.m == 0 && L.n == 5);
      cout << "two " << tag << " " << n << " " << X.m << " " << L.n << endl;
    } else if (earlier) {
      assert(L.n == target.at(tag));
      if (rank == 4) {
        if (tag == "FECB-14")
          assert(L.n == 131 && !mm(X, axes).any() &&
                 rank_of(hcat(L, axes)) == K.n && K.n == 133);
        for (auto s : {"EDCB", "FCCB", "FDCA", "GDC", "FCC"}) {
          if (!ifstream("del/" + tag + "-" + s))
            continue;
          auto A = deletion(lower, tag, s);
          assert(!mm(A, L).any());
          string pair = tag + " " + s;
          if (pair == "GDCB-14 EDCB" || pair == "HCCB-14 FCCB" ||
              pair == "GECA-14 FDCA" || pair == "HDCA-14 FDCA" ||
              pair == "HEC-14 GDC" || pair == "HCC-12 FCC") {
            assert(K.n == L.n + 1 && rank_of(mm(A, K)) == 1);
            ++second_steps;
            cout << "second step " << pair << " 1" << endl;
          }
        }
      }
    } else if (rank == 3) {
      static const map<string, vector<int>> targets = {
          {"FECB-14", {322, 24, 298, 0}},   {"EEDB-14", {109, 6, 103, 0}},
          {"GDCB-14", {422, 36, 384, 2}},   {"HCCB-14", {289, 36, 251, 2}},
          {"IDCB-16", {1604, 72, 1530, 2}}, {"JCCB-16", {861, 60, 799, 2}}};
      if (targets.count(tag)) {
        int b = 0;
        if (ifstream("del/" + tag + "-DCC")) {
          auto A = deletion(lower, tag, "DCC");
          assert(!mm(A, L).any());
          b = rank_of(mm(A, K));
        }
        vector<int> found = {n, X.m, L.n, b};
        assert(found == targets.at(tag) && n == X.m + L.n + b);
        cout << "three " << tag << " " << n << " " << X.m << " " << L.n
             << " DCC=" << b << endl;
        tested++;
      }
    } else if (rank == 4 && tag == "HEEB-18") {
      assert(n == 2416 && X.m == 426 && L.n == 1990);
      cout << "four " << tag << " " << n << " " << X.m << " " << L.n << endl;
      tested++;
    } else if (rank == 5 && (tag == "HECB-16" || tag == "HEEB-18")) {
      if (tag == "HECB-16") {
        assert(n == 1844 && X.m == 1555 && L.n == (first ? 287 : 282));
      } else {
        assert(n == 2416 && X.m == 1514 && L.n == (first ? 892 : 873));
      }
      cout << "five " << first << " " << tag << " " << n << " " << X.m << " "
           << L.n;
      detect(tag, K, L, lower);
    }
    spaces[tag] = std::move(L);
  }
  assert(second_steps == (rank == 4 ? 6 : 0));
  assert(tested == (rank == 3 ? 6 : rank == 4 ? 1 : 0));
  return spaces;
}

int main(int argc, char **argv) {
  assert(argc == 2);
  P = atoi(argv[1]);
  assert(P == 251 || P == 239);
  auto two = build(2, {}, true);
  auto three = build(3, two, true);
  auto four = build(4, three, true);
  for (auto s : {"FECB", "FEE", "HEC", "EEEA"}) {
    string tag = string(s) + "-14";
    auto &A = four.at(tag);
    ofstream f("id/" + tag, ios::binary);
    f.write((char *)&A.m, 4);
    f.write((char *)&A.n, 4);
    f.write((char *)A.buf.data(), A.size());
    assert(f);
  }
  build(5, four, false);
  auto five = build(5, four, true);
  assert(five.count("HECB-16") && five.count("HEEB-18"));
}
