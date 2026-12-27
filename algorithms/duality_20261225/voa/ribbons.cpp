/* Defining quartics with either an orthogonal or a symplectic propagator.
   Input is one representative of each multigraph on four or five vertices.
   Output is the colour polynomial times the common 2^E 3^V denominator. */
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>

using std::array;
using std::pair;
using std::vector;

constexpr int max_slots = 20;
struct Ribbons {
  int n, m;
  vector<pair<int, int>> edges;
  int next[max_slots]{};
  int both[2][max_slots + 1]{};

  void project() {
    // Each matrix contributes two endpoints. The column of a matrix
    // is already the row of the next matrix in the trace.
    for (int mask = 0; mask < (1 << m); ++mask) {
      array<array<int, 2>, max_slots> join;
      int degree[max_slots]{};
      int twisted[max_slots]{};
      int sign = 1;
      auto link = [&](int i, int j, int flip) {
        join[i][degree[i]++] = 2 * j + flip;
        join[j][degree[j]++] = 2 * i + flip;
      };
      for (int t = 0; t < m; ++t) {
        const auto [i, k] = edges[t];
        const int j = next[i], l = next[k];
        if ((mask >> t) & 1) {
          link(i, k, 1);
          link(j, l, 1);
          sign = -sign;
          // For the alternating form the twisted term
          // is -s_i s_j on k=bar(i), l=bar(j).
          ++twisted[i];
          ++twisted[j];
        } else {
          link(i, l, 0);
          link(j, k, 0);
        }
      }
      int colour[max_slots]{};
      int faces = 0, sp = sign;
      for (int i = 0; i < 2 * m; ++i) {
        assert(degree[i] == 2);
        if (colour[i] != 0)
          continue;
        ++faces;
        int stack[max_slots], count = 0, parity = 0;
        colour[i] = 1;
        stack[count++] = i;
        while (count) {
          const int u = stack[--count];
          parity ^= twisted[u] & 1;
          if (twisted[u] & 1)
            sp *= colour[u];
          for (int out : join[u]) {
            int v = out / 2;
            int wanted = (out & 1) ? -colour[u] : colour[u];
            if (colour[v]) {
              if (colour[v] != wanted)
                sp = 0;
            } else {
              colour[v] = wanted;
              stack[count++] = v;
            }
          }
        }
        if (parity)
          sp = 0;
      }
      both[0][faces] += sign;
      both[1][faces] += sp;
    }
  }
  void orders(int i) {
    if (i == 4 * n) {
      project();
      return;
    }
    for (const auto &order :
         {array<int, 4>{0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}}) {
      for (int j = 0; j < 4; ++j)
        next[i + order[j]] = i + order[(j + 1) % 4];
      orders(i + 4);
    }
  }
  void run(int size) {
    assert(size >= 2 && size <= 5);
    n = size;
    m = 2 * n;
    int used[5]{};
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        int w;
        std::cin >> w;
        assert(std::cin && w >= 0 && w <= 4);
        while (w--)
          edges.emplace_back(4 * i + used[i]++, 4 * j + used[j]++);
      }
    }
    for (int i = 0; i < n; ++i)
      assert(used[i] == 4);
    assert(int(edges.size()) == m);
    orders(0);
    for (int sector = 0; sector < 2; ++sector)
      for (int k = 0; k <= 4 * n; ++k)
        std::cout << both[sector][k] << ' ';
    std::cout << '\n';
  }
};

int main() {
  int size;
  while (std::cin >> size)
    Ribbons{}.run(size);
}
