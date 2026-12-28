// Exact verification for Lemma 2.2 of the paper. Compile with C++17.
// Bits of a corner encode coordinate signs. The 24 signed pairs are grouped
// by the six lexicographic coordinate pairs, then by their two sign bits.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
using U = unsigned;
using V = array<U, 16>;
constexpr U FULL = (1u << 24) - 1;
int ind[16][4][4];
int top[4], bot[4], ord[4][4], high[4][4], splitm[4][4];
struct clause {
  int n = 0;
  int v[8];
  U m[8];
  void add(int s, int mask) {
    if (mask) {
      v[n] = s;
      m[n++] = mask;
    }
  }
};
clause cs[128];
int nc;
void pre() {
  int t = 0;
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++) {
      for (int s = 0; s < 16; s++)
        ind[s][i][j] = ind[s][j][i] =
            1u << (t + 2 * ((s >> i) & 1) + ((s >> j) & 1));
      t += 4;
    }
  array<int, 4> p = {0, 1, 2, 3};
  int b = 1;
  do {
    top[p[0]] |= b;
    bot[p[3]] |= b;
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++)
        ord[p[i]][p[j]] |= b;
    high[p[0]][p[1]] |= b;
    splitm[p[0]][p[2]] |= b;
    b *= 2;
  } while (next_permutation(p.begin(), p.end()));
}
// D required polar, M possibly polar, S required in K, T possibly K
void create(U D, U M, U S, U T) {
  nc = 0;
  for (int i = 0; i < 4; i++)
    for (int s = 0; s < 16; s++)
      if (!(s >> i & 1)) {
        int F = 0;
        for (int j = 0; j < 4; j++)
          if (i != j) {
            bool valid = true;
            for (int k = 0; k < 4; k++)
              if (k != i && k != j && (ind[s][j][k] & D))
                valid = false;
            if (valid)
              F |= 1 << j;
          }
        if (!F)
          continue;
        auto &c = cs[nc++];
        c.n = 0;
        for (int u : {s, s ^ (1 << i)}) {
          U mask = bot[i];
          for (int j = 0; j < 4; j++)
            if (j != i) {
              bool avoid = !(ind[u ^ (1 << i)][i][j] & M);
              if (!(F >> j & 1) || avoid) {
                int a = 0, b = 0;
                for (int k = 0; k < 4; k++)
                  if (k != i && k != j) {
                    a = b;
                    b = k;
                  }
                mask |= bot[j] & (high[a][b] | high[b][a]);
              }
              if (F == (1 << j))
                mask |= avoid ? FULL : ord[j][i];
            }
          c.add(u, mask);
        }
      }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j <= 4; j++)
      if (j != i) {
        int mask = (1 << i) | (j == 4 ? 0 : 1 << j);
        for (int s = 0; s < 16; s++)
          if ((s & mask) == s && !(j < 4 && (ind[s][i][j] & D))) {
            auto &c = cs[nc++];
            c.n = 0;
            for (int u = 0; u < 16; u++)
              if ((u & mask) == s) {
                U b = top[i];
                for (int k = 0; k < 4; k++)
                  if (k != i && (k == j || !(ind[u ^ (1 << k)][i][k] & M)))
                    b |= high[k][i];
                c.add(u, b);
              }
          }
      }
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++) {
      int mask = (1 << i) | (1 << j);
      for (int s = 0; s < 16; s++)
        if ((s & mask) == s && (ind[s][i][j] & T)) {
          auto &c = cs[nc++];
          c.n = 0;
          for (int u = 0; u < 16; u++)
            if ((u & mask) == s) {
              U b = high[i][j] | high[j][i];
              for (int k = 0; k < 4; k++)
                if (k != i && k != j) {
                  if (ind[u ^ (1 << k)][j][k] & S)
                    b |= high[i][k] & splitm[i][j];
                  if (ind[u ^ (1 << k)][i][k] & S)
                    b |= high[j][k] & splitm[j][i];
                }
              c.add(u, b);
            }
        }
    }
}
long long work, limit;
bool search(V &v, int count) {
  if (count == 0)
    return true;
  if (++work > limit)
    return false;
  int best = -1, bn = 10, weight = -1;
  for (int i = 0; i < count; i++) {
    auto &c = cs[i];
    int n = 0, score = 0;
    for (int j = 0; j < c.n; j++) {
      U x = v[c.v[j]], y = x & c.m[j];
      if (y == x) {
        n = 20;
        break;
      }
      if (y) {
        n++;
        score += __builtin_popcount(y);
      }
    }
    if (!n)
      return false;
    if (n == 20) {
      swap(cs[i], cs[--count]);
      i--;
      continue;
    }
    if (n < bn || (n == bn && score < weight)) {
      bn = n;
      best = i;
      weight = score;
      if (n == 1)
        break;
    }
  }
  if (best < 0)
    return true;
  swap(cs[best], cs[count - 1]);
  auto &c = cs[count - 1];
  for (int i = 0; i < c.n; i++) {
    U &x = v[c.v[i]], y = x;
    x &= c.m[i];
    if (x && search(v, count - 1))
      return true;
    x = y;
  }
  return false;
}
// Validate the concrete assignment directly on all disjoint F,Z and signs.
// No reliance on clause generation or completeness of the search.
void audit(const V &v, U D, U M, U S, U T) {
  int rank[16][4]{};
  for (int u = 0; u < 16; u++) {
    if (!v[u])
      abort();
    array<int, 4> p = {0, 1, 2, 3};
    for (int r = __builtin_ctz(v[u]); r > 0; r--)
      next_permutation(p.begin(), p.end());
    for (int i = 0; i < 4; i++)
      rank[u][p[i]] = i;
  }
  for (int F = 1; F < 16; F++)
    for (int Z = 1; Z < 16; Z++)
      if (!(F & Z)) {
        int i = __builtin_ctz(F), j = 31 - __builtin_clz(unsigned(F)),
            z = __builtin_ctz(Z);
        int nf = __builtin_popcount(F), nz = __builtin_popcount(Z);
        for (int s = 0; s < 16; s++)
          if (!(s & Z)) {
            bool skip = false;
            for (int a = 0; a < 4; a++)
              if (F >> a & 1)
                for (int b = 0; b < 4; b++)
                  if (!(Z >> b & 1) && a != b && (D & ind[s][a][b]))
                    skip = true;
            if (nf == 2 && nz == 2 && !(T & ind[s][i][j]))
              skip = true;
            if (skip)
              continue;
            bool ok = false;
            for (int h = Z;; h = (h - 1) & Z) {
              int u = s | h;
              auto &r = rank[u];
              if (nf == 2 && nz == 2) {
                int a = (r[i] < r[j] ? i : j), b = i + j - a;
                if (r[b] == 1)
                  ok = true;
                if (r[a] == 0 && r[b] == 2)
                  for (int k = 0; k < 4; k++)
                    if (r[k] == 1 && (ind[u ^ (1 << k)][b][k] & S))
                      ok = true;
              } else if (nf == 1 && nz == 1) {
                if (r[i] < r[z] || !(ind[u ^ (1 << z)][i][z] & M))
                  ok = true;
              } else if (nz == 1) {
                bool bad = r[z] < 2;
                for (int k = 0; k < 4; k++)
                  if ((F >> k & 1) && r[k] > r[z] &&
                      (ind[u ^ (1 << z)][k][z] & M))
                    bad = true;
                if (!bad)
                  ok = true;
              } else {
                bool bad = r[i] >= 2;
                for (int k = 0; k < 4; k++)
                  if ((Z >> k & 1) && r[k] < r[i] &&
                      (ind[u ^ (1 << k)][i][k] & M))
                    bad = true;
                if (!bad)
                  ok = true;
              }
              if (h == 0 || ok)
                break;
            }
            if (!ok)
              abort();
          }
      }
}

bool solve(U D, U M, U S, U T) {
  create(D, M, S, T);
  V v;
  v.fill(FULL);
  work = 0;
  if (!search(v, nc))
    return false;
  audit(v, D, M, S, T);
  return true;
}
long long stats[25], wins[25], cut[25], Work;
// Order in which to reveal individual colors after the first two coordinate
// pairs.
int schedule[] = {0, 1,  2,  3,  20, 21, 22, 23, 4, 7,  16, 19,
                  8, 11, 12, 15, 5,  6,  17, 18, 9, 10, 13, 14};
void go(int k, U D, U S, U Z) {
  stats[k]++;
  if (__builtin_popcount(Z) != 24 - k || (D & S) || ((D | S) & Z))
    abort();
  {
    limit = (k == 24 ? 3000000 : 450);
    bool ok = solve(D, D | Z, S, S | Z);
    Work += work;
    if (ok) {
      wins[k]++;
      return;
    }
    if (work > limit)
      cut[k]++;
    if (k == 24) {
      cout << "unresolved " << D << " " << S << " " << work << endl;
      exit(1);
    }
  }
  int b = 1 << schedule[k];
  if (!(b & Z))
    abort();
  go(k + 1, D, S, Z ^ b);
  go(k + 1, D | b, S, Z ^ b);
  go(k + 1, D, S | b, Z ^ b);
}
// Each 2 by 2 grid is reduced by row exchange, column exchange and transpose.
int main() {
  pre();
  vector<pair<U, U>> base;
  for (int d = 0; d < 16; d++)
    for (int s = 0; s < 16; s++)
      if (!(s & d)) {
        int a[4];
        for (int i = 0; i < 4; i++)
          a[i] = ((d >> i) & 1) + 2 * ((s >> i) & 1);
        bool keep = true;
        for (int r = 0; r < 4; r++)
          for (int z : {0, 1}) {
            int c = 0;
            for (int i = 0; i < 4; i++) {
              int j = r ^ (z ? (i >> 1) + (i % 2) * 2 : i);
              c = 3 * c + a[j] - a[i];
            }
            if (c < 0)
              keep = false;
          }
        if (keep)
          base.emplace_back(d, s);
      }
  cerr << "Types " << base.size() << endl;
  if (base.size() != 21)
    abort();
  int it = 0;
  for (auto [d, s] : base)
    for (auto [e, t] : base)
      if (make_pair(d, s) <= make_pair(e, t)) {
        go(8, d | (e << 20), s | (t << 20), FULL ^ 0xf0000f);
        ++it;
      }
  if (it != 231)
    abort();
  cout << "assigned visited accepted budget_exhausted" << endl;
  for (int k = 8; k <= 24; k++)
    cout << k << " " << stats[k] << " " << wins[k] << " " << cut[k] << endl;
  cout << "Completed all " << it << " initial cases." << endl;
  return 0;
}
