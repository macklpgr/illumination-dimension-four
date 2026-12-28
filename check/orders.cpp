// Lemma 2.2 of the paper, checked without any symmetry reduction.
//   ./orders sym          all 3^12 colourings with S = -S, D = -D; opposite corners share an order
//   ./orders all K N      part K of N (0 <= K < N) of all 3^24 colourings
//   ./orders one < list   for each line "D S" (24-bit masks) print sixteen orders
// A corner is a 4-bit number u; bit i set means that the i-th sign is -1.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
using std::vector;
typedef uint32_t M;                       // sets of signed pairs, or sets of orders
const M ALL = (1u << 24) - 1;
int order[24][4], rankof[24][4];
[[noreturn]] void fail(const char* s) { std::printf("FAILED: %s\n", s); std::exit(1); }

// The vector sigma_i e_i + sigma_j e_j, or with j reversed sigma_i e_i - sigma_j e_j.
M vec(int u, int i, int j, bool rev = false) {
    static const int first[4] = {0, 3, 5, 6};           // pairs 01 02 03 12 13 23
    int si = u >> i & 1, sj = (u >> j & 1) ^ (rev ? 1 : 0);
    if (i > j) { std::swap(i, j); std::swap(si, sj); }
    return 1u << (4 * (first[i] + j - i - 1) + 2 * si + sj);
}
// One order at one corner passes the table if it is possible, no vector of `out'
// lies in D and every vector of `in' lies in S.
struct Way { bool possible; M out, in; };
struct Rule { int F, Z, s; M absent, present; vector<int> corner; vector<std::array<Way, 24>> way; };
vector<Rule> rules;

Way table(int F, int Z, int u, int t) {
    const int *p = order[t], *r = rankof[t];
    int nf = __builtin_popcount(F), nz = __builtin_popcount(Z);
    int i = __builtin_ctz(F), z = __builtin_ctz(Z);
    auto inF = [&](int k) { return F >> k & 1; };
    auto inZ = [&](int k) { return Z >> k & 1; };
    if (nf == 1 && nz == 1) return {true, r[i] < r[z] ? 0 : vec(u, i, z, true), 0};
    if (nz == 1) {
        if (z == p[3]) return {true, 0, 0};
        if (z == p[2]) return {true, inF(p[3]) ? vec(u, p[3], z, true) : 0, 0};
        return {false, 0, 0};
    }
    if (nf == 1) {
        if (i == p[0]) return {true, 0, 0};
        if (i == p[1]) return {true, inZ(p[0]) ? vec(u, i, p[0], true) : 0, 0};
        return {false, 0, 0};
    }
    if (inF(p[0]) && inF(p[1])) return {true, 0, 0};
    if (inF(p[0]) && inF(p[2])) return {true, 0, vec(u, p[2], p[1], true)};
    return {false, 0, 0};
}
void setup() {
    int p[4] = {0, 1, 2, 3}, t = 0;
    do { for (int a = 0; a < 4; a++) order[t][a] = p[a], rankof[t][p[a]] = a; t++; }
    while (std::next_permutation(p, p + 4));
    for (int F = 1; F < 16; F++) for (int Z = 1; Z < 16; Z++) if (!(F & Z))
        for (int s = 0; s < 16; s++) if (!(s & Z)) {
            Rule q{F, Z, s, 0, 0, {}, {}};
            for (int i = 0; i < 4; i++) if (F >> i & 1)
                for (int j = 0; j < 4; j++) if (j != i && !(Z >> j & 1)) q.absent |= vec(s, i, j);
            if (__builtin_popcount(F) == 2 && __builtin_popcount(Z) == 2)
                q.present = vec(s, __builtin_ctz(F), 31 - __builtin_clz((unsigned)F));
            for (int u = 0; u < 16; u++) if ((u & ~Z) == s) {
                std::array<Way, 24> w;
                for (int t = 0; t < 24; t++) w[t] = table(F, Z, u, t);
                q.corner.push_back(u); q.way.push_back(w);
            }
            rules.push_back(std::move(q));
        }
}

// Colours known so far: D, S; the vectors of `open' are undecided. A family of
// orders is good for all completions if it passes when an undecided vector counts
// as absent/present in the hypotheses and as unfavourable in the table.
bool live(const Rule& q, M D, M S, M open) { return !(q.absent & D) && !(q.present & ~(S | open)); }
bool passes(const Way& w, M D, M S, M open) { return w.possible && !(w.out & (D | open)) && !(w.in & ~S); }

bool symmetric = false;
int var(int u) { return symmetric ? std::min(u, 15 - u) : u; }
struct Clause { int n; int v[8]; M m[8]; };
Clause cl[400]; int ncl;
long steps, budget;
typedef std::array<M, 16> Dom;

// Every clause asks that some corner v[k] gets an order from m[k]. The search
// restricts the sets d of allowed orders until every clause contains a corner all
// of whose allowed orders are good. It may give up: nothing depends on its failure.
bool assign(Dom& d, int count) {
    if (++steps > budget) return false;
    int best = -1, few = 99, weight = 0;
    for (int c = 0; c < count; c++) {
        int cnt = 0, w = 0; bool done = false;
        for (int k = 0; k < cl[c].n; k++) {
            M y = d[cl[c].v[k]] & cl[c].m[k];
            if (y == d[cl[c].v[k]]) { done = true; break; }
            if (y) cnt++, w += __builtin_popcount(y);
        }
        if (done) { std::swap(cl[c], cl[--count]); c--; continue; }
        if (!cnt) return false;
        if (cnt < few || (cnt == few && w < weight)) few = cnt, weight = w, best = c;
        if (few == 1) break;
    }
    if (best < 0) return true;
    std::swap(cl[best], cl[--count]);
    const Clause c = cl[count];
    for (int k = 0; k < c.n; k++) {
        M old = d[c.v[k]];
        d[c.v[k]] &= c.m[k];
        if (d[c.v[k]] && assign(d, count)) return true;
        d[c.v[k]] = old;
    }
    return false;
}
bool solve(M D, M S, M open, int out[16]) {
    ncl = 0;
    for (const Rule& q : rules) if (live(q, D, S, open)) {
        Clause& c = cl[ncl]; c.n = 0; bool trivial = false;
        for (size_t k = 0; k < q.corner.size(); k++) {
            M m = 0;
            for (int t = 0; t < 24; t++) if (passes(q.way[k][t], D, S, open)) m |= 1u << t;
            if (m == ALL) trivial = true;
            if (m) c.v[c.n] = var(q.corner[k]), c.m[c.n++] = m;
        }
        if (trivial) continue;
        if (!c.n) return false;
        ncl++;
    }
    Dom d; d.fill(ALL); steps = 0;
    if (!assign(d, ncl)) return false;
    for (int u = 0; u < 16; u++) {
        if (!d[var(u)]) fail("no order");
        out[u] = __builtin_ctz(d[var(u)]);
    }
    // Final test of the concrete orders against every hypothesis.
    for (const Rule& q : rules) if (live(q, D, S, open)) {
        bool ok = false;
        for (size_t k = 0; k < q.corner.size(); k++) ok |= passes(table(q.F, q.Z, q.corner[k], out[q.corner[k]]), D, S, open);
        if (!ok) fail("orders do not pass");
    }
    return true;
}

// Undecided vectors are coloured in this sequence, from {0,1} and {2,3} inwards.
const int seq[24] = {0, 1, 2, 3, 20, 21, 22, 23, 4, 7, 16, 19, 8, 11, 12, 15, 5, 6, 17, 18, 9, 10, 13, 14};
const int START = 8;
uint64_t covered = 0, families = 0, counter = 0;
int part = 0, parts = 1;
uint64_t power(int k) { uint64_t r = 1; while (k--) r *= 3; return r; }
void walk(int k, M D, M S, M open) {
    if (k == START && (int)(counter++ % parts) != part) return;
    if (k >= START) {
        int o[16]; budget = k == 24 ? 50000000 : 450;
        if (solve(D, S, open, o)) { covered += power(24 - k); families++; return; }
        if (k == 24) { std::printf("D=%u S=%u\n", D, S); fail("colouring without orders"); }
    }
    M b = 1u << seq[k];
    walk(k + 1, D, S, open ^ b); walk(k + 1, D | b, S, open ^ b); walk(k + 1, D, S | b, open ^ b);
}

int main(int argc, char** argv) {
    setup();
    int o[16];
    if (argc == 2 && !std::strcmp(argv[1], "sym")) {
        symmetric = true; budget = 50000000;
        M cls[12]; int n = 0;
        for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) for (int r = 0; r < 2; r++)
            cls[n++] = vec(0, i, j, r) | vec(15, i, j, r);
        for (uint64_t c = 0; c < power(12); c++) {
            M D = 0, S = 0; uint64_t x = c;
            for (int k = 0; k < 12; k++, x /= 3) { if (x % 3 == 1) D |= cls[k]; if (x % 3 == 2) S |= cls[k]; }
            if (!solve(D, S, 0, o)) fail("symmetric colouring without orders");
            covered++;
        }
        std::printf("symmetric colourings checked: %llu\n", (unsigned long long)covered);
    } else if (argc == 4 && !std::strcmp(argv[1], "all")) {
        part = std::atoi(argv[2]); parts = std::atoi(argv[3]);
        walk(0, 0, 0, ALL);
        std::printf("part %d of %d: %llu families, %llu colourings\n", part, parts, (unsigned long long)families, (unsigned long long)covered);
    } else if (argc == 2 && !std::strcmp(argv[1], "one")) {
        M D, S; budget = 50000000;
        while (std::scanf("%u %u", &D, &S) == 2) {
            if (!solve(D, S, 0, o)) fail("colouring without orders");
            for (int u = 0; u < 16; u++) for (int a = 0; a < 4; a++) std::printf("%d%c", order[o[u]][a], a == 3 ? (u == 15 ? '\n' : ' ') : ',');
        }
    } else fail("usage: orders sym | all K N | one");
}
