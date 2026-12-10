// Certified bounds on the exact p-value P(X2 >= t) of an r x c table
// (multivariate hypergeometric law, both margins fixed), by a network over
// the columns with a binned partial statistic and meet in the middle.
//
// Node at stage k: remaining totals (a_1..a_{r-1}) of rows 1..r-1 before
// column k (row 0, the largest, is determined). Given the node, column k is
// multivariate hypergeometric: P(x | a) = prod_i C(a_i, x_i) / C(N_k, c_k).
// X2 = sum over columns of g_k(x) = sum_i (x_i - E_ik)^2 / E_ik (E from the
// full margins), so the past and the rest are independent given the node.
//
// mode "upper": every rounding makes the bound larger:
//   forward: the partial value is replaced by r_b = b*delta >= the true value
//            (shift s = ceil(g / delta)); r_b >= t -> counted in the tail;
//   backward: G(u, j) >= P(rest >= j*delta | u), evaluated at the grid point
//            below the true threshold (shift ceil(g / delta));
//   the columns outside the box mu_i +- Z sigma_i are counted in the tail
//            (mass 1 - listed mass).
// mode "lower": the opposite roundings (floor), the columns outside the box
//            are dropped, the representative r_b <= true value.
// Join at the middle stage m: sum_u sum_b F(u, b) G(u, threshold t - r_b).
// Floating point: all terms are positive; the final margin is 1e-9 relative.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

using std::vector;
static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int R, C;                 // rows (after transposition and sorting), columns
vector<long long> nrow;   // row totals (row 0 the largest)
vector<long long> ccol;   // column totals in processing order
vector<vector<double>> E; // E[i][k]
vector<double> lgf;       // log k!
long long N;
double t_obs, delta, Z;
bool upper;
int nb;                   // number of bins of the forward partial value (r_b < t)
int nthreads = 8;

inline double logC(long long a, long long x) { return lgf[a] - lgf[x] - lgf[a - x]; }

// dense node keys over [0..n_1] x ... x [0..n_{R-1}]
vector<long long> stride;
long long nkeys;
inline long long key_of(const long long* a) {
  long long k = 0;
  for (int i = 1; i < R; ++i) k += a[i] * stride[i];
  return k;
}
inline void vec_of(long long key, long long* a) {
  for (int i = 1; i < R; ++i) { a[i] = key / stride[i]; key -= a[i] * stride[i]; }  // stride decreases with i
}

struct Stage {
  vector<long long> keys;        // node keys
  vector<int> index;             // key -> node id (dense, -1 if absent)
  long long Nrem;                // remaining total before this column
};
vector<Stage> S;

// enumerate the columns of node a at stage k inside the box; f(child_key, prob, g)
// returns the listed mass
template <class F>
double for_columns(int k, const long long* a, F&& f) {
  const long long ck = ccol[k], Nr = S[k].Nrem;
  long long a0 = Nr;
  for (int i = 1; i < R; ++i) a0 -= a[i];
  long long lo[8], hi[8];
  for (int i = 1; i < R; ++i) {
    double p = (double)a[i] / Nr;
    double mu = ck * p;
    double var = ck * p * (1 - p) * (double)(Nr - ck) / std::max<long long>(1, Nr - 1);
    double sd = std::sqrt(std::max(0.0, var));
    lo[i] = std::max<long long>(0, (long long)std::floor(mu - Z * sd));
    hi[i] = std::min<long long>(std::min(a[i], ck), (long long)std::ceil(mu + Z * sd));
  }
  const double lden = logC(Nr, ck);
  double listed = 0;
  long long x[8];
  long long ch[8];
  // iterative nested loops over x_1..x_{R-1}
  int depth = 1;
  x[1] = lo[1] - 1;
  long long partial[9];
  partial[1] = 0;
  while (depth >= 1) {
    x[depth]++;
    if (x[depth] > hi[depth] || partial[depth] + x[depth] > ck) { depth--; continue; }
    if (depth < R - 1) {
      partial[depth + 1] = partial[depth] + x[depth];
      depth++;
      x[depth] = lo[depth] - 1;
      continue;
    }
    const long long sx = partial[depth] + x[depth];
    const long long x0 = ck - sx;
    if (x0 < 0 || x0 > a0) continue;
    double lp = logC(a0, x0) - lden;
    double g = (x0 - E[0][k]) * (x0 - E[0][k]) / E[0][k];
    for (int i = 1; i < R; ++i) {
      lp += logC(a[i], x[i]);
      g += (x[i] - E[i][k]) * (x[i] - E[i][k]) / E[i][k];
      ch[i] = a[i] - x[i];
    }
    const double h = std::exp(lp);
    listed += h;
    f(key_of(ch), h, g);
  }
  return listed;
}

int main(int argc, char** argv) {
  if (argc < 9) {
    fprintf(stderr, "usage: binmitm upper|lower delta Z m threads r c table...\n");
    return 1;
  }
  upper = std::string(argv[1]) == "upper";
  delta = atof(argv[2]);
  Z = atof(argv[3]);
  int m = atoi(argv[4]);
  nthreads = atoi(argv[5]);
  int r0 = atoi(argv[6]), c0 = atoi(argv[7]);
  vector<vector<long long>> tab(r0, vector<long long>(c0));
  for (int i = 0; i < r0; ++i)
    for (int j = 0; j < c0; ++j) tab[i][j] = atoll(argv[8 + i * c0 + j]);
  // transpose so that rows <= columns
  if (r0 > c0) {
    vector<vector<long long>> tt(c0, vector<long long>(r0));
    for (int i = 0; i < r0; ++i)
      for (int j = 0; j < c0; ++j) tt[j][i] = tab[i][j];
    tab = tt;
    std::swap(r0, c0);
  }
  R = r0; C = c0;
  // rows sorted by total, largest first
  std::sort(tab.begin(), tab.end(), [](const vector<long long>& a, const vector<long long>& b) {
    long long sa = 0, sb = 0;
    for (auto v : a) sa += v;
    for (auto v : b) sb += v;
    return sa > sb;
  });
  nrow.assign(R, 0);
  ccol.assign(C, 0);
  N = 0;
  for (int i = 0; i < R; ++i)
    for (int j = 0; j < C; ++j) { nrow[i] += tab[i][j]; ccol[j] += tab[i][j]; N += tab[i][j]; }
  // column order: optional env ORDER=ascending|descending|given
  vector<int> ord(C);
  for (int j = 0; j < C; ++j) ord[j] = j;
  const char* oe = getenv("ORDER");
  std::string os = oe ? oe : "given";
  if (os == "ascending") std::sort(ord.begin(), ord.end(), [&](int a, int b) { return ccol[a] < ccol[b]; });
  if (os == "descending") std::sort(ord.begin(), ord.end(), [&](int a, int b) { return ccol[a] > ccol[b]; });
  {
    vector<vector<long long>> t2(R, vector<long long>(C));
    vector<long long> c2(C);
    for (int j = 0; j < C; ++j) { c2[j] = ccol[ord[j]]; for (int i = 0; i < R; ++i) t2[i][j] = tab[i][ord[j]]; }
    tab = t2; ccol = c2;
  }
  E.assign(R, vector<double>(C));
  t_obs = 0;
  for (int i = 0; i < R; ++i)
    for (int j = 0; j < C; ++j) {
      E[i][j] = (double)nrow[i] * ccol[j] / N;
      t_obs += (tab[i][j] - E[i][j]) * (tab[i][j] - E[i][j]) / E[i][j];
    }
  // threshold: ties count in the tail for the upper bound; the lower bound
  // uses a slightly larger threshold (a subset of the tail)
  const double t = upper ? t_obs * (1 - 1e-12) : t_obs * (1 + 1e-12);
  lgf.assign(N + 1, 0.0);
  for (long long k = 1; k <= N; ++k) lgf[k] = lgf[k - 1] + std::log((double)k);
  stride.assign(R, 0);
  nkeys = 1;
  for (int i = R - 1; i >= 1; --i) { stride[i] = nkeys; nkeys *= (nrow[i] + 1); }
  nb = (int)std::ceil(t / delta);  // forward bins b with b*delta < t (upper: rep >= t is tail)
  if (nb * delta < t) nb++;
  // bins b in [0, nb) with b*delta < t
  while (nb > 0 && (nb - 1) * delta >= t) nb--;
  fprintf(stderr, "R=%d C=%d N=%lld t=%.10g delta=%g nb=%d Z=%g m=%d mode=%s nkeys=%lld\n", R, C, N, t_obs, delta, nb, Z,
          m, upper ? "upper" : "lower", nkeys);
  double T0 = now();
  // ---- discovery of the nodes of each stage (boxes)
  S.assign(C, Stage());
  long long Nr = N;
  for (int k = 0; k < C; ++k) { S[k].Nrem = Nr; Nr -= ccol[k]; }
  {
    long long a[8];
    for (int i = 1; i < R; ++i) a[i] = nrow[i];
    S[0].keys.push_back(key_of(a));
  }
  vector<double> ntr(C, 0.0);
  for (int k = 0; k + 1 < C; ++k) {
    const size_t nu = S[k].keys.size();
    vector<vector<char>> marks(nthreads);
    vector<double> cnt(nthreads, 0.0);
    std::atomic<size_t> next(0);
    auto work = [&](int th) {
      vector<char>& mark = marks[th];
      mark.assign(nkeys, 0);
      long long a[8];
      for (;;) {
        size_t u = next.fetch_add(1);
        if (u >= nu) break;
        vec_of(S[k].keys[u], a);
        for_columns(k, a, [&](long long ck, double, double) { mark[ck] = 1; cnt[th] += 1; });
      }
    };
    vector<std::thread> th;
    for (int i = 0; i < nthreads; ++i) th.emplace_back(work, i);
    for (auto& x : th) x.join();
    vector<long long> nxt;
    for (long long q = 0; q < nkeys; ++q) {
      char any = 0;
      for (int i = 0; i < nthreads; ++i) any |= marks[i][q];
      if (any) nxt.push_back(q);
    }
    for (int i = 0; i < nthreads; ++i) ntr[k] += cnt[i];
    S[k + 1].keys = nxt;
    fprintf(stderr, "stage %d: nodes %zu (column %d: %lld, transitions %.3g) t=%.1f\n", k + 1, nxt.size(), k, ccol[k], ntr[k], now() - T0);
  }
  if (getenv("DRY")) return 0;
  for (int k = 0; k < C; ++k) {
    S[k].index.assign(nkeys, -1);
    for (size_t u = 0; u < S[k].keys.size(); ++u) S[k].index[S[k].keys[u]] = (int)u;
  }
  // ---- forward: F_k(u, b), b in [0, nb)
  double tail_in = 0;  // mass known to be in the tail (upper: also mass outside the boxes)
  vector<double> F(nb, 0.0);
  F[0] = 1.0;  // stage 0, one node
  for (int k = 0; k < m; ++k) {
    const size_t nu = S[k].keys.size(), nv = S[k + 1].keys.size();
    vector<vector<double>> Fn(nthreads, vector<double>());
    vector<double> tin(nthreads, 0.0);
    std::atomic<size_t> next(0);
    auto work = [&](int th) {
      vector<double>& Fl = Fn[th];
      Fl.assign(nv * nb, 0.0);
      vector<double> suf(nb + 1);
      long long a[8];
      for (;;) {
        size_t u = next.fetch_add(1);
        if (u >= nu) break;
        const double* Fu = &F[u * nb];
        double mass = 0;
        suf[nb] = 0;
        for (int b = nb - 1; b >= 0; --b) suf[b] = suf[b + 1] + Fu[b];
        mass = suf[0];
        if (mass == 0) continue;
        int bmin = 0, bmax = nb - 1;
        while (bmin < nb && Fu[bmin] == 0) bmin++;
        while (bmax > bmin && Fu[bmax] == 0) bmax--;
        vec_of(S[k].keys[u], a);
        double listed = for_columns(k, a, [&](long long ck, double h, double g) {
          const int v = S[k + 1].index[ck];
          long long s = upper ? (long long)std::ceil(g / delta + 1e-9) : (long long)std::floor(g / delta - 1e-9);
          if (s < 0) s = 0;
          if (s >= nb) { tin[th] += h * mass; return; }
          double* Fv = &Fl[(size_t)v * nb];
          const int bend = std::min<long long>(bmax + 1, nb - s);
          for (int b = bmin; b < bend; ++b) Fv[b + s] += h * Fu[b];
          tin[th] += h * suf[nb - s];
        });
        if (upper) tin[th] += mass * std::max(0.0, 1.0 - listed * (1 - 1e-10));
      }
    };
    vector<std::thread> th;
    for (int i = 0; i < nthreads; ++i) th.emplace_back(work, i);
    for (auto& x : th) x.join();
    F.assign(nv * nb, 0.0);
    for (int i = 0; i < nthreads; ++i) {
      tail_in += tin[i];
      for (size_t q = 0; q < nv * (size_t)nb; ++q) F[q] += Fn[i][q];
    }
    fprintf(stderr, "forward to %d: nodes %zu tail %.6g t=%.1f\n", k + 1, nv, tail_in, now() - T0);
  }
  // ---- backward: G_k(u, j), j in [0, nb] : threshold j*delta
  const int ng = nb + 1;
  vector<double> G;
  {
    const int k = C - 1;
    const size_t nu = S[k].keys.size();
    G.assign(nu * ng, 0.0);
    long long a[8];
    for (size_t u = 0; u < nu; ++u) {
      vec_of(S[k].keys[u], a);
      long long a0 = S[k].Nrem;
      for (int i = 1; i < R; ++i) a0 -= a[i];
      double g = (a0 - E[0][k]) * (a0 - E[0][k]) / E[0][k];
      for (int i = 1; i < R; ++i) g += (a[i] - E[i][k]) * (a[i] - E[i][k]) / E[i][k];
      for (int j = 0; j < ng; ++j)
        G[u * ng + j] = upper ? (g >= j * delta - 1e-9 ? 1.0 : 0.0) : (g >= j * delta + 1e-9 ? 1.0 : 0.0);
      G[u * ng + 0] = 1.0;  // threshold 0: always (X2 >= 0)
    }
  }
  for (int k = C - 2; k >= m; --k) {
    const size_t nu = S[k].keys.size();
    vector<double> Gn(nu * ng, 0.0);
    std::atomic<size_t> next(0);
    auto work = [&](int) {
      long long a[8];
      for (;;) {
        size_t u = next.fetch_add(1);
        if (u >= nu) break;
        double* Gu = &Gn[u * ng];
        vec_of(S[k].keys[u], a);
        double listed = for_columns(k, a, [&](long long ck, double h, double g) {
          const int v = S[k + 1].index[ck];
          const double* Gv = &G[(size_t)v * ng];
          if (upper) {
            // threshold j*delta - g -> grid point j - s with s = ceil(g/delta) (below: larger G)
            long long s = (long long)std::ceil(g / delta + 1e-9);
            const int js = (int)std::min<long long>(ng, s + 1);   // j - s <= 0 for j < js... j <= s
            for (int j = 0; j < js; ++j) Gu[j] += h;
            for (int j = js; j < ng; ++j) Gu[j] += h * Gv[j - s];
          } else {
            // threshold tau = j*delta - g: 1 when surely tau <= 0, else the grid point
            // jj >= tau / delta (a larger threshold: smaller G)
            for (int j = 0; j < ng; ++j) {
              const double tau = j * delta - g;
              double val;
              if (tau <= -1e-9 * (1.0 + g)) val = 1.0;
              else {
                long long jj = (long long)std::ceil(tau / delta + 1e-9);
                if (jj < 1) jj = 1;
                val = jj < ng ? Gv[jj] : 0.0;
              }
              Gu[j] += h * val;
            }
          }
        });
        if (upper) {
          double d = std::max(0.0, 1.0 - listed * (1 - 1e-10));
          for (int j = 0; j < ng; ++j) Gu[j] += d;
        }
        for (int j = 0; j < ng; ++j) Gu[j] = std::min(Gu[j], 1.0 + 1e-9);
      }
    };
    vector<std::thread> th;
    for (int i = 0; i < nthreads; ++i) th.emplace_back(work, i);
    for (auto& x : th) x.join();
    G.swap(Gn);
    fprintf(stderr, "backward to %d: nodes %zu t=%.1f\n", k, nu, now() - T0);
  }
  // ---- join at stage m
  double join = 0;
  {
    const size_t nu = S[m].keys.size();
    const double tq = t / delta;
    for (size_t u = 0; u < nu; ++u) {
      const double* Fu = &F[u * nb];
      const double* Gu = &G[u * ng];
      for (int b = 0; b < nb; ++b) {
        if (Fu[b] == 0) continue;
        double gv;
        if (upper) {
          long long j = (long long)std::floor(tq - 1e-9) - b;  // j*delta <= t - b*delta
          gv = j <= 0 ? 1.0 : Gu[std::min<long long>(j, ng - 1)];
        } else {
          long long j = (long long)std::ceil(tq + 1e-9) - b;  // j*delta >= t - b*delta > 0
          if (j <= 0) j = 1;
          gv = j < ng ? Gu[j] : 0.0;
        }
        join += Fu[b] * gv;
      }
    }
  }
  double p = tail_in + join;
  double out = upper ? std::min(1.0, p * (1 + 1e-9) + 1e-15) : p * (1 - 1e-9);
  printf("{\"mode\": \"%s\", \"bound\": %.17g, \"tail_in\": %.17g, \"join\": %.17g, \"t\": %.17g, \"delta\": %g, \"Z\": %g, \"m\": %d, \"time\": %.2f}\n",
         upper ? "upper" : "lower", out, tail_in, join, t_obs, delta, Z, m, now() - T0);
  return 0;
}
