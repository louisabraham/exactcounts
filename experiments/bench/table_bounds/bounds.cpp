// The certified bounds of the p-value of r x c tables (rxc_bounds.hpp), against
// full enumeration, and their width against the time. Driven by run.py.
//
// Build: c++ -O2 -std=c++17 -DRXCB_TRACE -I core bounds.cpp -o bounds -lpthread
//
// Two modes.
//
//   bounds enum r c R_1 .. R_r C_1 .. C_c max_tables
//     Lists every table with these totals (independent code: double
//     precision with compensated sums; X^2 = N sum x^2 / (R_i C_j) - N; the
//     probability statistic is sum lgamma(x + 1)). Prints one JSON line (the
//     number of tables, or an error if there are more than max_tables). Then
//     reads one table per line from stdin (r c values, row by row) and prints
//     for each one a JSON line with the p-value of each statistic, with the
//     tie rule of the library: T >= T_obs - tau, tau = 1e-8 max(|T_obs|, 1)
//     (chisq) or 1e-7 (prob).
//
//   bounds run
//     Reads one job per line from stdin:
//       id stat budget young_frac plan_frac rel_goal fourier_min hmax r c x_11 .. x_rc
//     stat: chisq or prob. budget: seconds for the whole job (Young's bound,
//     then the Fourier method). Young's bound has a deadline at young_frac
//     budget. The lattice of the Fourier method is chosen for plan_frac
//     budget seconds (or the time left if plan_frac <= 0). The Fourier
//     method then runs to the deadline, or to the width rel_goal p_upper.
//     The two bounds are kept apart: the Fourier method starts from an empty
//     interval. Prints one JSON line per job, with the lines of RXCB_TRACE
//     (one per update of the Fourier bounds) and their times.
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "exactcounts/rxc.hpp"

namespace B = exactcounts::detail_rxcb;
namespace D = exactcounts::detail_rxc;
using Clock = std::chrono::steady_clock;

static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

static std::string num(double v) {
  if (std::isnan(v)) return "null";
  if (std::isinf(v)) return v > 0 ? "1e999" : "-1e999";
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", v);
  return buf;
}

// ------------------------------------------------------------------ enumeration
struct Neu {  // compensated sum (Neumaier)
  double s = 0, c = 0;
  void add(double v) {
    const double t = s + v;
    c += std::fabs(s) >= std::fabs(v) ? (s - t) + v : (v - t) + s;
    s = t;
  }
  double val() const { return s + c; }
};

struct Enum {
  int r = 0, c = 0;
  long long N = 0;
  std::vector<int> R, C;
  double lconst = 0;  // log of prod R_i! prod C_j! / N!
  std::vector<double> Tc, Tp, P;
  // for each statistic: the values sorted, and the mass of the values >= each one
  std::vector<double> sc, sp, tailc, tailp;
  double total = 0;

  double tchisq(const int* x) const {
    Neu s;
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < c; ++j) s.add((double)x[i * c + j] * x[i * c + j] / ((double)R[i] * C[j]));
    return (double)N * s.val() - (double)N;
  }
  double tprob(const int* x) const {
    Neu s;
    for (int k = 0; k < r * c; ++k) s.add(std::lgamma(x[k] + 1.0));
    return s.val();
  }

  // every table: rows 0 .. r-2 cell by cell, the last row from the column totals
  bool list(long long maxn) {
    std::vector<int> x((size_t)r * c, 0), colrem(C);
    long long count = 0;
    bool over = false;
    // suffix sums of the column totals left, for the bounds of each cell
    std::function<void(int, int, int)> rec = [&](int i, int j, int rowrem) {
      if (over) return;
      if (i == r - 1) {
        for (int k = 0; k < c; ++k) x[(size_t)i * c + k] = colrem[k];
        if (++count > maxn) { over = true; return; }
        Tc.push_back(tchisq(x.data()));
        Tp.push_back(tprob(x.data()));
        P.push_back(std::exp(lconst - Tp.back()));
        return;
      }
      if (j == c - 1) {
        if (rowrem > colrem[j]) return;
        x[(size_t)i * c + j] = rowrem;
        colrem[j] -= rowrem;
        rec(i + 1, 0, R[i + 1]);
        colrem[j] += rowrem;
        return;
      }
      long long later = 0;  // the most that the later cells of the row can take
      for (int k = j + 1; k < c; ++k) later += colrem[k];
      const int lo = (int)std::max<long long>(0, rowrem - later), hi = std::min(rowrem, colrem[j]);
      for (int v = lo; v <= hi; ++v) {
        x[(size_t)i * c + j] = v;
        colrem[j] -= v;
        rec(i, j + 1, rowrem - v);
        colrem[j] += v;
      }
    };
    rec(0, 0, R[0]);
    return !over;
  }

  void index() {
    auto build = [&](const std::vector<double>& T, std::vector<double>& s, std::vector<double>& tail) {
      std::vector<size_t> o(T.size());
      for (size_t k = 0; k < o.size(); ++k) o[k] = k;
      std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return T[a] < T[b]; });
      s.resize(o.size());
      tail.assign(o.size() + 1, 0.0);
      Neu acc;
      for (size_t k = o.size(); k-- > 0;) {
        s[k] = T[o[k]];
        acc.add(P[o[k]]);
        tail[k] = acc.val();
      }
      total = acc.val();
    };
    build(Tc, sc, tailc);
    build(Tp, sp, tailp);
  }

  // mass of T >= v
  static double mass(const std::vector<double>& s, const std::vector<double>& tail, double v) {
    return tail[std::lower_bound(s.begin(), s.end(), v) - s.begin()];
  }
  static long long between(const std::vector<double>& s, double a, double b) {
    return std::lower_bound(s.begin(), s.end(), b) - std::lower_bound(s.begin(), s.end(), a);
  }
};

static int mode_enum(int argc, char** argv) {
  Enum E;
  int a = 2;
  E.r = std::atoi(argv[a++]);
  E.c = std::atoi(argv[a++]);
  for (int i = 0; i < E.r; ++i) E.R.push_back(std::atoi(argv[a++]));
  for (int j = 0; j < E.c; ++j) E.C.push_back(std::atoi(argv[a++]));
  const long long maxn = std::atoll(argv[a++]);
  for (int v : E.R) E.N += v;
  E.lconst = -std::lgamma(E.N + 1.0);
  for (int v : E.R) E.lconst += std::lgamma(v + 1.0);
  for (int v : E.C) E.lconst += std::lgamma(v + 1.0);
  const auto t0 = Clock::now();
  const bool ok = E.list(maxn);
  if (!ok) {
    std::printf("{\"error\": \"more than %lld tables\"}\n", maxn);
    std::fflush(stdout);
    return 0;
  }
  E.index();
  std::printf("{\"ntables\": %zu, \"total_mass\": %s, \"seconds\": %s}\n", E.P.size(), num(E.total).c_str(),
              num(secs(t0, Clock::now())).c_str());
  std::fflush(stdout);
  std::string line;
  std::vector<int> x((size_t)E.r * E.c);
  while (std::getline(std::cin, line)) {
    if (line.empty()) continue;
    std::istringstream in(line);
    for (auto& v : x) in >> v;
    bool same = true;  // the table must have the totals of the list
    for (int i = 0; i < E.r; ++i) {
      long long s = 0;
      for (int j = 0; j < E.c; ++j) s += x[(size_t)i * E.c + j];
      same = same && s == E.R[i];
    }
    for (int j = 0; j < E.c; ++j) {
      long long s = 0;
      for (int i = 0; i < E.r; ++i) s += x[(size_t)i * E.c + j];
      same = same && s == E.C[j];
    }
    if (!same) {
      std::printf("{\"error\": \"other totals\"}\n");
      std::fflush(stdout);
      continue;
    }
    std::printf("{");
    for (int st = 0; st < 2; ++st) {
      const bool chisq = st == 0;
      const double T = chisq ? E.tchisq(x.data()) : E.tprob(x.data());
      const double tau = chisq ? 1e-8 * std::max(std::fabs(T), 1.0) : 1e-7;
      const double lim = T - tau;
      // tables near the threshold (an error of the computed T could change their side)
      const double w = 1e-10 * (std::fabs(lim) + 1);
      const auto& s = chisq ? E.sc : E.sp;
      const auto& tl = chisq ? E.tailc : E.tailp;
      const double p = Enum::mass(s, tl, lim) / E.total;
      const double pin = Enum::mass(s, tl, lim + w) / E.total, pout = Enum::mass(s, tl, lim - w) / E.total;
      const char* k = chisq ? "chisq" : "prob";
      std::printf("%s\"%s\": {\"T\": %s, \"lim\": %s, \"p\": %s, \"p_in\": %s, \"p_out\": %s, \"near\": %lld}",
                  chisq ? "" : ", ", k, num(T).c_str(), num(lim).c_str(), num(p).c_str(), num(pin).c_str(),
                  num(pout).c_str(), Enum::between(s, lim - w, lim + w));
    }
    std::printf("}\n");
    std::fflush(stdout);
  }
  return 0;
}

// ------------------------------------------------------------------ trace capture
// stderr goes to a pipe; a thread reads it and stamps each line with the time
// since the start of the job.
struct Tracer {
  int fd[2] = {-1, -1};
  int saved = -1;
  std::thread th;
  std::mutex mu;
  std::condition_variable cv;
  std::vector<std::pair<double, std::string>> lines;
  std::atomic<long long> t0{0};
  long long seen_mark = -1;

  static long long now_ns() {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now().time_since_epoch()).count();
  }
  void start() {
    if (pipe(fd) != 0) { std::perror("pipe"); std::exit(1); }
    saved = dup(2);
    dup2(fd[1], 2);
    setvbuf(stderr, nullptr, _IONBF, 0);
    th = std::thread([this] {
      std::string cur;
      char buf[4096];
      for (;;) {
        const ssize_t k = read(fd[0], buf, sizeof buf);
        if (k <= 0) break;
        const long long now = now_ns();
        for (ssize_t q = 0; q < k; ++q) {
          if (buf[q] != '\n') { cur += buf[q]; continue; }
          std::lock_guard<std::mutex> g(mu);
          if (cur.rfind("#MARK ", 0) == 0) {
            seen_mark = std::atoll(cur.c_str() + 6);
            cv.notify_all();
          } else if (cur.rfind("H=", 0) == 0) {
            lines.emplace_back((now - t0.load()) * 1e-9, cur);
          } else {
            cur += '\n';
            (void)!write(saved, cur.data(), cur.size());
          }
          cur.clear();
        }
      }
    });
  }
  void begin(Clock::time_point t) {
    std::lock_guard<std::mutex> g(mu);
    lines.clear();
    t0 = std::chrono::duration_cast<std::chrono::nanoseconds>(t.time_since_epoch()).count();
  }
  void stop() {  // stderr back, end of the reader
    dup2(saved, 2);
    close(fd[1]);
    th.join();
  }
  // wait until every line written before now has been read
  std::vector<std::pair<double, std::string>> collect(long long id) {
    std::fprintf(stderr, "#MARK %lld\n", id);
    std::unique_lock<std::mutex> g(mu);
    cv.wait(g, [&] { return seen_mark == id; });
    return lines;
  }
};

static int mode_run() {
  Tracer tr;
  tr.start();
  std::string line;
  long long job = 0;
  while (std::getline(std::cin, line)) {
    if (line.empty()) continue;
    std::istringstream in(line);
    std::string id, stat;
    double budget, young_frac, plan_frac, rel_goal, fourier_min;
    int hmax, r, c;
    in >> id >> stat >> budget >> young_frac >> plan_frac >> rel_goal >> fourier_min >> hmax >> r >> c;
    std::vector<std::vector<int>> t(r, std::vector<int>(c));
    long long tot = 0;
    for (auto& row : t)
      for (auto& v : row) { in >> v; tot += v; }
    const bool chisq = stat == "chisq";
    B::Options opt;
    opt.rel_goal = rel_goal;
    opt.fourier_min = fourier_min;
    opt.hmax = hmax;

    const auto start = Clock::now();
    tr.begin(start);
    D::Net net;
    double statistic = 0;
    if (!D::setup_net(t, chisq, 1, tot, net, statistic)) {
      std::printf("{\"id\": \"%s\", \"error\": \"degenerate\"}\n", id.c_str());
      std::fflush(stdout);
      continue;
    }
    B::Prob P = D::bounds_problem(net);
    auto at = [&](double s) {
      return start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(s));
    };
    P.has_deadline = true;
    // Young's bound
    B::Bounds by;
    P.deadline = at(young_frac * budget);
    const auto ty0 = Clock::now();
    B::young_bounds(P, by);
    const auto ty1 = Clock::now();
    const bool young_cut = ty1 > P.deadline;
    // the plan and the Fourier method (from an empty interval)
    P.deadline = at(budget);
    const double left = budget - secs(start, ty1);
    B::Plan F = B::fourier_plan(P, by, opt, plan_frac > 0 ? plan_frac * budget : std::max(0.0, left));
    const auto tp1 = Clock::now();
    B::Bounds bf;
    if (F.ok) B::fourier_bounds(P, F, opt, bf);
    const auto tf1 = Clock::now();
    const auto trace = tr.collect(++job);
    // the smallest lattice that the method could use (largest aliased mass
    // of the plan), with no limit of memory: the size that is missing when
    // the lattice is too large
    long long nfree = 0;
    if (F.too_large) {
      try {
        P.has_deadline = false;
        B::Lattice L;
        if (B::plan_best(P, F.G, F.t, 5e-2, 1LL << 60, L)) nfree = L.n;
      } catch (...) {
      }
    }

    std::ostringstream o;
    o << "{\"id\": \"" << id << "\", \"stat\": \"" << stat << "\", \"r\": " << net.r << ", \"c\": " << net.c
      << ", \"N\": " << net.N << ", \"statistic\": " << num(statistic) << ", \"lim\": " << num(P.lim)
      << ", \"margin\": " << num(P.margin) << ", \"budget\": " << num(budget)
      << ", \"young\": {\"lo\": " << num(by.lo) << ", \"hi\": " << num(by.hi)
      << ", \"seconds\": " << num(secs(ty0, ty1)) << ", \"cut\": " << (young_cut ? "true" : "false") << "}"
      << ", \"plan\": {\"ok\": " << (F.ok ? "true" : "false") << ", \"too_large\": " << (F.too_large ? "true" : "false")
      << ", \"n\": " << (F.ok ? F.L.n : 0) << ", \"dims\": " << (F.ok ? F.L.D : 0)
      << ", \"est_seconds\": " << num(F.seconds) << ", \"goal\": " << num(F.goal)
      << ", \"seconds\": " << num(secs(ty1, tp1)) << ", \"n_no_limit\": " << nfree << ", \"M\": [";
    if (F.ok)
      for (size_t k = 0; k < F.L.M.size(); ++k) o << (k ? ", " : "") << F.L.M[k];
    o << "]}, \"fourier\": {\"lo\": " << num(bf.lo) << ", \"hi\": " << num(bf.hi)
      << ", \"seconds\": " << num(secs(tp1, tf1)) << "}"
      << ", \"total_seconds\": " << num(secs(start, tf1)) << ", \"trace\": [";
    for (size_t k = 0; k < trace.size(); ++k) {
      const std::string& s = trace[k].second;
      int H = 0;
      long long n = 0;
      double T0 = 0, per = 0, alias = 0, outside = 0, lo = 0, hi = 0;
      std::sscanf(s.c_str(), "H=%d n=%lld T0=%lf period=%lf aliased=%lf outside=%lf bounds [%lf, %lf]", &H, &n, &T0,
                  &per, &alias, &outside, &lo, &hi);
      // [time, H, p_lower, p_upper, aliased mass, mass outside the period]
      o << (k ? ", " : "") << "[" << num(trace[k].first) << ", " << H << ", " << num(lo) << ", " << num(hi) << ", "
        << num(alias) << ", " << num(outside) << "]";
    }
    o << "]}";
    std::printf("%s\n", o.str().c_str());
    std::fflush(stdout);
  }
  tr.stop();
  return 0;
}

int main(int argc, char** argv) {
  if (argc >= 2 && std::string(argv[1]) == "enum") return mode_enum(argc, argv);
  if (argc >= 2 && std::string(argv[1]) == "run") return mode_run();
  std::fprintf(stderr, "usage: bounds enum r c R.. C.. max_tables | bounds run < jobs\n");
  return 1;
}
