"""Writes build/exactcounts: a copy of core/exactcounts with operation counters.

Each change is a text replacement that must match the expected number of
times, so the script stops when the core has changed. The counters do not
change the results (run.py compares the p-values of the two builds).
usage: python3 make_counted.py
"""
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[2] / "core" / "exactcounts"
OUT = HERE / "build" / "exactcounts"

COUNTERS = """
// ---- counters of experiments/bench/review4 (not in the core)
struct TailCount {
  // why a tail is summed from its end: 0 = no tail to update (first call,
  // or the last one was at an end of the support), 1 = the update is longer than the
  // last sum, 2 = a step leaves the inside of the support, 3 = the bound of
  // the rounding error is above the limit
  long long sums[4] = {0, 0, 0, 0}, terms[4] = {0, 0, 0, 0};
  long long calls = 0, steps = 0;          // tails asked (not 0 or 1), update steps
  long long direct_sums = 0, direct_terms = 0;  // sums of the method Direct
  long long rows = 0, nodes = 0;           // rows and loop nodes visited
};
inline TailCount tail_count;
inline double tail_rel_tol = 1e-13;        // limit of the error bound (core: kRelTol)
struct RankCount {  // one entry per level of dp_pass
  std::vector<long long> work, stored, nonzero;
};
inline RankCount rank_count;
struct MergeStep { bool fwd; int stage; long long states, pairs, entries; double tables; };
inline std::vector<MergeStep> merge_steps;
"""

# file -> [(old text, new text, number of matches)]
PATCHES = {
    "tail_update.hpp": [
        ("#include <cstdlib>\n", "#include <cstdlib>\n#include <vector>\n", 1),
        ("namespace exactcounts {\n\n// Method of the tails", "namespace exactcounts {\n" + COUNTERS +
         "\n// Method of the tails", 1),
        ("  int64_t sums = 0, steps = 0;  // counts (diagnostic)\n",
         "  int64_t sums = 0, steps = 0;  // counts (diagnostic)\n  int why = 0;\n", 1),
        ("    work += cnt;\n    last_cost = cnt;\n",
         "    work += cnt;\n    last_cost = cnt;\n    ++tail_count.sums[why];\n    tail_count.terms[why] += cnt;\n", 1),
        ("    if (!inside(m + dm, e + de))\n      return false;\n    ++steps;\n",
         "    if (!inside(m + dm, e + de)) {\n      why = 2;\n      return false;\n    }\n    ++steps;\n"
         "    ++tail_count.steps;\n    why = 3;\n", 1),
        ("err <= kRelTol * acc.hi", "err <= tail_rel_tol * acc.hi", 1),
        ("    if (valid) {\n      const int64_t dist",
         "    ++tail_count.calls;\n    why = valid ? 1 : 0;\n    if (valid) {\n      const int64_t dist", 1),
    ],
    "multinomial.hpp": [
        ("  double t = std::exp(binom_lpmf(M, y, w, hs)), acc = t;\n",
         "  double t = std::exp(binom_lpmf(M, y, w, hs)), acc = t;\n  ++tail_count.direct_sums;\n"
         "  ++tail_count.direct_terms;\n", 2),
        ("    const double r = static_cast<double>(y) / (M - y + 1) * down;\n    t *= r;\n    acc += t;\n",
         "    const double r = static_cast<double>(y) / (M - y + 1) * down;\n    t *= r;\n    acc += t;\n"
         "    ++tail_count.direct_terms;\n", 1),
        ("    const double r = static_cast<double>(M - y) / (y + 1) * up;\n    t *= r;\n    acc += t;\n",
         "    const double r = static_cast<double>(M - y) / (y + 1) * up;\n    t *= r;\n    acc += t;\n"
         "    ++tail_count.direct_terms;\n", 1),
        ("    auto psi = [&](int y) { return g(1, y) + g(0, M - y); };\n",
         "    ++tail_count.rows;\n    auto psi = [&](int y) { return g(1, y) + g(0, M - y); };\n", 1),
        ("    auto phi = [&](int x) { return g(c, x) + f(c - 1, M - x); };\n    const double lim = limit_exact + margin",
         "    ++tail_count.nodes;\n    auto phi = [&](int x) { return g(c, x) + f(c - 1, M - x); };\n"
         "    const double lim = limit_exact + margin", 1),
    ],
    "table2k.hpp": [
        ("      ++work;\n      acc += t;\n      if (!tail) continue;\n",
         "      ++work;\n      ++tail_count.direct_terms;\n      acc += t;\n      if (!tail) continue;\n", 1),
        ("    ha[a] = ya; hb[a] = yb;\n", "    ha[a] = ya; hb[a] = yb;\n    ++tail_count.rows;\n", 1),
    ],
    "ranks.hpp": [
        ("    mv.clear();\n    int jlo = INT_MAX, jhi = INT_MIN;\n",
         "    mv.clear();\n    const std::int64_t work0 = work;\n    int jlo = INT_MAX, jhi = INT_MIN;\n", 1),
        ("    cur = std::move(nx);\n    R -= ci;\n",
         "    {\n      long long st = 0, nz = 0;\n      for (const auto& row : nx.v) {\n"
         "        st += (long long)row.size();\n        for (double v : row) nz += v > 0;\n      }\n"
         "      rank_count.work.push_back(work - work0);\n      rank_count.stored.push_back(st);\n"
         "      rank_count.nonzero.push_back(nz);\n    }\n    cur = std::move(nx);\n    R -= ci;\n", 1),
    ],
    # n = number of distinct partial tables (rows in their original order)
    # that an entry or a transition stands for
    "rxc.hpp": [
        ('#include "rxc_bounds.hpp"\n', '#include "rxc_bounds.hpp"\n#include "tail_update.hpp"\n', 1),
        ("struct Trans { int child; double g, h; };", "struct Trans { int child; double g, h; double n = 1; };", 1),
        ("using Ent = std::pair<double, double>;      // (T, mass)\n",
         "struct Ent {\n  double first, second, n = 1;  // T, mass, partial tables\n"
         "  bool operator<(const Ent& o) const { return first != o.first ? first < o.first : second < o.second; }\n};\n", 1),
        ("    if (v[k].first - v[o].first <= eps) v[o].second += v[k].second;\n",
         "    if (v[k].first - v[o].first <= eps) { v[o].second += v[k].second; v[o].n += v[k].n; }\n", 1),
        ("    for (auto& e : items) add(e.first, e.second);\n", "    for (auto& e : items) add(e.first, e.second, e.n);\n", 1),
        ("  void add(double T, double w) {\n", "  void add(double T, double w, double n) {\n", 1),
        ("{ grow(); add(T, w); return; }", "{ grow(); add(T, w, n); return; }", 1),
        ("val[i] = {T, 0.0}; used", "val[i] = {T, 0.0, 0.0}; used", 1),
        ("    val[i].second += w;\n", "    val[i].second += w;\n    val[i].n += n;\n", 1),
        ("    tmp.push_back({node(k_ + 1, yv.data()), gg, lh});\n",
         "    double mult = 1;  // orderings of the values in each run of equal rows\n"
         "    for (int i = 0; i < r; i += runl_[i]) {\n      const int e = i + runl_[i];\n"
         "      for (int q = 1; q <= runl_[i]; ++q) mult *= q;\n      for (int p = i; p < e;) {\n"
         "        int q = p + 1;\n        while (q < e && xv[q] == xv[p]) ++q;\n"
         "        for (int z = 2; z <= q - p; ++z) mult /= z;\n        p = q;\n      }\n    }\n"
         "    tmp.push_back({node(k_ + 1, yv.data()), gg, lh, mult});\n", 1),
        ("tmp[t].g - tmp[n - 1].g <= eps) tmp[n - 1].h += h;\n",
         "tmp[t].g - tmp[n - 1].g <= eps) { tmp[n - 1].h += h; tmp[n - 1].n += tmp[t].n; }\n", 1),
        ("w.acc.add(A[q].first + e.g, A[q].second * e.h);", "w.acc.add(A[q].first + e.g, A[q].second * e.h, A[q].n * e.n);", 1),
        ("w.acc.add(B[q].first + e.g, B[q].second * e.h);", "w.acc.add(B[q].first + e.g, B[q].second * e.h, B[q].n * e.n);", 1),
        ("            tick_work(w, hi - lo + 1);\n", "            tick_work(w, hi - lo + 1);\n            npairs_ += hi - lo;\n", 2),
        ("  std::vector<Worker> W;\n",
         "  std::vector<Worker> W;\n  long long npairs_ = 0;\n"
         "  void note_step(bool fwd, int stage, const std::vector<std::vector<Ent>>& X) {\n"
         "    MergeStep m{fwd, stage, 0, npairs_, 0, 0.0};\n"
         "    for (const auto& v : X) {\n      m.states += !v.empty();\n      m.entries += (long long)v.size();\n"
         "      for (const auto& e : v) m.tables += e.n;\n    }\n    merge_steps.push_back(m);\n    npairs_ = 0;\n  }\n", 1),
        ("        L.swap(nxL);\n        ++a;\n", "        L.swap(nxL);\n        ++a;\n        note_step(true, a, L);\n", 1),
        ("        --b;\n        costB = -1;\n", "        --b;\n        costB = -1;\n        note_step(false, b, F);\n", 1),
    ],
}


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    shutil.copytree(CORE, OUT)
    for name, reps in PATCHES.items():
        path = OUT / name
        s = path.read_text()
        for old, new, count in reps:
            got = s.count(old)
            if got != count:
                raise SystemExit(f"{name}: {got} matches instead of {count} for:\n{old}")
            s = s.replace(old, new)
        path.write_text(s)


if __name__ == "__main__":
    main()
