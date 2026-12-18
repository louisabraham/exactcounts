// Tables in JavaScript: the margins and the expected counts (for the facts
// above the results), and Fisher's test of a 2 x 2 table by sums of the
// hypergeometric law, for the mid-p (the module has no mid-p).
//
// A p-value is { p, log10p }: log10p keeps p-values below the smallest double
// (1e-308).
import { lgamma } from "./lgamma.js";

const pv = (logp) => ({ p: Math.exp(logp), log10p: logp / Math.LN10 });

export function margins(t) {
  const rows = t.map((r) => r.reduce((a, b) => a + b, 0));
  const cols = t[0].map((_, j) => t.reduce((a, r) => a + r[j], 0));
  const N = rows.reduce((a, b) => a + b, 0);
  return { rows, cols, N };
}

// Expected counts under independence
export function expected(t) {
  const { rows, cols, N } = margins(t);
  return t.map((r, i) => r.map((_, j) => (rows[i] * cols[j]) / N));
}

// Fisher's test of a 2 x 2 table [[a, b], [c, d]] by sums of the
// hypergeometric law of a: the two-sided p-value (tables with a
// probability <= that of the observed one, with a relative tolerance of
// 1e-7, as R's fisher.test) and the mid-p (half of the tables with the same
// probability). In logs: works for any total.
export function fisher22(t) {
  const [[a, b], [c, d]] = t;
  const r1 = a + b;
  const c1 = a + c;
  const N = a + b + c + d;
  const lo = Math.max(0, r1 + c1 - N);
  const hi = Math.min(r1, c1);
  if (hi === lo) return { p: pv(0), midp: { p: 0.5, log10p: Math.log10(0.5) } };
  const lchoose = (n, k) => lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
  const lden = lchoose(N, r1);
  const lpmf = (x) => lchoose(c1, x) + lchoose(N - c1, r1 - x) - lden;
  const lobs = lpmf(a);
  const tol = 1e-7;
  // from the mode outward, while the terms count
  const mode = Math.min(hi, Math.max(lo, Math.floor(((r1 + 1) * (c1 + 1)) / (N + 2))));
  const less = [];
  const tie = [];
  const visit = (lp) => {
    if (lp <= lobs + tol) {
      if (lp >= lobs - tol) tie.push(lp);
      else less.push(lp);
    }
  };
  const d0 = N - r1 - c1; // d of the table with a = 0
  let lp = lpmf(mode);
  visit(lp);
  for (let x = mode; x < hi; x++) {
    lp += Math.log((c1 - x) * (r1 - x)) - Math.log((x + 1) * (d0 + x + 1));
    visit(lp);
    if (lp < lobs - 50) break;
  }
  lp = lpmf(mode);
  for (let x = mode; x > lo; x--) {
    lp += Math.log(x * (d0 + x)) - Math.log((c1 - x + 1) * (r1 - x + 1));
    visit(lp);
    if (lp < lobs - 50) break;
  }
  const lse = (arr) => {
    if (!arr.length) return -Infinity;
    const m = Math.max(...arr);
    return m + Math.log(arr.reduce((s, v) => s + Math.exp(v - m), 0));
  };
  const lless = lse(less);
  const ltie = lse(tie);
  const lp2 = lse([lless, ltie].filter(Number.isFinite));
  const lmid = lse([lless, ltie + Math.log(0.5)].filter(Number.isFinite));
  return { p: pv(Math.min(0, lp2)), midp: pv(Math.min(0, lmid)) };
}
