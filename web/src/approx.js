// The usual approximate p-values, in JavaScript, to show next to the exact
// ones: the chi-squared law of X^2 and G, Yates' correction, the normal law of
// Mann-Whitney's U, Kolmogorov's limit law, and the limit laws of the
// discrete Cramer-von Mises, Anderson-Darling and Watson statistics
// (Choulakian, Lockhart and Stephens 1994). Also Fisher's mid-p for a 2 x 2
// table.
//
// A p-value is { p, log10p }: log10p keeps p-values below the smallest double
// (1e-308), for example X^2 = 2000 with 3 degrees of freedom.
import { lgamma } from "./lgamma.js";

const LN10 = Math.LN10;
const pv = (logp) => ({ p: Math.exp(logp), log10p: logp / LN10 });

// ---- the chi-squared and normal laws

// log Q(a, x): log of the regularized upper incomplete gamma function.
export function logGammaQ(a, x) {
  if (!(x > 0)) return 0;
  const lpre = -x + a * Math.log(x) - lgamma(a);
  if (x < a + 1) {
    // series of P(a, x)
    let sum = 1 / a;
    let term = 1 / a;
    for (let n = 1; n < 10000; n++) {
      term *= x / (a + n);
      sum += term;
      if (Math.abs(term) < Math.abs(sum) * 1e-17) break;
    }
    const P = Math.exp(lpre) * sum;
    return Math.log1p(-Math.min(P, 1));
  }
  // continued fraction of Q(a, x) (modified Lentz)
  const tiny = 1e-300;
  let b = x + 1 - a;
  let c = 1 / tiny;
  let d = 1 / b;
  let h = d;
  for (let i = 1; i < 10000; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b;
    if (Math.abs(d) < tiny) d = tiny;
    c = b + an / c;
    if (Math.abs(c) < tiny) c = tiny;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < 1e-16) break;
  }
  return lpre + Math.log(h);
}

// P(chi2_df >= x)
export function chi2Sf(x, df) {
  if (!(df > 0)) return { p: NaN, log10p: NaN };
  if (x === Infinity) return { p: 0, log10p: -Infinity };
  if (!(x > 0)) return { p: 1, log10p: 0 };
  return pv(logGammaQ(df / 2, x / 2));
}

// P(|Z| >= z), Z standard normal
export function normalSf2(z) {
  return chi2Sf(z * z, 1);
}

// log P(Z >= z), Z standard normal (any z)
function logNormSf(z) {
  if (z <= 0) return Math.log1p(-0.5 * Math.exp(logGammaQ(0.5, (z * z) / 2)));
  return Math.log(0.5) + logGammaQ(0.5, (z * z) / 2);
}

// ---- Kolmogorov's limit law: P(K >= lambda), K = sup |B(t)|

export function kolmogorovSf(lambda) {
  if (!(lambda > 0)) return { p: 1, log10p: 0 };
  if (lambda < 1) {
    // P(K < lambda) = sqrt(2 pi) / lambda * sum exp(-(2j - 1)^2 pi^2 / (8 lambda^2))
    let s = 0;
    for (let j = 1; j <= 20; j++) s += Math.exp(-((2 * j - 1) ** 2) * Math.PI ** 2 / (8 * lambda * lambda));
    const cdf = (Math.sqrt(2 * Math.PI) / lambda) * s;
    return pv(Math.log1p(-Math.min(cdf, 1)));
  }
  // P(K >= lambda) = 2 sum (-1)^(j-1) exp(-2 j^2 lambda^2), as exp(-2 lambda^2) * (...)
  let s = 0;
  for (let j = 1; j <= 100; j++) {
    const t = Math.exp(-2 * (j * j - 1) * lambda * lambda);
    s += (j % 2 ? 1 : -1) * t;
    if (t < 1e-17) break;
  }
  return pv(Math.log(2 * s) - 2 * lambda * lambda);
}

// ---- weighted sums of chi-squared variables

// P(sum_i lam_i chi2_1 >= x), lam_i > 0: the chi-squared law for one weight
// (or equal weights); else Imhof's (1961) integral, by quadrature, with an
// absolute error of about 1e-12; below 1e-8, the saddlepoint approximation
// of Lugannani and Rice (Kuonen 1999), with a relative error of a few
// percent.
export function weightedChi2Sf(lams, x) {
  const l = lams.filter((v) => v > 1e-14 * Math.max(...lams));
  if (!l.length) return { p: NaN, log10p: NaN };
  if (!(x > 0)) return { p: 1, log10p: 0 };
  const lmax = Math.max(...l);
  const lmin = Math.min(...l);
  if (lmax - lmin <= 1e-12 * lmax) return chi2Sf(x / lmax, l.length);
  const sp = saddlepointSf(l, x);
  if (sp.p < 1e-9) return sp;
  const im = imhofSf(l, x);
  return Number.isFinite(im) && im >= 1e-8 ? pv(Math.log(Math.min(1, im))) : sp;
}

// 16-point Gauss-Legendre nodes and weights on [-1, 1]
const GL_X = [
  0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438, 0.755404408355003,
  0.8656312023878318, 0.9445750230732326, 0.9894009349916499,
];
const GL_W = [
  0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767, 0.1246289712555339,
  0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
];

// Imhof: P(Q >= x) = 1/2 + (1/pi) int_0^inf g(u) sin(theta(u)) du, with
// g = 1 / (u rho(u)). The integral is a sum over intervals of at most half a
// period, up to a point U; the tail after U is two terms of its expansion
// (integration by parts): g cos(theta) / theta' + (g / theta')' sin(theta) /
// theta'. It stops when the next term, about g / (U^2 |theta'|^3), is below
// 1e-13. NaN if it needs too many intervals.
function imhofSf(l, x) {
  const theta = (u) => l.reduce((a, v) => a + 0.5 * Math.atan(v * u), -0.5 * x * u);
  const d1 = (u) => l.reduce((a, v) => a + (0.5 * v) / (1 + v * v * u * u), -0.5 * x);
  const d2 = (u) => -l.reduce((a, v) => a + (v ** 3 * u) / (1 + v * v * u * u) ** 2, 0);
  const g = (u) => Math.exp(-l.reduce((a, v) => a + 0.25 * Math.log1p(v * v * u * u), 0)) / u;
  const dlogg = (u) => -1 / u - l.reduce((a, v) => a + (0.5 * v * v * u) / (1 + v * v * u * u), 0);
  const f = (u) => Math.sin(theta(u)) * g(u);
  const lmax = Math.max(...l);
  const lmin = Math.min(...l);
  const half = (2 * Math.PI) / x;
  let s = 0;
  let a = 0;
  for (let i = 0; i < 200000; i++) {
    const L = a < 20 / lmin ? Math.min(half, 0.5 / lmax) : half;
    const b = a + L;
    const c = 0.5 * (a + b);
    const h = 0.5 * L;
    for (let j = 0; j < 8; j++) s += GL_W[j] * h * (f(c - h * GL_X[j]) + f(c + h * GL_X[j]));
    a = b;
    if (a > 20 / lmin) {
      const t1 = d1(a);
      const ga = g(a);
      if (ga / (a * a * Math.abs(t1) ** 3) < 1e-13) {
        const th = theta(a);
        const dq = (ga * dlogg(a) * t1 - ga * d2(a)) / (t1 * t1); // (g / theta')'
        s += (ga * Math.cos(th)) / t1 + (dq * Math.sin(th)) / t1;
        return 0.5 + s / Math.PI;
      }
    }
  }
  return NaN;
}

function saddlepointSf(l, x) {
  const lmax = Math.max(...l);
  const K = (s) => -0.5 * l.reduce((a, v) => a + Math.log1p(-2 * v * s), 0);
  const K1 = (s) => l.reduce((a, v) => a + v / (1 - 2 * v * s), 0);
  const K2 = (s) => l.reduce((a, v) => a + (2 * v * v) / (1 - 2 * v * s) ** 2, 0);
  const k1 = K1(0);
  const k2 = K2(0);
  if (Math.abs(x - k1) < 1e-4 * Math.sqrt(k2)) {
    // near the mean: the limit of the formula
    const k3 = 8 * l.reduce((a, v) => a + v ** 3, 0);
    return pv(Math.log(0.5 - k3 / (6 * Math.sqrt(2 * Math.PI) * k2 ** 1.5)));
  }
  // the saddlepoint s: K'(s) = x, s < 1 / (2 lmax); bisection, then Newton
  let hi = 1 / (2 * lmax);
  let lo = Math.min(0, -l.length / (2 * x)) * 2 - 1;
  while (K1(lo) > x) lo *= 2;
  let s = 0;
  for (let i = 0; i < 200; i++) {
    s = 0.5 * (lo + hi);
    if (K1(s) > x) hi = s;
    else lo = s;
    if (hi - lo < 1e-15 * Math.max(1, Math.abs(s))) break;
  }
  for (let i = 0; i < 3; i++) {
    const ns = s - (K1(s) - x) / K2(s);
    if (ns < 1 / (2 * lmax) && Number.isFinite(ns)) s = ns;
  }
  const w = Math.sign(s) * Math.sqrt(Math.max(0, 2 * (s * x - K(s))));
  const u = s * Math.sqrt(K2(s));
  // P = Q(w) + phi(w) (1 / u - 1 / w), computed in logs for a large w
  const lphi = -0.5 * w * w - 0.5 * Math.log(2 * Math.PI);
  const lq = logNormSf(w);
  const r = 1 / u - 1 / w;
  const logp = lq + Math.log1p(Math.exp(lphi - lq) * r);
  if (!Number.isFinite(logp)) return pv(lq);
  return pv(Math.min(0, logp));
}

// ---- eigenvalues and eigenvectors of a symmetric matrix (Jacobi):
// { values, vectors } with A = V diag(values) V^T

export function symEigenvalues(A) {
  return symEigen(A).values;
}

function symEigen(A) {
  const n = A.length;
  const a = A.map((row) => row.slice());
  const v = A.map((_, i) => A.map((__, j) => (i === j ? 1 : 0)));
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] ** 2;
    if (off < 1e-30) break;
    for (let p = 0; p < n; p++)
      for (let q = p + 1; q < n; q++) {
        if (Math.abs(a[p][q]) < 1e-300) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1);
        const s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = a[k][p];
          const akq = a[k][q];
          a[k][p] = c * akp - s * akq;
          a[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = a[p][k];
          const aqk = a[q][k];
          a[p][k] = c * apk - s * aqk;
          a[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = v[k][p];
          const vkq = v[k][q];
          v[k][p] = c * vkp - s * vkq;
          v[k][q] = s * vkp + c * vkq;
        }
      }
  }
  return { values: a.map((row, i) => row[i]), vectors: v };
}

// The weights of the limit law sum_i lam_i chi2_1 of Z^T M Z / n, where
// Z_c / sqrt(n) tends to B(P_c), B a Brownian bridge (c = 0 .. m-1):
// the eigenvalues of S M S, S = Sigma^(1/2), Sigma_ij = P_min (1 - P_max).
export function quadFormWeights(P, M) {
  const m = P.length;
  const Sigma = P.map((_, i) => P.map((__, j) => P[Math.min(i, j)] * (1 - P[Math.max(i, j)])));
  const { values, vectors: V } = symEigen(Sigma);
  const sq = values.map((v) => Math.sqrt(Math.max(v, 0)));
  const S = P.map((_, i) => P.map((__, j) => V[i].reduce((a, vik, k) => a + vik * sq[k] * V[j][k], 0)));
  const SM = S.map((row) => P.map((_, j) => row.reduce((a, sik, k) => a + sik * M[k][j], 0)));
  const B = SM.map((row) => P.map((_, j) => row.reduce((a, v, k) => a + v * S[k][j], 0)));
  for (let i = 0; i < m; i++) for (let j = 0; j < i; j++) B[i][j] = B[j][i] = 0.5 * (B[i][j] + B[j][i]);
  return symEigenvalues(B).filter((v) => v > 1e-13);
}

const cumsum = (a) => {
  let s = 0;
  return a.map((v) => (s += v));
};

// Limit law of the discrete Cramer-von Mises ("cvm"), Anderson-Darling ("ad")
// and Watson ("watson") statistics of multinomial counts with the null p
// (weights t_c = (p_c + p_{c+1}) / 2, as cvm_test and watson_test).
export function ordWeights(p, stat) {
  const k = p.length;
  const P = cumsum(p).slice(0, k - 1);
  const t = p.map((v, i) => (v + p[(i + 1) % k]) / 2).slice(0, k - 1);
  const M = P.map(() => P.map(() => 0));
  if (stat === "watson") {
    for (let i = 0; i < k - 1; i++) for (let j = 0; j < k - 1; j++) M[i][j] = (i === j ? t[i] : 0) - t[i] * t[j];
  } else {
    for (let i = 0; i < k - 1; i++) M[i][i] = stat === "ad" ? t[i] / (P[i] * (1 - P[i])) : t[i];
  }
  return quadFormWeights(P, M);
}

// The same for the Cramer-von Mises statistic of a 2 x k table: the weights
// are the column shares h_c = c_c / N at the pooled cumulative shares H_c.
export function cvmTableWeights(x, y) {
  const cnt = x.map((v, i) => v + y[i]);
  const N = cnt.reduce((a, b) => a + b, 0);
  const h = cnt.map((v) => v / N);
  const keep = [];
  const H = cumsum(h);
  for (let c = 0; c < cnt.length - 1; c++) if (H[c] > 0 && H[c] < 1 && h[c] > 0) keep.push(c);
  const P = keep.map((c) => H[c]);
  const M = keep.map((c, i) => keep.map((_, j) => (i === j ? h[c] : 0)));
  return quadFormWeights(P, M);
}

// ---- tables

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

// Pearson's X^2 and G of a table, with (r - 1)(c - 1) degrees of freedom
// (rows and columns with a total of 0 are left out).
export function tableChi2(t, { yates = false } = {}) {
  const { rows, cols } = margins(t);
  const ri = rows.map((v, i) => (v > 0 ? i : -1)).filter((i) => i >= 0);
  const cj = cols.map((v, j) => (v > 0 ? j : -1)).filter((j) => j >= 0);
  const u = ri.map((i) => cj.map((j) => t[i][j]));
  const df = (ri.length - 1) * (cj.length - 1);
  if (df < 1) return { x2: 0, g: 0, df: 0, x2p: { p: 1, log10p: 0 }, gp: { p: 1, log10p: 0 } };
  const E = expected(u);
  let x2 = 0;
  let g = 0;
  u.forEach((r, i) =>
    r.forEach((o, j) => {
      const e = E[i][j];
      let d = o - e;
      if (yates && df === 1) d = Math.sign(d) * Math.max(0, Math.abs(d) - Math.min(0.5, Math.abs(d)));
      x2 += (d * d) / e;
      if (o > 0) g += o * Math.log(o / e);
    }),
  );
  g *= 2;
  return { x2, g, df, x2p: chi2Sf(x2, df), gp: chi2Sf(g, df) };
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

// ---- Mann-Whitney: the normal law with the correction for ties and the
// continuity correction (as R's wilcox.test with correct = TRUE, and
// scipy.stats.mannwhitneyu with method = "asymptotic"). Two-sided.
export function mannWhitneyNormal(x, y, U) {
  const n1 = x.reduce((a, b) => a + b, 0);
  const n2 = y.reduce((a, b) => a + b, 0);
  const N = n1 + n2;
  let ties = 0;
  x.forEach((v, i) => {
    const t = v + y[i];
    ties += t * t * t - t;
  });
  const mu = (n1 * n2) / 2;
  const v = ((n1 * n2) / 12) * (N + 1 - ties / (N * (N - 1)));
  if (!(v > 0)) return { z: 0, p: { p: 1, log10p: 0 } };
  const z = Math.max(0, Math.abs(U - mu) - 0.5) / Math.sqrt(v);
  const r = normalSf2(z);
  return { z, p: r.p > 1 ? { p: 1, log10p: 0 } : r };
}
