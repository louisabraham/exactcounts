// exactcounts in JavaScript: the C++ core compiled to WebAssembly, with the
// API of the Python package (python/src/exactcounts/). It runs in a browser,
// in a Web Worker and in Node.
//
//   import { load } from "./exactcounts.js";
//   const ec = await load();
//   ec.multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue;      // 0.3512...
//   ec.table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]]).pvalue;     // 0.1174...
//
// The functions and the options are those of the Python package; the options
// after the data are in an object: ks_test(x, null, { y, max_seconds }).
// Every test takes counts (integers >= 0), and returns a result
// { statistic, pvalue, p_lower, p_upper, exact, method, note, work }.
// max_seconds (default 60; Infinity or null: no limit): the p-value is exact
// if the computation ends in time; else the result has certified bounds
// p_lower <= p <= p_upper (exact is false, pvalue is p_upper), or the call
// throws an ExactCountsError with kind "time_limit".
//
// Differences from the Python package:
// - probabilities must sum to 1 (within 1e-6): there is no division by the sum;
// - threads must be 1 (one thread in WebAssembly);
// - max_seconds = 0 is an error (Python: a deprecated alias of no limit);
// - errors are ExactCountsError, with kind "invalid_argument",
//   "time_limit", "memory_limit", "interrupted" or "error".
import createExactCountsModule from "./exactcounts_wasm.mjs";
import { lgamma } from "./lgamma.js";

export const VERSION = "0.3.0"; // the version of the Python package with the same core

// The largest count and the largest total that the C++ core accepts.
export const MAX_COUNT = 2 ** 31 - 1;

export class ExactCountsError extends Error {
  constructor(kind, message) {
    super(message);
    this.name = "ExactCountsError";
    this.kind = kind;
  }
}

const invalid = (message) => new ExactCountsError("invalid_argument", message);

const TABULATE =
  "x holds the counts per category, not observations; to test observations, tabulate them first";

// ---- checks of the inputs (as python/src/exactcounts/_result.py)

export function counts(x, name = "x", kmin = 2) {
  if (!Array.isArray(x) && !ArrayBuffer.isView(x)) throw invalid(`${name} must be an array of counts`);
  const out = [];
  for (const v of x) {
    if (typeof v !== "number") throw invalid(`${name} must hold numbers (got ${JSON.stringify(v)}); ${TABULATE}`);
    if (!Number.isFinite(v) || v !== Math.floor(v) || v < 0 || v > MAX_COUNT)
      throw invalid(
        `${name} must hold integers >= 0 and <= 2**31 - 1 (got ${v}); ` + TABULATE.replace("x holds", `${name} holds`),
      );
    out.push(v);
  }
  if (out.length < kmin) throw invalid(`${name} must have at least ${kmin} categories`);
  return out;
}

export function probs(p, name = "p", k = null) {
  if (!Array.isArray(p) && !ArrayBuffer.isView(p)) throw invalid(`${name} must be an array of probabilities`);
  const out = Array.from(p, Number);
  if (out.length < 2) throw invalid(`${name} must have at least 2 categories`);
  if (k !== null && out.length !== k) throw invalid(`x and ${name} must have the same length`);
  if (!out.every((v) => Number.isFinite(v) && v >= 0)) throw invalid(`all entries of ${name} must be finite and >= 0`);
  const s = fsum(out);
  if (!(s > 0)) throw invalid(`${name} must have a positive sum`);
  if (Math.abs(s - 1) > 1e-6)
    throw invalid(`${name} must sum to 1 (its sum is ${s.toPrecision(6)}): ${name} holds the null probabilities`);
  return out;
}

// Sum with a compensation (Neumaier), as math.fsum for these short arrays.
export function fsum(a) {
  let s = 0;
  let c = 0;
  for (const v of a) {
    const t = s + v;
    c += Math.abs(s) >= Math.abs(v) ? s - t + v : v - t + s;
    s = t;
  }
  return s + c;
}

export function maxSeconds(v) {
  if (v === null || v === undefined) return Infinity;
  const f = Number(v);
  if (!(f > 0)) throw invalid("max_seconds must be > 0 (Infinity or null: no time limit)");
  return f;
}

function table(t, name = "table") {
  if (!Array.isArray(t)) throw invalid(`${name} must be a table of counts (an array of rows)`);
  const rows = t.map((row) => {
    if (!Array.isArray(row) && !ArrayBuffer.isView(row)) throw invalid(`${name} must be a table of counts (an array of rows)`);
    return counts(row, name, 1);
  });
  if (!rows.length || rows.some((row) => row.length !== rows[0].length)) throw invalid(`${name} must be rectangular`);
  return rows;
}

function oneOf(v, values, what) {
  if (!values.includes(v)) throw invalid(`${what} must be one of ${values.map((s) => `'${s}'`).join(", ")}`);
  return v;
}

const ALT = ["two-sided", "less", "greater"];
const STATS = ["chisq", "llr", "cressie_read", "prob"];

// ---- the module

let modulePromise = null;

// Loads the WebAssembly module (once) and returns the API.
// options: passed to the module factory (for example locateFile, or
// shouldInterrupt: a function that returns true to stop a computation).
export async function load(options = {}) {
  if (!modulePromise) modulePromise = createExactCountsModule(options);
  const M = await modulePromise;
  return makeApi(M);
}

function makeApi(M) {
  // a call of the core: the result, or an ExactCountsError
  const call = (name, ...args) => {
    const r = M[name](...args);
    if (r && r.error) throw new ExactCountsError(r.error, r.message);
    return r;
  };
  const result = (d) => ({
    statistic: d.statistic,
    pvalue: d.pvalue,
    p_lower: d.p_lower,
    p_upper: d.p_upper,
    exact: d.exact,
    method: d.method,
    note: d.note || "",
    work: d.work || 0,
    grid: d.grid || 0,
    below_theta: !!d.below_theta,
  });

  function multinomial_test(x, p, opts = {}) {
    const { stat = "chisq", lam = 2 / 3, method = "auto", theta = 0, rtol = 1e-8, max_seconds = 60, tol = 1e-3 } = opts;
    oneOf(method, ["auto", "bypass", "mitm", "dp"], "method");
    if (!(tol > 0)) throw invalid("tol must be > 0");
    const ms = maxSeconds(max_seconds);
    const xs = counts(x);
    const ps = probs(p, "p", xs.length);
    const r = call("multinomial_test", ps, xs, oneOf(stat, STATS, "stat"), Number(lam), method, Number(theta), Number(rtol), ms, Number(tol));
    return result({ ...r, statistic: multinomial_statistic(xs, ps, stat, lam), work: r.evaluations });
  }

  // as python/src/exactcounts/multinomial.py; for stat = "prob": -log P(X = x)
  function multinomial_statistic(x, p, stat = "chisq", lam = 2 / 3) {
    const xs = counts(x);
    const ps = probs(p, "p", xs.length);
    oneOf(stat, STATS, "stat");
    const n = xs.reduce((a, b) => a + b, 0);
    const m = ps.map((v) => n * v);
    if (xs.some((c, i) => m[i] === 0 && c > 0)) return Infinity;
    if (stat === "prob") {
      let s = lgamma(n + 1);
      xs.forEach((c, i) => {
        if (ps[i] > 0) s += c * Math.log(ps[i]) - lgamma(c + 1);
      });
      return -s;
    }
    let s = 0;
    if (stat === "chisq" || (stat === "cressie_read" && lam === 1)) {
      xs.forEach((c, i) => {
        if (m[i] > 0) s += (c - m[i]) ** 2 / m[i];
      });
      return s;
    }
    if (stat === "llr" || (stat === "cressie_read" && lam === 0)) {
      xs.forEach((c, i) => {
        if (c > 0) s += c * Math.log(c / m[i]);
      });
      return 2 * s;
    }
    if (!(lam > -1)) throw invalid("cressie_read needs lam > -1");
    xs.forEach((c, i) => {
      if (c > 0) s += c * ((c / m[i]) ** lam - 1);
    });
    return (2 / (lam * (lam + 1))) * s;
  }

  const exactMethod = (method) => oneOf(method, ["auto", "bypass", "mitm"], "method");

  function multinomial_cdf(t, p, n, opts = {}) {
    const { stat = "chisq", lam = 2 / 3, method = "auto" } = opts;
    return call("cdf", probs(p), Math.trunc(n), Number(t), oneOf(stat, STATS, "stat"), Number(lam), exactMethod(method)).value;
  }

  function multinomial_critical_value(alpha, p, n, opts = {}) {
    const { stat = "chisq", lam = 2 / 3, method = "auto" } = opts;
    return call("critical_value", probs(p), Math.trunc(n), Number(alpha), oneOf(stat, STATS, "stat"), Number(lam), exactMethod(method)).value;
  }

  function multinomial_power(q, p, n, opts = {}) {
    const { alpha = 0.05, stat = "chisq", lam = 2 / 3, t = null, method = "auto" } = opts;
    const ps = probs(p);
    const tt = t === null || t === undefined ? multinomial_critical_value(alpha, ps, n, { stat, lam, method }) : Number(t);
    return call("power", ps, probs(q, "q", ps.length), Math.trunc(n), tt, oneOf(stat, STATS, "stat"), Number(lam), exactMethod(method)).value;
  }

  // The most probable outcomes of Mult(n, p), with total mass >= 1 - eps.
  function multinomial_outcomes(p, n, opts = {}) {
    const { eps = 1e-10, max_outcomes = 10_000_000 } = opts;
    const ps = probs(p);
    const r = call("high_mass", ps, Math.trunc(n), Number(eps), Number(max_outcomes));
    const k = ps.length;
    const outcomes = [];
    for (let i = 0; i < r.x.length; i += k) outcomes.push(Array.from(r.x.subarray(i, i + k)));
    return { outcomes, probs: Array.from(r.prob), mass: r.mass };
  }

  // E f(X) to within eps, for X ~ Mult(n, p) and any f with 0 <= f <= 1:
  // [lower, upper] with upper - lower = 1 - mass <= eps.
  function multinomial_expectation(f, p, n, opts = {}) {
    const { outcomes, probs: w, mass } = multinomial_outcomes(p, n, opts);
    let s = 0;
    outcomes.forEach((x, i) => {
      const v = Number(f(x));
      if (!(v >= 0 && v <= 1)) throw invalid("f must take values in [0, 1]");
      s += v * w[i];
    });
    return [s, s + Math.max(0, 1 - mass)];
  }

  function table_test(t, opts = {}) {
    const { stat = "prob", alternative = "two-sided", threads = 1, max_seconds = 60 } = opts;
    oneOf(stat, ["prob", "chisq", "llr"], "stat");
    oneOf(alternative, ALT, "alternative");
    if (threads !== 1) throw invalid("threads must be 1 in WebAssembly (one thread)");
    const ms = maxSeconds(max_seconds);
    let rows = table(t);
    if (alternative !== "two-sided") {
      if (rows.length !== 2 || rows[0].length !== 2) throw invalid("alternative 'less' and 'greater' are for 2 x 2 tables only");
      return result(call("table_2xk", rows[0], rows[1], stat, ms, alternative));
    }
    rows = rows.filter((row) => row.some((v) => v > 0));
    const cols = rows.length ? rows[0].map((_, j) => j).filter((j) => rows.some((row) => row[j] > 0)) : [];
    rows = rows.map((row) => cols.map((j) => row[j]));
    if (rows.length < 2 || cols.length < 2) return result({ statistic: 0, pvalue: 1, p_lower: 1, p_upper: 1, exact: true, method: "trivial" });
    if (rows.length === 2 || cols.length === 2) {
      if (rows.length !== 2) rows = rows[0].map((_, j) => rows.map((row) => row[j]));
      return result(call("table_2xk", rows[0], rows[1], stat, ms, "two-sided"));
    }
    return result(call("table_rxc", rows, stat, 1, ms));
  }

  function mann_whitney_test(x, y, opts = {}) {
    const { alternative = "two-sided", max_seconds = 60 } = opts;
    oneOf(alternative, ALT, "alternative");
    const ms = maxSeconds(max_seconds);
    return result(call("rank_sum_ties", counts(x, "x", 1), counts(y, "y", 1), alternative, ms));
  }

  function table22(t) {
    const rows = table(t);
    if (rows.length !== 2 || rows[0].length !== 2) throw invalid("table must be 2 x 2");
    return rows;
  }

  function barnard_test(t, opts = {}) {
    const { alternative = "two-sided", pooled = true, n = 32, max_seconds = 60 } = opts;
    oneOf(alternative, ALT, "alternative");
    const ms = maxSeconds(max_seconds);
    return result(call("barnard", table22(t), alternative, !!pooled, Math.trunc(n), ms));
  }

  function boschloo_test(t, opts = {}) {
    const { alternative = "two-sided", n = 32, max_seconds = 60 } = opts;
    oneOf(alternative, ALT, "alternative");
    const ms = maxSeconds(max_seconds);
    return result(call("boschloo", table22(t), alternative, Math.trunc(n), ms));
  }

  // ks_test(x, p) or ks_test(x, null, { y }): p and the options can also be
  // given as ks_test(x, { p }) or ks_test(x, { y }).
  function split(p, opts) {
    if (p && !Array.isArray(p) && !ArrayBuffer.isView(p)) return [p.p ?? null, p];
    return [p ?? null, opts];
  }
  function oneOrTwo(p, y) {
    if ((p === null || p === undefined) === (y === null || y === undefined))
      throw invalid("give either p (null probabilities) or y (second row of a 2 x k table)");
  }
  function ordMethod(method) {
    return oneOf(method, ["auto", "dp", "binning"], "method");
  }

  function ks_test(x, p = null, opts = {}) {
    [p, opts] = split(p, opts);
    const { y = null, max_seconds = 60 } = opts;
    oneOrTwo(p, y);
    const ms = maxSeconds(max_seconds);
    const xs = counts(x);
    if (y === null || y === undefined) return result(call("ks_counts", xs, probs(p, "p", xs.length), ms));
    return result(call("ks_table", xs, counts(y, "y"), ms));
  }

  function cvm_test(x, p = null, opts = {}) {
    [p, opts] = split(p, opts);
    const { y = null, stat = "cvm", weights = "t", grid = 2000, method = "auto", max_seconds = 60 } = opts;
    oneOrTwo(p, y);
    oneOf(stat, ["cvm", "ad"], "stat");
    oneOf(weights, ["t", "p"], "weights");
    ordMethod(method);
    const ms = maxSeconds(max_seconds);
    const xs = counts(x);
    if (y === null || y === undefined)
      return result(call("cvm_counts", xs, probs(p, "p", xs.length), stat, weights, Math.trunc(grid), method, ms));
    if (stat !== "cvm") throw invalid("y (2 x k table) is for stat='cvm' only");
    return result(call("cvm_table", xs, counts(y, "y"), Math.trunc(grid), method, ms));
  }

  function watson_test(x, p, opts = {}) {
    const { cells = 1e7, method = "auto", variant = "choulakian", max_seconds = 60 } = opts;
    ordMethod(method);
    oneOf(variant, ["choulakian", "brown"], "variant");
    const ms = maxSeconds(max_seconds);
    const xs = counts(x);
    return result(call("watson_counts", xs, probs(p, "p", xs.length), Number(cells), method, variant, ms));
  }

  return {
    VERSION,
    multinomial_test,
    multinomial_statistic,
    multinomial_cdf,
    multinomial_critical_value,
    multinomial_power,
    multinomial_outcomes,
    multinomial_expectation,
    table_test,
    ks_test,
    cvm_test,
    watson_test,
    mann_whitney_test,
    barnard_test,
    boschloo_test,
    // the size of the memory of the module, in bytes
    heapBytes: () => M.heap_bytes(),
    // sets the function that the core calls about every 0.1 s; when it
    // returns true, the computation stops (ExactCountsError "interrupted")
    setInterrupt: (f) => {
      M.shouldInterrupt = f;
    },
  };
}
