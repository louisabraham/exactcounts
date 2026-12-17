// The tests of each kind of data, and one row of results for each: the
// statistic, the exact p-value (from the WebAssembly module), the approximate
// p-value (src/approx.js), the method and the time.
//
// Kinds: "t22" (2 x 2 table), "rxc" (r x c table), "mult" (counts with
// expected probabilities), "ord2k" (ordered categories, 2 x k table), "ordp"
// (ordered categories, counts with expected probabilities).
// Data: tables { rowNames, colNames, cells }; lists { names, counts, probs }.
import {
  chi2Sf,
  cvmTableWeights,
  expected,
  fisher22,
  kolmogorovSf,
  mannWhitneyNormal,
  margins,
  ordWeights,
  tableChi2,
  weightedChi2Sf,
} from "./approx.js";

const lamText = (lam) => (Math.abs(lam - 2 / 3) < 1e-12 ? "2/3" : String(Number(lam.toPrecision(4))));

// The tests of a kind: { id, name, explain }
export function planTests(kind, settings = {}) {
  const lam = settings.lam ?? 2 / 3;
  switch (kind) {
    case "t22":
      return [
        { id: "fisher", name: "Fisher's exact test", explain: "Two-sided. Orders the tables by their probability. The usual exact test of a 2 × 2 table." },
        { id: "fisher_greater", name: "Fisher's test, odds ratio > 1", explain: "One-sided. Tests if the top-left count is larger than expected." },
        { id: "fisher_less", name: "Fisher's test, odds ratio < 1", explain: "One-sided. Tests if the top-left count is smaller than expected." },
        { id: "midp", name: "Fisher's test, mid-p", explain: "Two-sided. Counts half of the probability of the tables that tie with the data. Less conservative." },
        { id: "chisq", name: "Pearson X² test", explain: "Orders the tables by Pearson's X². The approximation is the χ² test." },
        { id: "yates", name: "χ² test with Yates' correction", explain: "Pearson's X² with a continuity correction. An approximation only." },
        { id: "g", name: "G-test", explain: "Orders the tables by the log-likelihood ratio G." },
        { id: "barnard", name: "Barnard's test", explain: "Unconditional: does not fix the totals of the outcomes. Often more powerful than Fisher's test." },
        { id: "boschloo", name: "Boschloo's test", explain: "Unconditional, with Fisher's p-value as the statistic. At least as powerful as Fisher's test." },
      ];
    case "rxc":
      return [
        { id: "fisher", name: "Fisher–Freeman–Halton test", explain: "Fisher's exact test for larger tables. Orders the tables by their probability." },
        { id: "chisq", name: "Pearson X² test", explain: "Orders the tables by Pearson's X². The approximation is the χ² test." },
        { id: "g", name: "G-test", explain: "Orders the tables by the log-likelihood ratio G." },
      ];
    case "mult":
      return [
        { id: "chisq", name: "Pearson X² test", explain: "The usual goodness-of-fit statistic." },
        { id: "llr", name: "G-test", explain: "The log-likelihood ratio statistic." },
        { id: "cressie_read", name: `Cressie–Read test (λ = ${lamText(lam)})`, explain: "A power divergence, between X² (λ = 1) and G (λ = 0)." },
        { id: "prob", name: "Exact multinomial test", explain: "Orders the outcomes by their probability. There is no χ² approximation." },
      ];
    case "ord2k":
      return [
        { id: "mw", name: "Mann–Whitney test", explain: "Tests if the values of one group tend to be higher. Uses mid-ranks for the ties." },
        { id: "ks", name: "Kolmogorov–Smirnov test", explain: "The largest gap between the cumulative shares of the two groups." },
        { id: "cvm", name: "Cramér–von Mises test", explain: "The sum of the squared gaps between the cumulative shares." },
      ];
    case "ordp":
      return [
        { id: "ks", name: "Kolmogorov–Smirnov test", explain: "The largest gap between the observed and the expected cumulative counts." },
        { id: "cvm", name: "Cramér–von Mises test", explain: "The sum of the squared gaps of the cumulative counts." },
        { id: "ad", name: "Anderson–Darling test", explain: "As Cramér–von Mises, with more weight on the two ends of the scale." },
        { id: "watson", name: "Watson test", explain: "For categories on a circle (months, directions). The first category has no effect." },
      ];
    default:
      return [];
  }
}

const transpose = (t) => t[0].map((_, j) => t.map((r) => r[j]));
const sum = (a) => a.reduce((s, v) => s + v, 0);

// The exact result of the module, as a row field
const exactOf = (r) => ({
  pvalue: r.pvalue,
  p_lower: r.p_lower,
  p_upper: r.p_upper,
  exact: r.exact,
  method: r.method,
  note: r.note,
});

// Runs one test. ec: the API of exactcounts.js.
export function runTest(ec, kind, data, settings, id) {
  const plan = planTests(kind, settings).find((t) => t.id === id);
  const row = { id, name: plan.name, explain: plan.explain, stat: null, exact: null, approx: null, error: null, ms: 0 };
  const opts = { max_seconds: settings.maxSeconds ?? 10 };
  const t0 = performance.now();
  try {
    compute(ec, kind, data, settings, id, opts, row);
  } catch (e) {
    row.error = { kind: e.kind || "error", message: String(e.message || e) };
  }
  row.ms = performance.now() - t0;
  return row;
}

function compute(ec, kind, data, settings, id, opts, row) {
  const lam = settings.lam ?? 2 / 3;
  if (kind === "t22" || kind === "rxc") {
    const t = data.cells;
    const chi = tableChi2(t);
    const df = chi.df;
    const dfText = `χ², ${df} df`;
    if (id === "fisher") {
      const r = ec.table_test(t, { ...opts, stat: "prob" });
      row.stat = { label: "P(table)", value: Math.exp(-r.statistic) };
      row.exact = exactOf(r);
    } else if (id === "fisher_greater" || id === "fisher_less") {
      const r = ec.table_test(t, { ...opts, alternative: id === "fisher_less" ? "less" : "greater" });
      row.stat = { label: "top-left count", value: r.statistic };
      row.exact = exactOf(r);
    } else if (id === "midp") {
      const f = fisher22(t);
      row.stat = { label: "P(table)", value: Math.exp(-ec.table_test(t, { ...opts, stat: "prob" }).statistic) };
      row.exact = { pvalue: f.midp.p, p_lower: f.midp.p, p_upper: f.midp.p, exact: true, method: "sum", note: "", log10p: f.midp.log10p };
    } else if (id === "chisq") {
      const r = ec.table_test(t, { ...opts, stat: "chisq" });
      row.stat = { label: "X²", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...chi.x2p, label: dfText };
    } else if (id === "yates") {
      const y = tableChi2(t, { yates: true });
      row.stat = { label: "X² (Yates)", value: y.x2 };
      row.approx = { ...y.x2p, label: dfText };
    } else if (id === "g") {
      const r = ec.table_test(t, { ...opts, stat: "llr" });
      row.stat = { label: "G", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...chi.gp, label: dfText };
    } else if (id === "barnard" || id === "boschloo") {
      // rows of the page: the groups; the library: the groups are the columns
      const tt = transpose(t);
      const r = id === "barnard" ? ec.barnard_test(tt, opts) : ec.boschloo_test(tt, opts);
      row.stat = id === "barnard" ? { label: "z (Wald)", value: r.statistic } : { label: "Fisher's one-sided p", value: r.statistic };
      row.exact = exactOf(r);
    }
    return;
  }
  if (kind === "mult") {
    const { counts: x, probs: p } = data;
    const r = ec.multinomial_test(x, p, { ...opts, stat: id, lam });
    row.stat = { label: { chisq: "X²", llr: "G", cressie_read: "CR", prob: "−log P" }[id], value: r.statistic };
    row.exact = exactOf(r);
    if (id !== "prob") {
      const df = p.filter((v) => v > 0).length - 1;
      row.approx = { ...chi2Sf(r.statistic, df), label: `χ², ${df} df` };
    }
    return;
  }
  if (kind === "ord2k") {
    const [x, y] = data.cells;
    const n1 = sum(x);
    const n2 = sum(y);
    if (id === "mw") {
      const r = ec.mann_whitney_test(x, y, opts);
      row.stat = { label: "U", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...mannWhitneyNormal(x, y, r.statistic).p, label: "normal, ties" };
    } else if (id === "ks") {
      const r = ec.ks_test(x, null, { ...opts, y });
      row.stat = { label: "D", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...kolmogorovSf(Math.sqrt((n1 * n2) / (n1 + n2)) * r.statistic), label: "Smirnov limit" };
    } else if (id === "cvm") {
      const r = ec.cvm_test(x, null, { ...opts, y });
      row.stat = { label: "W²", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...weightedChi2Sf(cvmTableWeights(x, y), r.statistic), label: "limit law" };
    }
    return;
  }
  if (kind === "ordp") {
    const { counts: x, probs: p } = data;
    const n = sum(x);
    if (id === "ks") {
      const r = ec.ks_test(x, p, opts);
      row.stat = { label: "D", value: r.statistic };
      row.exact = exactOf(r);
      row.approx = { ...kolmogorovSf(Math.sqrt(n) * r.statistic), label: "Kolmogorov limit" };
    } else if (id === "cvm" || id === "ad") {
      const r = ec.cvm_test(x, p, { ...opts, stat: id });
      row.stat = { label: id === "ad" ? "A²" : "W²", value: r.statistic };
      row.exact = exactOf(r);
      if (Number.isFinite(r.statistic)) row.approx = { ...weightedChi2Sf(ordWeights(p, id), r.statistic), label: "limit law" };
    } else if (id === "watson") {
      const r = ec.watson_test(x, p, opts);
      row.stat = { label: "U²", value: r.statistic };
      row.exact = exactOf(r);
      if (Number.isFinite(r.statistic)) row.approx = { ...weightedChi2Sf(ordWeights(p, "watson"), r.statistic), label: "limit law" };
    }
  }
}

// Facts about the data, shown above the results: [{ label, value, warn }]
export function describe(kind, data) {
  const out = [];
  if (kind === "t22" || kind === "rxc" || kind === "ord2k") {
    const t = data.cells;
    const { N } = margins(t);
    out.push({ label: "Total", value: N });
    if (kind !== "ord2k") {
      const E = expected(t).flat();
      const below = E.filter((e) => e < 5).length;
      out.push({ label: "Smallest expected count", value: Math.min(...E), digits: 3 });
      if (below) out.push({ label: "Expected counts below 5", value: `${below} of ${E.length}`, warn: true });
    }
    if (kind === "t22") {
      const [[a, b], [c, d]] = t;
      const or = (a * d) / (b * c);
      out.push({ label: "Odds ratio", value: Number.isFinite(or) ? or : b * c === 0 && a * d > 0 ? Infinity : NaN, digits: 3 });
    }
  } else {
    const { counts: x, probs: p } = data;
    const n = sum(x);
    const E = p.map((v) => v * n).filter((e) => e > 0);
    out.push({ label: "Total n", value: n });
    out.push({ label: "Categories", value: x.length });
    if (kind === "mult") {
      const below = E.filter((e) => e < 5).length;
      out.push({ label: "Smallest expected count", value: Math.min(...E), digits: 3 });
      if (below) out.push({ label: "Expected counts below 5", value: `${below} of ${E.length}`, warn: true });
    }
  }
  return out;
}

// The decision at alpha: "reject", "keep" or "undecided" (an interval that
// contains alpha), or null.
export function decision(row, alpha, which) {
  if (which === "approx") {
    if (!row.approx || Number.isNaN(row.approx.p)) return null;
    return row.approx.p < alpha ? "reject" : "keep";
  }
  if (!row.exact) return null;
  if (row.exact.p_upper < alpha) return "reject";
  if (row.exact.p_lower >= alpha) return "keep";
  return "undecided";
}
