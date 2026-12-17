// The approximate p-values of the page (src/approx.js) against SciPy
// (python_cases.json), and the limit laws against the exact p-values of the
// module for large n.
import assert from "node:assert/strict";
import { join } from "node:path";
import { test } from "node:test";

import { close, DIST, loadApi, readJson, WEB } from "./helpers.js";

const A = await import(join(DIST, "approx.js"));
const data = readJson(WEB, "tests", "python_cases.json");
const ec = await loadApi();

test("chi-squared law, also below 1e-308", () => {
  for (const c of data.chi2) {
    const r = A.chi2Sf(c.x, c.df);
    assert.ok(close(r.log10p * Math.LN10, c.logp, 1e-10, 1e-14), `${c.x}, ${c.df}: ${r.log10p * Math.LN10} != ${c.logp}`);
    assert.ok(close(r.p, c.p, 1e-10, 1e-300));
  }
});

test("X^2, G, Yates and Fisher of tables", () => {
  for (const c of data.tables) {
    const r = A.tableChi2(c.table);
    assert.equal(r.df, c.df);
    assert.ok(close(r.x2, c.x2, 1e-12) && close(r.x2p.p, c.x2p, 1e-10), `X2 ${JSON.stringify(c.table)}`);
    assert.ok(close(r.g, c.g, 1e-12) && close(r.gp.p, c.gp, 1e-10), `G ${JSON.stringify(c.table)}`);
    if ("yates" in c) {
      const y = A.tableChi2(c.table, { yates: true });
      assert.ok(close(y.x2, c.yates, 1e-12) && close(y.x2p.p, c.yatesp, 1e-10), `Yates ${JSON.stringify(c.table)}`);
      const f = A.fisher22(c.table);
      assert.ok(close(f.p.p, c.fisher, 1e-9), `Fisher ${f.p.p} != ${c.fisher}`);
      assert.ok(close(f.midp.p, c.midp, 1e-9), `mid-p ${f.midp.p} != ${c.midp}`);
      // the same p-value as the module
      assert.ok(close(f.p.p, ec.table_test(c.table).pvalue, 1e-9));
    }
  }
});

test("Fisher's test of a large 2 x 2 table, in logs", () => {
  const t = [[400000, 300000], [300000, 400000]];
  const f = A.fisher22(t);
  assert.equal(f.p.p, 0);
  // log10 p near -6000; X^2 gives the same order of magnitude
  const x2 = A.tableChi2(t).x2p.log10p;
  assert.ok(f.p.log10p < -5000 && Math.abs(f.p.log10p - x2) / -x2 < 0.01, `${f.p.log10p} vs ${x2}`);
  const g = A.fisher22([[3000, 2900], [2950, 3050]]);
  assert.ok(close(g.p.p, ec.table_test([[3000, 2900], [2950, 3050]]).pvalue, 1e-8));
});

test("Kolmogorov's law", () => {
  for (const c of data.kolmogorov) assert.ok(close(A.kolmogorovSf(c.x).p, c.p, 1e-10, 1e-15), `${c.x}`);
});

test("Mann-Whitney, normal law with ties", () => {
  for (const c of data.mann_whitney) {
    const U = ec.mann_whitney_test(c.x, c.y).statistic;
    const Uy = c.x.reduce((a, b) => a + b, 0) * c.y.reduce((a, b) => a + b, 0) - U;
    assert.ok(close(U, c.U, 1e-12) || close(Uy, c.U, 1e-12));
    assert.ok(close(A.mannWhitneyNormal(c.x, c.y, U).p.p, c.p, 1e-10), `${JSON.stringify(c)}`);
  }
});

test("limit laws of CvM, AD and Watson: weights and saddlepoint", () => {
  for (const c of data.limit_laws) {
    const w = A.ordWeights(c.p, c.stat).sort((a, b) => a - b);
    assert.equal(w.length, c.weights.length);
    w.forEach((v, i) => assert.ok(close(v, c.weights[i], 1e-9), `${c.stat}: ${v} != ${c.weights[i]}`));
    const r = A.weightedChi2Sf(w, c.x);
    // Imhof's integral above 1e-8, the saddlepoint below
    const ok = c.pvalue > 1e-8 ? Math.abs(r.p - c.pvalue) < 1e-10 + 1e-6 * c.pvalue : Math.abs(r.p - c.pvalue) / c.pvalue < 0.1;
    assert.ok(ok, `${c.stat} ${c.x}: ${r.p} vs Imhof ${c.pvalue}`);
  }
  // equal weights: the chi-squared law
  assert.ok(close(A.weightedChi2Sf([0.5, 0.5, 0.5], 3).p, A.chi2Sf(6, 3).p, 1e-12));
});

test("limit laws and exact p-values agree for a large n", () => {
  const p = [0.2, 0.2, 0.2, 0.2, 0.2];
  const x = [430, 410, 380, 390, 390];
  for (const stat of ["cvm", "ad"]) {
    const r = ec.cvm_test(x, p, { stat, max_seconds: 30 });
    const a = A.weightedChi2Sf(A.ordWeights(p, stat), r.statistic).p;
    assert.ok(Math.abs(a - r.pvalue) / r.pvalue < 0.1, `${stat}: limit ${a}, exact ${r.pvalue}`);
  }
  // Watson: certified bounds at this n; the limit is inside them
  const u = ec.watson_test(x, p, { max_seconds: 30 });
  const aw = A.weightedChi2Sf(A.ordWeights(p, "watson"), u.statistic).p;
  assert.ok(u.p_lower <= aw && aw <= u.p_upper, `watson: limit ${aw}, bounds ${u.p_lower}, ${u.p_upper}`);
  const xw = [70, 50, 60, 70, 50];
  const uw = ec.watson_test(xw, p, { max_seconds: 30 });
  const aw2 = A.weightedChi2Sf(A.ordWeights(p, "watson"), uw.statistic).p;
  assert.ok(uw.exact && Math.abs(aw2 - uw.pvalue) / uw.pvalue < 0.1, `watson: limit ${aw2}, exact ${uw.pvalue}`);
  const xs = [60, 90, 120, 80, 50];
  const ys = [40, 80, 130, 100, 70];
  const c2 = ec.cvm_test(xs, null, { y: ys, max_seconds: 30 });
  const a2 = A.weightedChi2Sf(A.cvmTableWeights(xs, ys), c2.statistic).p;
  assert.ok(Math.abs(a2 - c2.pvalue) / c2.pvalue < 0.1, `cvm 2 x k: limit ${a2}, exact ${c2.pvalue}`);
});
