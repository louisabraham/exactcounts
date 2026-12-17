// The WebAssembly module against the Python package exactcounts, for calls
// with other options than the reference cases (python_cases.json, written by
// make_python_cases.py).
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { close, loadApi, readJson, ROOT, WEB } from "./helpers.js";

const ec = await loadApi();
const data = readJson(WEB, "tests", "python_cases.json");

test("the same version as the Python package", () => {
  const init = readFileSync(join(ROOT, "python", "src", "exactcounts", "__init__.py"), "utf8");
  const v = init.match(/__version__ = "([^"]+)"/)[1];
  assert.equal(ec.VERSION, v);
  assert.equal(data.version, v);
});

// Python call -> JavaScript call: the keyword arguments become the options
function run(fn, args, kwargs) {
  const opts = { ...kwargs };
  const f = ec[fn];
  switch (fn) {
    case "multinomial_test":
    case "watson_test":
      return f(args[0], args[1], { max_seconds: Infinity, ...opts });
    case "ks_test":
    case "cvm_test":
      return f(args[0], args[1] ?? null, { max_seconds: Infinity, ...opts });
    case "mann_whitney_test":
      return f(args[0], args[1], { max_seconds: Infinity, ...opts });
    case "table_test":
    case "barnard_test":
    case "boschloo_test":
      return f(args[0], { max_seconds: Infinity, ...opts });
    case "multinomial_critical_value":
    case "multinomial_cdf":
    case "multinomial_power":
      return { value: f(args[0], args[1], args[2], opts) };
    default:
      throw new Error(fn);
  }
}

for (const [i, c] of data.calls.entries()) {
  test(`python ${i}: ${c.fn} ${JSON.stringify(c.kwargs)}`, () => {
    const r = run(c.fn, c.args, c.kwargs);
    const e = c.result;
    if ("value" in e) {
      assert.ok(close(r.value, e.value, 1e-9), `${r.value} != ${e.value}`);
      return;
    }
    assert.equal(r.exact, e.exact);
    assert.equal(r.method, e.method);
    for (const key of ["pvalue", "p_lower", "p_upper"]) assert.ok(close(r[key], e[key], 1e-9), `${key} ${r[key]} != ${e[key]}`);
    if (e.statistic === null || e.statistic === Infinity) assert.equal(r.statistic, Infinity);
    else assert.ok(close(r.statistic, e.statistic, 1e-9, 1e-12), `statistic ${r.statistic} != ${e.statistic}`);
  });
}

test("multinomial_outcomes and multinomial_expectation", () => {
  const o = data.outcomes;
  const r = ec.multinomial_outcomes(o.p, o.n, { eps: o.eps });
  assert.equal(r.outcomes.length, o.count);
  assert.ok(close(r.mass, o.mass, 1e-12));
  assert.ok(r.outcomes.every((x) => x.length === 3 && x[0] + x[1] + x[2] === o.n));
  const [lo, hi] = ec.multinomial_expectation((x) => x[0] > Math.max(...x.slice(1)), [0.4, 0.35, 0.25], 50);
  assert.ok(close(lo, data.expectation[0], 1e-10) && close(hi, data.expectation[1], 1e-10));
});

test("the checks of the inputs", () => {
  const p = [0.2, 0.3, 0.5];
  for (const bad of [[2.7, 9, 8], [NaN, 9, 8], [-1, 9, 8], [2 ** 31, 9, 8], ["a", 9, 8], [Infinity, 9, 8]])
    assert.throws(() => ec.multinomial_test(bad, p), { name: "ExactCountsError", kind: "invalid_argument" });
  assert.throws(() => ec.multinomial_test([3, 9, 8], [0.2, 0.3, 0.6]), /sum to 1/);
  assert.throws(() => ec.ks_test([3, 9, 8], [0.2, 0.3, 0.5], { y: [1, 2, 3] }), /either p/);
  assert.throws(() => ec.table_test([[1, 2], [3]]), /rectangular/);
  assert.throws(() => ec.table_test([[1, 2], [3, 4]], { threads: 2 }), /threads/);
  assert.throws(() => ec.table_test([[1, 2], [3, 4]], { max_seconds: 0 }), /max_seconds/);
  assert.throws(() => ec.multinomial_test([3, 9, 8], p, { stat: "bad" }), /stat must be one of/);
  assert.throws(() => ec.barnard_test([[1, 2, 3], [3, 4, 5]]), /2 x 2/);
  // errors of the core come back as ExactCountsError, not as a crash of the module
  assert.throws(() => ec.cvm_test([1, 2, 0], [0.5, 0.5, 0], { stat: "ad" }), { kind: "invalid_argument" });
  assert.equal(ec.multinomial_test([3, 9, 8], p).pvalue, 0.3512014050379375);
});
