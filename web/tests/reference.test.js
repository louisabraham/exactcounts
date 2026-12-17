// The shared reference cases of the library (core/tests/reference_cases.json),
// which the Python and R packages also test, run with the WebAssembly module.
import assert from "node:assert/strict";
import { test } from "node:test";

import { close, loadApi, readJson, ROOT } from "./helpers.js";

const ec = await loadApi();
const cases = readJson(ROOT, "core", "tests", "reference_cases.json");

// the call of the case, as tools/make_reference_cases.py does it in Python
function run(c) {
  const opts = { max_seconds: Infinity };
  for (const key of ["stat", "lam", "y", "method", "variant", "alternative", "pooled"]) if (key in c) opts[key] = c[key];
  const f = ec[c.test];
  if ("table" in c) return f(c.table, opts);
  if (c.test === "mann_whitney_test") return f(c.x, c.y, opts);
  if ((c.test === "ks_test" || c.test === "cvm_test") && "y" in c) return f(c.x, null, opts);
  return f(c.x, c.p, opts);
}

test("there are reference cases for every test", () => {
  const names = new Set(cases.map((c) => c.test));
  for (const t of ["multinomial_test", "table_test", "ks_test", "cvm_test", "watson_test", "mann_whitney_test", "barnard_test", "boschloo_test"])
    assert.ok(names.has(t), t);
});

for (const [i, c] of cases.entries()) {
  const { test: name, statistic, pvalue, exact, ...args } = c;
  test(`case ${i}: ${name} ${JSON.stringify(args)}`, () => {
    const r = run(c);
    assert.equal(r.exact, exact);
    assert.ok(close(r.pvalue, pvalue, 1e-9), `pvalue ${r.pvalue} != ${pvalue}`);
    assert.ok(close(r.statistic, statistic, 1e-9, 1e-12), `statistic ${r.statistic} != ${statistic}`);
    assert.ok(r.p_lower <= r.pvalue && r.pvalue <= r.p_upper);
  });
}
