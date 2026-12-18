// Fisher's test and the mid-p of 2 x 2 tables in JavaScript (src/tables.js)
// against SciPy (python_cases.json) and the module; the margins and the
// expected counts.
import assert from "node:assert/strict";
import { join } from "node:path";
import { test } from "node:test";

import { close, DIST, loadApi, readJson, WEB } from "./helpers.js";

const T = await import(join(DIST, "tables.js"));
const { lgamma } = await import(join(DIST, "lgamma.js"));
const data = readJson(WEB, "tests", "python_cases.json");
const ec = await loadApi();

test("Fisher's test and the mid-p of 2 x 2 tables, against SciPy and the module", () => {
  assert.ok(data.fisher22.length >= 5);
  for (const c of data.fisher22) {
    const f = T.fisher22(c.table);
    assert.ok(close(f.p.p, c.fisher, 1e-9), `Fisher ${JSON.stringify(c.table)}: ${f.p.p} != ${c.fisher}`);
    assert.ok(close(f.midp.p, c.midp, 1e-9), `mid-p ${JSON.stringify(c.table)}: ${f.midp.p} != ${c.midp}`);
    assert.ok(close(f.p.p, ec.table_test(c.table).pvalue, 1e-9));
    assert.ok(f.midp.p <= f.p.p);
  }
});

test("Fisher's test of a large 2 x 2 table, in logs", () => {
  // p is at least the probability of the observed table, and at most that
  // probability times the number of tables
  const t = [[400000, 300000], [300000, 400000]];
  const f = T.fisher22(t);
  assert.equal(f.p.p, 0);
  const lchoose = (n, k) => lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
  const lobs = (lchoose(700000, 400000) + lchoose(700000, 300000) - lchoose(1400000, 700000)) / Math.LN10;
  assert.ok(f.p.log10p < -5000, `${f.p.log10p}`);
  assert.ok(f.p.log10p >= lobs - 1e-6 && f.p.log10p <= lobs + Math.log10(700001) + 1e-6, `${f.p.log10p} vs ${lobs}`);
  assert.ok(f.midp.log10p <= f.p.log10p);
  const g = T.fisher22([[3000, 2900], [2950, 3050]]);
  assert.ok(close(g.p.p, ec.table_test([[3000, 2900], [2950, 3050]]).pvalue, 1e-8));
});

test("margins and expected counts", () => {
  const t = [[9, 3], [4, 8]];
  assert.deepEqual(T.margins(t), { rows: [12, 12], cols: [13, 11], N: 24 });
  assert.deepEqual(T.expected(t), [[6.5, 5.5], [6.5, 5.5]]);
});
