// The logic of the page without a browser: the parsing of typed and pasted
// data, the formats, and the rows of results of every example.
import assert from "node:assert/strict";
import { join } from "node:path";
import { test } from "node:test";

import { close, DIST, loadApi } from "./helpers.js";

const P = await import(join(DIST, "parse.js"));
const F = await import(join(DIST, "format.js"));
const { EXAMPLES } = await import(join(DIST, "examples.js"));
const { planTests, runTest, decision, describe } = await import(join(DIST, "suite.js"));
const ec = await loadApi();

test("counts: integers >= 0, with clear messages", () => {
  assert.deepEqual(P.parseCount("12"), { value: 12 });
  assert.deepEqual(P.parseCount(""), { value: 0 });
  assert.deepEqual(P.parseCount(" 3.0 "), { value: 3 });
  assert.deepEqual(P.parseCount("1,234"), { value: 1234 });
  assert.deepEqual(P.parseCount("1 234 567"), { value: 1234567 });
  assert.match(P.parseCount("2.5").error, /not a whole number/);
  assert.match(P.parseCount("-1").error, /negative/);
  assert.match(P.parseCount("abc").error, /not a number/);
  assert.match(P.parseCount("3e10").error, /too large/);
});

test("probabilities: decimals, fractions, percentages, weights", () => {
  assert.equal(P.parseProb("0.25").value, 0.25);
  assert.equal(P.parseProb("9/16").value, 0.5625);
  assert.equal(P.parseProb("25%").value, 0.25);
  assert.equal(P.parseProb("0,25").value, 0.25);
  assert.equal(P.parseProb("9").value, 9);
  assert.match(P.parseProb("").error, /Enter a probability/);
  assert.match(P.parseProb("-0.1").error, /negative/);
  assert.match(P.parseProb("x").error, /not a number/);
  assert.match(P.parseAlpha("1.5").error, /between 0 and 1/);
  assert.equal(P.parseLambda("2/3").value, 2 / 3);
  assert.match(P.parseLambda("-2").error, /above −1/);
});

test("pasted tables: tabs, commas, semicolons, names", () => {
  assert.deepEqual(P.parseBlock("1\t2\n3\t4\n"), [
    ["1", "2"],
    ["3", "4"],
  ]);
  assert.deepEqual(P.parseBlock('"a";"b"\r\n1;2'), [
    ["a", "b"],
    ["1", "2"],
  ]);
  const t = P.interpretTable(P.parseBlock(",Cured,Not cured\nDrug,9,3\nPlacebo,4,8"));
  assert.deepEqual(t, { rowNames: ["Drug", "Placebo"], colNames: ["Cured", "Not cured"], cells: [["9", "3"], ["4", "8"]] });
  const u = P.interpretTable(P.parseBlock("9 3\n4 8"));
  assert.deepEqual(u, { rowNames: null, colNames: null, cells: [["9", "3"], ["4", "8"]] });
  const v = P.interpretTable(P.parseBlock("A\t9\t3\nB\t4\t8"));
  assert.deepEqual(v.rowNames, ["A", "B"]);
  assert.equal(v.colNames, null);
});

test("pasted lists: counts, names, probabilities, a row of counts", () => {
  assert.deepEqual(P.interpretCounts(P.parseBlock("315\n108\n101\n32")), { names: null, counts: ["315", "108", "101", "32"], probs: null });
  assert.deepEqual(P.interpretCounts(P.parseBlock("Category\tCount\tp\nA\t315\t9/16\nB\t108\t3/16")), {
    names: ["A", "B"],
    counts: ["315", "108"],
    probs: ["9/16", "3/16"],
  });
  assert.deepEqual(P.interpretCounts(P.parseBlock("5,8,9,8,10,20")).counts, ["5", "8", "9", "8", "10", "20"]);
  assert.deepEqual(P.interpretCounts(P.parseBlock("a\tb\tc\td\n1\t2\t3\t4")), { names: ["a", "b", "c", "d"], counts: ["1", "2", "3", "4"], probs: null });
});

test("formats of p-values and statistics", () => {
  assert.equal(F.formatP(3.2e-20), "3.20 × 10⁻²⁰");
  assert.equal(F.formatP(0.04123), "0.0412");
  assert.equal(F.formatP(0.351), "0.351");
  assert.equal(F.formatP(1), "1");
  assert.equal(F.formatP(0.00099996), "1.00 × 10⁻³");
  assert.equal(F.formatP({ p: 0, log10p: -450.5 }), "3.16 × 10⁻⁴⁵¹");
  assert.equal(F.formatP({ p: 0, log10p: -Infinity }), "0");
  assert.equal(F.formatP(NaN), "—");
  assert.equal(F.formatP(0.049987, 4), "0.04999");
  assert.equal(F.formatStat(4.195804195804196), "4.196");
  assert.equal(F.formatStat(506.5), "506.5");
  assert.equal(F.formatStat(12), "12");
  assert.equal(F.formatStat(Infinity), "∞");
  assert.equal(F.formatStat(1.5e-7), "1.500 × 10⁻⁷");
  assert.equal(F.formatTime(0.4), "< 1 ms");
  assert.equal(F.formatTime(1530), "1.5 s");
  assert.equal(F.formatInt(1234567), "1 234 567");
});

// the data of an example, as the page gives it to the suite
function exampleData(ex) {
  if (ex.cells) return { rowNames: ex.rowNames, colNames: ex.colNames, cells: ex.cells };
  const k = ex.counts.length;
  const probs = ex.equal ? Array(k).fill(1 / k) : ex.probs.map((s) => P.parseProb(s).value);
  return { names: ex.names, counts: ex.counts, probs };
}
const keyOf = (kind, ex) => (kind === "ord" ? (ex.mode === "2k" ? "ord2k" : "ordp") : kind);
const settings = { maxSeconds: 10, lam: 2 / 3 };

for (const [kind, list] of Object.entries(EXAMPLES))
  for (const ex of list)
    test(`example ${kind}/${ex.id}: every test gives a result`, () => {
      const key = keyOf(kind, ex);
      const data = exampleData(ex);
      if (!ex.cells) assert.ok(Math.abs(data.probs.reduce((a, b) => a + b, 0) - 1) < 1e-6, "probabilities sum to 1");
      assert.ok(describe(key, data).length > 0);
      for (const t of planTests(key, settings)) {
        const row = runTest(ec, key, data, settings, t.id);
        assert.equal(row.error, null, `${t.id}: ${row.error && row.error.message}`);
        assert.ok(row.exact || row.approx, t.id);
        if (row.exact) assert.ok(row.exact.p_lower >= 0 && row.exact.p_upper <= 1 && row.exact.p_lower <= row.exact.p_upper);
        if (row.approx) assert.ok(row.approx.p >= 0 && row.approx.p <= 1, `${t.id}: ${row.approx.p}`);
      }
    });

test("the clinical trial: the chi-squared test and the exact test differ at 0.05", () => {
  const ex = EXAMPLES.t22.find((e) => e.id === "trial");
  const data = exampleData(ex);
  const row = runTest(ec, "t22", data, settings, "chisq");
  assert.ok(close(row.exact.pvalue, 0.09953271926619611, 1e-12));
  assert.ok(close(row.approx.p, 0.040524128286505194, 1e-10));
  assert.equal(decision(row, 0.05, "exact"), "keep");
  assert.equal(decision(row, 0.05, "approx"), "reject");
  // Barnard and Boschloo: the groups are the rows of the page, the columns of the library
  const b = runTest(ec, "t22", data, settings, "barnard");
  assert.ok(close(b.exact.pvalue, ec.barnard_test([[9, 4], [3, 8]], { max_seconds: Infinity }).pvalue, 1e-12));
  const fisher = runTest(ec, "t22", data, settings, "fisher");
  assert.ok(close(fisher.stat.value, Math.exp(-ec.table_test(data.cells).statistic), 1e-12));
  const midp = runTest(ec, "t22", data, settings, "midp");
  assert.ok(midp.exact.pvalue < fisher.exact.pvalue);
});

test("certified bounds: an interval is undecided when it contains alpha", () => {
  const row = { exact: { p_lower: 0.04, p_upper: 0.06, exact: false } };
  assert.equal(decision(row, 0.05, "exact"), "undecided");
  assert.equal(decision(row, 0.1, "exact"), "reject");
  assert.equal(decision(row, 0.01, "exact"), "keep");
});

test("a time limit gives an error row with its kind, not a crash", () => {
  const x = Array.from({ length: 40 }, (_, i) => (i < 20 ? 100300 : 99700));
  const row = runTest(ec, "ordp", { names: x.map(String), counts: x, probs: Array(40).fill(1 / 40) }, { maxSeconds: 0.2 }, "ks");
  assert.equal(row.error.kind, "time_limit");
  assert.ok(row.ms < 2000);
});
