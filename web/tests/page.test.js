// The logic of the page without a browser: the parsing of typed and pasted
// data, the formats, the rows of results of every example, and the head of
// index.html (the analytics script and the Content Security Policy).
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { close, DIST, loadApi } from "./helpers.js";

const P = await import(join(DIST, "parse.js"));
const F = await import(join(DIST, "format.js"));
const { EXAMPLES } = await import(join(DIST, "examples.js"));
const { planTests, runTest, decision, describe } = await import(join(DIST, "suite.js"));
const { snippets } = await import(join(DIST, "snippets.js"));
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
        assert.ok(row.exact, t.id);
        assert.ok(row.exact.p_lower >= 0 && row.exact.p_upper <= 1 && row.exact.p_lower <= row.exact.p_upper);
        assert.equal("approx" in row, false);
      }
    });

// the code for R and Python: one placeholder per count, the functions of the
// packages, the options of the page, and none of the counts
const FUNCTIONS = {
  fisher: "table_test", fisher_greater: "table_test", fisher_less: "table_test", chisq: "table_test", g: "table_test",
  midp: "fisher_midp", barnard: "barnard_test", boschloo: "boschloo_test", llr: "multinomial_test",
  cressie_read: "multinomial_test", prob: "multinomial_test", mw: "mann_whitney_test", ks: "ks_test",
  cvm: "cvm_test", ad: "cvm_test", watson: "watson_test",
};
for (const [kind, list] of Object.entries(EXAMPLES))
  for (const ex of list)
    test(`example ${kind}/${ex.id}: the code for R and Python`, () => {
      const key = keyOf(kind, ex);
      const data = exampleData(ex);
      const ids = planTests(key, settings).map((t) => t.id);
      const code = snippets(key, data, { maxSeconds: 7, lam: 0.5 }, ids);
      const counts = ex.cells ? ex.cells.flat() : ex.counts;
      const data_lines = (c, ph) => c.split("\n").filter((l) => !l.trimStart().startsWith("#") && l.includes(ph));
      for (const [lang, ph, ms] of [["r", "NA", "max_seconds = 7"], ["python", "None", "max_seconds=7"]]) {
        const c = code[lang];
        const n = data_lines(c, ph).reduce((a, l) => a + (l.match(new RegExp(`\\b${ph}\\b`, "g")) ?? []).length, 0);
        assert.equal(n, counts.length, `${lang}: one placeholder per count`);
        for (const id of ids) {
          const fn = FUNCTIONS[key === "mult" && id === "chisq" ? "prob" : id];
          assert.ok(c.includes(`${fn}(`), `${lang}: ${fn}`);
          assert.ok(c.includes(JSON.stringify(planTests(key, { lam: 0.5 }).find((t) => t.id === id).name)), `${lang}: name of ${id}`);
        }
        assert.ok(c.includes(ms), `${lang}: max_seconds`);
        if (ids.includes("cressie_read")) assert.ok(c.includes(lang === "r" ? "lambda = 0.5" : "lam=0.5"), `${lang}: lambda`);
        // no count of the data in the lines of the data
        for (const l of data_lines(c, ph)) assert.doesNotMatch(l.replace(/#.*$/, ""), /\d/, `${lang}: ${l}`);
      }
    });

test("the tests of each kind, with no approximation", () => {
  assert.deepEqual(
    planTests("t22").map((t) => t.id),
    ["fisher", "fisher_greater", "fisher_less", "midp", "chisq", "g", "barnard", "boschloo"],
  );
  for (const key of ["t22", "rxc", "mult", "ord2k", "ordp"])
    for (const t of planTests(key)) assert.doesNotMatch(`${t.name} ${t.explain}`, /approximat|Yates/i);
  for (const list of Object.values(EXAMPLES)) for (const ex of list) assert.doesNotMatch(ex.text, /approximat/i);
});

test("the clinical trial: the exact X² test keeps the null at 0.05, Fisher's one-sided test rejects it", () => {
  const ex = EXAMPLES.t22.find((e) => e.id === "trial");
  const data = exampleData(ex);
  const row = runTest(ec, "t22", data, settings, "chisq");
  assert.ok(close(row.exact.pvalue, 0.09953271926619611, 1e-12));
  assert.equal(decision(row, 0.05), "keep");
  assert.equal(decision(runTest(ec, "t22", data, settings, "fisher_greater"), 0.05), "reject");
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
  assert.equal(decision(row, 0.05), "undecided");
  assert.equal(decision(row, 0.1), "reject");
  assert.equal(decision(row, 0.01), "keep");
});

test("a time limit gives an error row with its kind, not a crash", () => {
  const x = Array.from({ length: 40 }, (_, i) => (i < 20 ? 100300 : 99700));
  const row = runTest(ec, "ordp", { names: x.map(String), counts: x, probs: Array(40).fill(1 / 40) }, { maxSeconds: 0.2 }, "ks");
  assert.equal(row.error.kind, "time_limit");
  assert.ok(row.ms < 2000);
});

test("index.html: the analytics script of the site, a CSP for PostHog (US), the data not captured", () => {
  const html = readFileSync(join(DIST, "index.html"), "utf8");
  assert.equal(html.split('<script defer src="/assets/js/ph.js"></script>').length, 2);
  const csp = html.match(/http-equiv="Content-Security-Policy"\s+content="([^"]+)"/)[1];
  const dir = Object.fromEntries(
    csp.split(";").map((d) => {
      const [k, ...v] = d.trim().split(/\s+/);
      return [k, v];
    }),
  );
  assert.deepEqual(dir["default-src"], ["'none'"]);
  assert.deepEqual(dir["script-src"], ["'self'", "https://us-assets.i.posthog.com"]);
  assert.deepEqual(dir["connect-src"], ["'self'", "https://us.i.posthog.com", "https://us-assets.i.posthog.com"]);
  assert.deepEqual(dir["img-src"], ["'self'", "data:", "https://us-assets.i.posthog.com"]);
  assert.deepEqual(dir["worker-src"], ["'self'", "blob:"]);
  assert.deepEqual(dir["style-src"], ["'self'", "'unsafe-inline'"]);
  for (const id of ["data-card", "results", "power-card"])
    assert.match(html, new RegExp(`<section class="[^"]*\\bph-no-capture\\b[^"]*"[^>]*id="${id}"`), id);
  assert.doesNotMatch(html, /no tracking|no cookies|sends no data|leaves|approximat/i);
});
