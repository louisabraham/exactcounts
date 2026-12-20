// Time limits, interrupts and memory limits in WebAssembly: the core reads
// the clock (std::chrono::steady_clock) and calls the interrupt hook of the
// module; its C++ exceptions become ExactCountsError, and the module still
// works after them.
import assert from "node:assert/strict";
import { test } from "node:test";

import { loadApi } from "./helpers.js";

const ec = await loadApi();
const seconds = (f) => {
  const t = performance.now();
  try {
    return [f(), (performance.now() - t) / 1000];
  } catch (e) {
    return [e, (performance.now() - t) / 1000];
  }
};
// a KS test of more than 30 s
const X = Array.from({ length: 40 }, (_, i) => (i < 20 ? 100300 : 99700));
const P = Array(40).fill(1 / 40);
const slowKs = (max_seconds = Infinity) => ec.ks_test(X, P, { max_seconds });

test("a test with no bounds stops at its time limit", () => {
  const [e, s] = seconds(() => slowKs(0.2));
  assert.equal(e.name, "ExactCountsError");
  assert.equal(e.kind, "time_limit");
  assert.match(e.message, /max_seconds/);
  assert.ok(s < 2, `${s} s`);
});

test("a table gives certified bounds at its time limit", () => {
  const t = [
    [10, 12, 8, 15, 9],
    [14, 9, 11, 10, 13],
    [8, 15, 12, 9, 11],
    [12, 10, 14, 11, 8],
    [9, 13, 10, 12, 15],
  ];
  // 2 s: with 1 s, a slow CI runner had no time left for the bounds and gave [0, 1]
  const [r, s] = seconds(() => ec.table_test(t, { max_seconds: 2 }));
  assert.equal(r.exact, false);
  // The width depends on the speed of the machine (the Fourier method has the time that is left):
  // check that the bounds are valid and not trivial, not how narrow they are.
  assert.ok(0 < r.p_lower && r.p_lower <= r.p_upper && r.p_upper <= 1 && r.pvalue === r.p_upper, JSON.stringify(r));
  assert.match(r.note, /time limit/);
  assert.ok(s < 4, `${s} s`);
});

test("the interrupt hook stops a computation within about 0.1 s", () => {
  const t0 = performance.now();
  ec.setInterrupt(() => performance.now() - t0 > 300);
  try {
    const [e, s] = seconds(() => slowKs());
    assert.equal(e.kind, "interrupted", String(e));
    assert.ok(s > 0.25 && s < 1, `${s} s`);
  } finally {
    ec.setInterrupt(null);
  }
  assert.equal(ec.multinomial_test([3, 9, 8], [0.2, 0.3, 0.5]).pvalue, 0.3512014050379375);
});

test("an array larger than the memory gives a memory error, and the module still works", () => {
  const [e] = seconds(() => ec.watson_test([4000, 4100, 3900, 4050, 3950], Array(5).fill(0.2), { cells: 1e9, method: "binning" }));
  assert.equal(e.kind, "memory_limit", String(e));
  assert.match(e.message, /memory/);
  assert.equal(ec.table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]]).pvalue, 0.11743456635097475);
  assert.ok(ec.heapBytes() <= 2 ** 31);
});
