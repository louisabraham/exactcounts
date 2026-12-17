// The Web Worker of the page: it loads the WebAssembly module and runs the
// tests, one at a time, so that the page never freezes. The page stops a
// computation when it terminates this worker (and starts a new one).
//
// Messages from the page:
//   { type: "run", runId, kind, data, settings, ids }
//       answers { type: "start", runId, id } before each test,
//       { type: "row", runId, row } after it, then { type: "done", runId, heap }
//   { type: "power", runId, p, q, n, alpha, stat, lam }
//       answers { type: "power", runId, result } or { type: "power", runId, error }
// When the module is ready: { type: "ready", version }; if it does not load:
// { type: "fatal", message }.
import { load } from "./exactcounts.js";
import { runTest } from "./suite.js";

const api = load();

api.then(
  (ec) => self.postMessage({ type: "ready", version: ec.VERSION }),
  (e) => self.postMessage({ type: "fatal", message: String((e && e.message) || e) }),
);

self.onmessage = async (event) => {
  const msg = event.data;
  const ec = await api;
  if (msg.type === "run") {
    for (const id of msg.ids) {
      self.postMessage({ type: "start", runId: msg.runId, id });
      const row = runTest(ec, msg.kind, msg.data, msg.settings, id);
      self.postMessage({ type: "row", runId: msg.runId, row });
    }
    self.postMessage({ type: "done", runId: msg.runId, heap: ec.heapBytes() });
  } else if (msg.type === "power") {
    const t0 = performance.now();
    try {
      const o = { stat: msg.stat, lam: msg.lam };
      const t = ec.multinomial_critical_value(msg.alpha, msg.p, msg.n, o);
      const size = 1 - ec.multinomial_cdf(t, msg.p, msg.n, o);
      const power = ec.multinomial_power(msg.q, msg.p, msg.n, { ...o, t });
      self.postMessage({ type: "power", runId: msg.runId, result: { t, size, power, ms: performance.now() - t0 } });
    } catch (e) {
      self.postMessage({ type: "power", runId: msg.runId, error: String(e.message || e) });
    }
  }
};
