// Formats of the numbers on the page: p-values (3.2 × 10⁻²⁰), statistics and
// times. The text uses Unicode superscripts, so a copy keeps the format.

const SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
const sup = (n) => String(n).replace(/[-0-9]/g, (c) => SUP[c]);

// m × 10^e from log10 of a positive number, with `digits` significant digits
function sciFromLog10(l, digits = 3) {
  let e = Math.floor(l);
  let m = 10 ** (l - e);
  let ms = m.toPrecision(digits);
  if (Number(ms) >= 10) {
    e += 1;
    m /= 10;
    ms = m.toPrecision(digits);
  }
  return `${ms} × 10${sup(e)}`;
}

// A p-value: a number, or { p, log10p } (log10p keeps p-values below 1e-308;
// log10p = -Infinity: exactly 0). `digits`: significant digits.
export function formatP(v, digits = 3) {
  const p = typeof v === "number" ? v : v ? v.p : NaN;
  const l = typeof v === "number" ? NaN : v ? v.log10p : NaN;
  if (p === null || p === undefined || Number.isNaN(p)) return "—";
  if (p >= 1) return "1";
  if (p >= 0.001) return p.toPrecision(digits);
  if (p > 0) return sciFromLog10(Math.log10(p), digits);
  if (Number.isFinite(l)) return sciFromLog10(l, digits);
  if (l === -Infinity) return "0";
  return "< 10⁻³⁰⁸"; // a p-value below the smallest double
}

// A statistic: about 4 significant digits.
export function formatStat(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "—";
  if (v === Infinity) return "∞";
  if (v === -Infinity) return "−∞";
  if (v === 0) return "0";
  const a = Math.abs(v);
  if (a >= 1e6 || a < 1e-4) return (v < 0 ? "−" : "") + sciFromLog10(Math.log10(a), 4);
  if (Number.isInteger(v) && a < 1e6) return (v < 0 ? "−" : "") + String(a);
  const s = Number(a.toPrecision(4)).toString();
  return (v < 0 ? "−" : "") + s;
}

export function formatTime(ms) {
  if (ms === null || ms === undefined) return "";
  if (ms < 1) return "< 1 ms";
  if (ms < 1000) return `${Math.round(ms)} ms`;
  if (ms < 60000) return `${(ms / 1000).toFixed(1)} s`;
  const s = Math.round(ms / 1000);
  return `${Math.floor(s / 60)} min ${s % 60} s`;
}

// A probability or a share, for the inputs: `digits` significant digits,
// with no trailing zeros (0.5625, 0.333333).
export function formatShare(v, digits = 6) {
  if (!Number.isFinite(v)) return "";
  return Number(v.toPrecision(digits)).toString();
}

// An integer with thin spaces: 1 234 567
export function formatInt(n) {
  return Number.isFinite(n) ? Math.round(n).toLocaleString("en-US").replace(/,/g, " ") : "—";
}
