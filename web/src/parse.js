// The data of the page: numbers typed or pasted by the user, and their checks.
// Each check gives a message in short, plain English.

export const MAX_COUNT = 2 ** 31 - 1;

// A count: an integer >= 0. An empty field is 0.
// Returns { value } or { error }.
export function parseCount(text) {
  let s = String(text ?? "").trim();
  if (s === "") return { value: 0 };
  // thousands separators: 1,234 or 1 234
  if (/^\d{1,3}([, \u00a0\u202f]\d{3})+$/.test(s)) s = s.replace(/[, \u00a0\u202f]/g, "");
  const v = Number(s.replace(/^\+/, ""));
  if (!Number.isFinite(v)) return { error: `“${String(text).trim()}” is not a number. Enter a whole number, 0 or more.` };
  if (v < 0) return { error: "A count cannot be negative." };
  if (!Number.isInteger(v)) return { error: `${s} is not a whole number. Enter a count of subjects (0, 1, 2, …).` };
  if (v > MAX_COUNT) return { error: "This count is too large (the maximum is 2 147 483 647)." };
  return { value: v };
}

// A probability or a weight: 0.25, 1/4, 25 %, 0,25 or 9 (a weight).
// Returns { value } or { error }.
export function parseProb(text) {
  let s = String(text ?? "").trim().replace(/\s+/g, "");
  if (s === "") return { error: "Enter a probability (for example 0.25, 1/4 or 25%)." };
  let v;
  const frac = s.match(/^([0-9.eE+-]+)\/([0-9.eE+-]+)$/);
  if (frac) v = Number(frac[1]) / Number(frac[2]);
  else if (s.endsWith("%")) v = Number(s.slice(0, -1).replace(",", ".")) / 100;
  else {
    if (/^\d*,\d+$/.test(s)) s = s.replace(",", "."); // decimal comma
    v = Number(s);
  }
  if (!Number.isFinite(v)) return { error: `“${String(text).trim()}” is not a number. Enter for example 0.25, 1/4 or 25%.` };
  if (v < 0) return { error: "A probability cannot be negative." };
  return { value: v };
}

// alpha: a number in (0, 1)
export function parseAlpha(text) {
  const r = parseProb(text);
  if (r.error) return { error: "Enter a level between 0 and 1, for example 0.05." };
  if (!(r.value > 0 && r.value < 1)) return { error: "α must be between 0 and 1, for example 0.05." };
  return r;
}

// The time limit in seconds: a number > 0
export function parseSeconds(text) {
  const v = Number(String(text ?? "").trim().replace(",", "."));
  if (!(v > 0) || !Number.isFinite(v)) return { error: "Enter a time in seconds, more than 0." };
  return { value: v };
}

// lambda of Cressie-Read: a number > -1 (fractions such as 2/3 are accepted)
export function parseLambda(text) {
  const s = String(text ?? "").trim();
  const frac = s.match(/^(-?[0-9.]+)\/([0-9.]+)$/);
  const v = frac ? Number(frac[1]) / Number(frac[2]) : Number(s);
  if (!Number.isFinite(v) || !(v > -1) || s === "") return { error: "λ must be a number above −1, for example 2/3." };
  return { value: v };
}

// ---- pasted text

// Cells of a block of text: rows split on new lines; cells on tabs, else on
// semicolons, else on commas. Quotes around a cell are removed.
export function parseBlock(text) {
  const lines = String(text ?? "")
    .replace(/\r\n?/g, "\n")
    .split("\n")
    .filter((l) => l.trim() !== "");
  if (!lines.length) return [];
  const has = (c) => lines.some((l) => l.includes(c));
  const sep = has("\t") ? "\t" : has(";") ? ";" : has(",") ? "," : /\s{2,}|\s/;
  return lines.map((l) =>
    (typeof sep === "string" ? l.split(sep) : l.trim().split(sep)).map((c) => c.trim().replace(/^"(.*)"$/, "$1").trim()),
  );
}

const isNum = (s) => s !== "" && parseCount(s).value !== undefined;
const isNumber = (s) => s !== "" && parseProb(s).value !== undefined;

// A table from cells: the first row holds column names if one of its cells
// (after the first) is not a number; the first column holds row names if one
// of its cells (after the first row) is not a number.
export function interpretTable(cells) {
  if (!cells.length) return null;
  const width = Math.max(...cells.map((r) => r.length));
  const rows = cells.map((r) => [...r, ...Array(width - r.length).fill("")]);
  const headRow = rows[0].slice(1).some((c) => c !== "" && !isNumber(c));
  const body = headRow ? rows.slice(1) : rows;
  const headCol = body.some((r) => r[0] !== "" && !isNumber(r[0])) || (headRow && rows[0][0] === "");
  const colNames = headRow ? rows[0].slice(headCol ? 1 : 0) : null;
  const rowNames = headCol ? body.map((r) => r[0]) : null;
  const values = body.map((r) => r.slice(headCol ? 1 : 0));
  return { rowNames, colNames, cells: values };
}

// A list of categories from cells: one column (or one row) of counts; or
// name and count; or name, count and probability; or count and probability.
export function interpretCounts(cells) {
  if (!cells.length) return null;
  let rows = cells;
  // one row of counts (or a row of names and a row of counts): as columns
  if (rows.length <= 3 && rows[rows.length - 1].length > 3) rows = rows[0].map((_, j) => rows.map((r) => r[j] ?? ""));
  // a header row: the count column is not a number
  const width = Math.max(...rows.map((r) => r.length));
  const numCol = (j) => rows.slice(1).every((r) => isNumber(r[j] ?? ""));
  const header = rows[0].some((c, j) => c !== "" && !isNumber(c) && numCol(j) && (j > 0 || width === 1));
  if (header) rows = rows.slice(1);
  if (!rows.length) return null;
  const named = rows.some((r) => r[0] !== "" && !isNum(r[0]) && !isNumber(r[0]));
  const names = named ? rows.map((r) => r[0]) : null;
  const rest = rows.map((r) => r.slice(named ? 1 : 0));
  const counts = rest.map((r) => r[0] ?? "");
  const probs = rest.some((r) => (r[1] ?? "") !== "") ? rest.map((r) => r[1] ?? "") : null;
  return { names, counts, probs };
}
