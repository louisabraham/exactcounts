// Code for R and Python that runs the tests of the page with the packages
// ExactCounts (R) and exactcounts (Python), with the same options. The code
// does not contain the counts: each count is a placeholder (NA in R, None in
// Python) at its place in the table or the list, with the names of the rows,
// columns or categories in comments. The expected probabilities are written:
// they are the null hypothesis, not the data.
import { planTests } from "./suite.js";

const INSTALL_R = 'remotes::install_github("louisabraham/exactcounts", subdir = "R/ExactCounts")';
const INSTALL_PY = 'pip install "git+https://github.com/louisabraham/exactcounts#subdirectory=python"';

// A table or a list larger than this has a one-line placeholder
const MAX_CELLS = 60;
// Names shown in a comment
const MAX_NAMES = 12;

const num = (v) => String(Number(v.toPrecision(15)));
const lamText = (lam) => (Math.abs(lam - 2 / 3) < 1e-12 ? "2 / 3" : num(lam));
const names = (a) => (a.length > MAX_NAMES ? `${a.slice(0, MAX_NAMES).join(", ")}, …` : a.join(", "));
// a comment that stays on one line
const clean = (s) => String(s).replace(/[\r\n]+/g, " ");

// The arguments of each test, for R and for Python: { fn, args: [[name, R, Python]] }.
// An argument with no name is positional.
function call(kind, id, lam) {
  const tbl = kind === "t22" || kind === "rxc";
  if (tbl) {
    if (id === "fisher") return { fn: "table_test", data: "table", args: [["stat", '"prob"', '"prob"']] };
    if (id === "fisher_greater") return { fn: "table_test", data: "table", args: [["alternative", '"greater"', '"greater"']] };
    if (id === "fisher_less") return { fn: "table_test", data: "table", args: [["alternative", '"less"', '"less"']] };
    if (id === "chisq") return { fn: "table_test", data: "table", args: [["stat", '"chisq"', '"chisq"']] };
    if (id === "g") return { fn: "table_test", data: "table", args: [["stat", '"llr"', '"llr"']] };
    if (id === "barnard") return { fn: "barnard_test", data: "groups", args: [] };
    if (id === "boschloo") return { fn: "boschloo_test", data: "groups", args: [] };
    if (id === "midp") return { fn: "fisher_midp", data: "table", args: [], local: true };
  }
  if (kind === "mult") {
    const args = [["stat", `"${id}"`, `"${id}"`]];
    if (id === "cressie_read") args.push(["lambda|lam", lamText(lam), lamText(lam)]);
    return { fn: "multinomial_test", data: "x, p", args };
  }
  if (kind === "ord2k") {
    if (id === "mw") return { fn: "mann_whitney_test", data: "x, y", args: [] };
    if (id === "ks") return { fn: "ks_test", data: "x", args: [["y", "y", "y"]] };
    if (id === "cvm") return { fn: "cvm_test", data: "x", args: [["y", "y", "y"]] };
  }
  if (kind === "ordp") {
    if (id === "ks") return { fn: "ks_test", data: "x, p", args: [] };
    if (id === "cvm" || id === "ad") return { fn: "cvm_test", data: "x, p", args: [["stat", `"${id}"`, `"${id}"`]] };
    if (id === "watson") return { fn: "watson_test", data: "x, p", args: [] };
  }
  throw new Error(`no code for the test ${kind}/${id}`);
}

const argName = (n, lang) => (n.includes("|") ? n.split("|")[lang === "r" ? 0 : 1] : n);

function callText(c, lang, maxSeconds) {
  const args = c.args.map(([n, r, py]) => (lang === "r" ? `${argName(n, "r")} = ${r}` : `${argName(n, "py")}=${py}`));
  if (!c.local) {
    const ms = Number.isFinite(maxSeconds)
      ? num(maxSeconds)
      : lang === "r"
        ? "Inf"
        : 'float("inf")';
    args.push(lang === "r" ? `max_seconds = ${ms}` : `max_seconds=${ms}`);
  }
  const data = lang === "r" && c.data === "groups" ? "t(table)" : c.data;
  return `${c.fn}(${[data, ...args].join(", ")})`;
}

// ---- the data, with placeholders

function tableR(d) {
  const r = d.cells.length;
  const c = d.cells[0].length;
  const head = [`# Your counts: replace each NA (rows and columns as on the page).`, `# Columns: ${clean(names(d.colNames))}.`];
  if (r * c > MAX_CELLS) return [...head, `table <- matrix(NA, nrow = ${r}, ncol = ${c})`];
  const rows = d.cells.map((row, i) => `  ${row.map(() => "NA").join(", ")}${i < r - 1 ? "," : " "}  # ${clean(d.rowNames[i])}`);
  return [...head, "table <- matrix(c(", ...rows, `), nrow = ${r}, byrow = TRUE)`];
}

function tablePy(d) {
  const r = d.cells.length;
  const c = d.cells[0].length;
  const head = [`# Your counts: replace each None (rows and columns as on the page).`, `# Columns: ${clean(names(d.colNames))}.`];
  if (r * c > MAX_CELLS) return [...head, `table = [[None] * ${c} for _ in range(${r})]`];
  const rows = d.cells.map((row, i) => `    [${row.map(() => "None").join(", ")}],  # ${clean(d.rowNames[i])}`);
  return [...head, "table = [", ...rows, "]"];
}

// the two rows of an ordered 2 x k table, as two vectors
function rowsR(d) {
  const k = d.cells[0].length;
  const v = k > MAX_CELLS ? `rep(NA, ${k})` : `c(${Array(k).fill("NA").join(", ")})`;
  return [
    `# Your counts: replace each NA, one per level, in the order of the page.`,
    `# Levels: ${clean(names(d.colNames))}.`,
    `x <- ${v}  # ${clean(d.rowNames[0])}`,
    `y <- ${v}  # ${clean(d.rowNames[1])}`,
  ];
}

function rowsPy(d) {
  const k = d.cells[0].length;
  const v = k > MAX_CELLS ? `[None] * ${k}` : `[${Array(k).fill("None").join(", ")}]`;
  return [
    `# Your counts: replace each None, one per level, in the order of the page.`,
    `# Levels: ${clean(names(d.colNames))}.`,
    `x = ${v}  # ${clean(d.rowNames[0])}`,
    `y = ${v}  # ${clean(d.rowNames[1])}`,
  ];
}

const uniform = (p) => p.every((v) => Math.abs(v - 1 / p.length) < 1e-12);

function listR(d) {
  const k = d.counts.length;
  const v = k > MAX_CELLS ? `rep(NA, ${k})` : `c(${Array(k).fill("NA").join(", ")})`;
  const p = uniform(d.probs) ? `rep(1 / ${k}, ${k})` : `c(${d.probs.map(num).join(", ")})`;
  return [
    `# Your counts: replace each NA, one per category, in the order of the page.`,
    `# Categories: ${clean(names(d.names))}.`,
    `x <- ${v}`,
    `p <- ${p}  # the expected probabilities`,
  ];
}

function listPy(d) {
  const k = d.counts.length;
  const v = k > MAX_CELLS ? `[None] * ${k}` : `[${Array(k).fill("None").join(", ")}]`;
  const p = uniform(d.probs) ? `[1 / ${k}] * ${k}` : `[${d.probs.map(num).join(", ")}]`;
  return [
    `# Your counts: replace each None, one per category, in the order of the page.`,
    `# Categories: ${clean(names(d.names))}.`,
    `x = ${v}`,
    `p = ${p}  # the expected probabilities`,
  ];
}

// ---- the mid-p of Fisher's test (the page computes it in JavaScript)

const MIDP_R = [
  "# Mid-p of Fisher's test (two-sided): the tables less probable than the data,",
  "# plus half of those as probable (relative tolerance 1e-7, as fisher.test).",
  "fisher_midp <- function(table) {",
  "  a <- table[1, 1]; r1 <- sum(table[1, ]); c1 <- sum(table[, 1]); n <- sum(table)",
  "  lp <- dhyper(max(0, r1 + c1 - n):min(r1, c1), c1, n - c1, r1, log = TRUE)",
  "  lo <- dhyper(a, c1, n - c1, r1, log = TRUE)",
  "  sum(exp(lp[lp < lo - 1e-7])) + sum(exp(lp[abs(lp - lo) <= 1e-7])) / 2",
  "}",
];

const MIDP_PY = [
  "# Mid-p of Fisher's test (two-sided): the tables less probable than the data,",
  "# plus half of those as probable (relative tolerance 1e-7, as R's fisher.test).",
  "def fisher_midp(table):",
  "    (a, b), (c, d) = table",
  "    r1, c1, n = a + b, a + c, a + b + c + d",
  "    law = hypergeom(n, c1, r1)",
  "    lp = law.logpmf(np.arange(max(0, r1 + c1 - n), min(r1, c1) + 1))",
  "    lo = law.logpmf(a)",
  "    return float(np.exp(lp[lp < lo - 1e-7]).sum() + np.exp(lp[np.abs(lp - lo) <= 1e-7]).sum() / 2)",
];

// ---- the code

// kind, data: those of the page (src/suite.js); settings: { maxSeconds, lam };
// ids: the tests of the run, in their order. Returns { r, python }.
export function snippets(kind, data, settings, ids) {
  const lam = settings.lam ?? 2 / 3;
  const maxSeconds = settings.maxSeconds ?? 10;
  const plan = planTests(kind, { lam });
  const tests = ids.map((id) => ({ name: plan.find((t) => t.id === id)?.name ?? id, c: call(kind, id, lam) }));
  const fns = [...new Set(tests.filter((t) => !t.c.local).map((t) => t.c.fn))];
  const midp = tests.some((t) => t.c.fn === "fisher_midp");
  const groups = tests.some((t) => t.c.data === "groups");
  const tbl = kind === "t22" || kind === "rxc";
  const dataR = tbl ? tableR(data) : kind === "ord2k" ? rowsR(data) : listR(data);
  const dataPy = tbl ? tablePy(data) : kind === "ord2k" ? rowsPy(data) : listPy(data);
  const quoted = (s) => `"${s.replace(/\\/g, "\\\\").replace(/"/g, '\\"')}"`;

  const r = [
    `# Install once: ${INSTALL_R}`,
    "library(ExactCounts)",
    "",
    ...dataR,
    "",
    ...(midp ? [...MIDP_R, ""] : []),
    ...(groups ? ["# Barnard's and Boschloo's tests take the two groups as the columns: t(table).", ""] : []),
    "res <- list(",
    ...tests.map((t, i) => `  ${quoted(t.name)} = ${callText(t.c, "r", maxSeconds)}${i < tests.length - 1 ? "," : ""}`),
    ")",
    "",
    "for (name in names(res)) {",
    "  r <- res[[name]]",
    "  if (is.numeric(r)) {",
    '    cat(sprintf("%s: p = %.4g\\n", name, r))',
    "  } else if (r$exact) {",
    '    cat(sprintf("%s: p = %.4g\\n", name, r$p.value))',
    "  } else {",
    '    cat(sprintf("%s: p in [%.4g, %.4g] (certified bounds)\\n", name, r$p.bounds[[1]], r$p.bounds[[2]]))',
    "  }",
    "}",
  ];

  const py = [
    `# Install once: ${INSTALL_PY}`,
    ...(midp ? ["import numpy as np", "from scipy.stats import hypergeom"] : []),
    `from exactcounts import ${fns.join(", ")}`,
    "",
    ...dataPy,
    ...(groups ? ["groups = [list(col) for col in zip(*table)]  # Barnard and Boschloo: the groups are the columns"] : []),
    "",
    ...(midp ? [...MIDP_PY, "", ""] : []),
    "results = {",
    ...tests.map((t) => `    ${quoted(t.name)}: ${callText(t.c, "py", maxSeconds)},`),
    "}",
    "",
    "for name, r in results.items():",
    "    if isinstance(r, float):",
    '        print(f"{name}: p = {r:.4g}")',
    "    elif r.exact:",
    '        print(f"{name}: p = {r.pvalue:.4g}")',
    "    else:",
    '        print(f"{name}: p in [{r.p_lower:.4g}, {r.p_upper:.4g}] (certified bounds)")',
  ];

  return { r: r.join("\n") + "\n", python: py.join("\n") + "\n" };
}
