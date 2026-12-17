// The page: the choice of the kind of data, the data editors, the tests, the
// results, the power, and the worker that runs the WebAssembly module.
// Nothing leaves the browser: no request, no storage, no cookie.
import { EXAMPLES } from "./examples.js";
import { formatInt, formatP, formatShare, formatStat, formatTime } from "./format.js";
import {
  interpretCounts,
  interpretTable,
  parseAlpha,
  parseBlock,
  parseCount,
  parseLambda,
  parseProb,
  parseSeconds,
} from "./parse.js";
import { decision, describe, planTests } from "./suite.js";

const $ = (id) => document.getElementById(id);
const esc = (s) =>
  String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
const sum = (a) => a.reduce((s, v) => s + v, 0);

// ---------------------------------------------------------------- kinds

const KINDS = [
  {
    id: "t22",
    title: "2 × 2 table",
    text: "Two groups and an outcome with two values. For example: treatment or placebo, improved or not.",
    icon: '<rect x="5" y="5" width="11" height="11" rx="2"/><rect x="18" y="5" width="11" height="11" rx="2"/><rect x="5" y="18" width="11" height="11" rx="2"/><rect x="18" y="18" width="11" height="11" rx="2"/>',
  },
  {
    id: "rxc",
    title: "r × c table",
    text: "Two classifications of the same subjects. For example: blood group and region.",
    icon: '<rect x="4" y="4" width="26" height="26" rx="3"/><path d="M4 12.7h26M4 21.3h26M12.7 4v26M21.3 4v26"/>',
  },
  {
    id: "mult",
    title: "Counts with expected probabilities",
    text: "Counts per category against known probabilities. For example: Mendel's 9 : 3 : 3 : 1.",
    icon: '<path d="M6 29V17M13 29V8M20 29V20M27 29V13"/><path d="M3 14h28" stroke-dasharray="2 3"/>',
  },
  {
    id: "ord",
    title: "Ordered categories",
    text: "Counts on an ordered scale, such as a Likert scale: a 2 × k table, or counts with expected probabilities.",
    icon: '<circle cx="6" cy="22" r="2.5"/><circle cx="13" cy="18" r="2.5"/><circle cx="20" cy="14" r="2.5"/><circle cx="27" cy="10" r="2.5"/><path d="M4 28h26"/>',
  },
];

const HINTS = {
  t22: "Rows: the two groups. Columns: the two outcomes. Click a name to change it.",
  rxc: "Each cell is a number of subjects. Add or remove rows and columns as necessary.",
  mult: "Enter the count of each category, and its expected probability under your null hypothesis.",
  ord2k: "Rows: the two groups. Columns: the levels of the scale, in their order.",
  ordp: "Enter the count of each level, in the order of the scale, and its expected probability.",
};

// ---------------------------------------------------------------- state

const newTable = (rows, cols, rowNames, colNames) => ({
  rowNames: rowNames ?? Array.from({ length: rows }, (_, i) => `Row ${i + 1}`),
  colNames: colNames ?? Array.from({ length: cols }, (_, j) => `Column ${j + 1}`),
  cells: Array.from({ length: rows }, () => Array(cols).fill("")),
});
const newList = (k) => ({
  names: Array.from({ length: k }, (_, i) => `Category ${i + 1}`),
  counts: Array(k).fill(""),
  probs: Array(k).fill(""),
  equal: true,
});

const S = {
  kind: "t22",
  ordMode: "2k",
  tables: {
    t22: newTable(2, 2, ["Group 1", "Group 2"], ["Outcome A", "Outcome B"]),
    rxc: newTable(3, 3),
    ord2k: newTable(2, 5, ["Group 1", "Group 2"], ["Level 1", "Level 2", "Level 3", "Level 4", "Level 5"]),
  },
  lists: { mult: newList(4), ordp: newList(5) },
  exampleText: {},
  unchecked: {},
  runs: {},
  power: { nEdited: false },
};

// the key of the data: t22, rxc, mult, ord2k, ordp
const dataKey = () => (S.kind === "ord" ? (S.ordMode === "2k" ? "ord2k" : "ordp") : S.kind);
const isTable = (key) => key === "t22" || key === "rxc" || key === "ord2k";

// ---------------------------------------------------------------- worker

const engine = {
  worker: null,
  busy: false,
  onRow: null,
  start() {
    let w;
    try {
      w = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
    } catch (e) {
      fatal(e);
      return;
    }
    this.worker = w;
    w.onmessage = (e) => this.message(e.data);
    w.onerror = (e) => {
      e.preventDefault?.();
      fatal(e.message || "the worker did not start");
    };
  },
  message(m) {
    if (m.type === "ready") {
      $("version").textContent = m.version;
      $("footer-version").textContent = m.version;
    } else if (m.type === "fatal") fatal(m.message);
    else if (m.type === "power") powerAnswer(m);
    else runMessage(m);
  },
  post(m) {
    if (!this.worker) return fatal("no worker");
    this.busy = true;
    this.worker.postMessage(m);
  },
  // stops the computation: terminates the worker and starts a new one
  restart() {
    this.worker.terminate();
    this.busy = false;
    this.start();
  },
};

function fatal(e) {
  const box = $("fatal");
  box.hidden = false;
  box.textContent =
    "The page cannot start its computation engine. Open the page from a web server (not as a file), " +
    `in a recent browser. Details: ${String((e && e.message) || e)}`;
}

// ---------------------------------------------------------------- kinds and tests

function renderKinds() {
  $("kinds").innerHTML = KINDS.map(
    (k) => `<button type="button" class="kind" role="radio" data-kind="${k.id}" aria-checked="${k.id === S.kind}">
      <svg class="kind-icon icon" viewBox="0 0 34 34" aria-hidden="true">${k.icon}</svg>
      <span class="kind-title">${k.title}</span><span class="kind-text">${k.text}</span></button>`,
  ).join("");
}

function renderTests() {
  const key = dataKey();
  const off = S.unchecked[key] ?? new Set();
  $("test-list").innerHTML = planTests(key, { lam: currentLambda() })
    .map(
      (t) => `<li><label><input type="checkbox" data-test="${t.id}" ${off.has(t.id) ? "" : "checked"} />
        <span class="test-name">${esc(t.name)}</span><span class="test-explain">${esc(t.explain)}</span></label></li>`,
    )
    .join("");
  $("lam-field").hidden = key !== "mult";
}

function currentLambda() {
  const r = parseLambda($("lam").value);
  return r.error ? 2 / 3 : r.value;
}

function renderExamples() {
  const list = EXAMPLES[S.kind];
  $("example").innerHTML =
    '<option value="">Load an example…</option>' + list.map((e) => `<option value="${e.id}">${esc(e.title)}</option>`).join("");
}

function renderAll() {
  const key = dataKey();
  for (const b of document.querySelectorAll(".kind")) b.setAttribute("aria-checked", String(b.dataset.kind === S.kind));
  $("ord-mode").hidden = S.kind !== "ord";
  for (const b of document.querySelectorAll("#ord-mode button")) b.setAttribute("aria-checked", String(b.dataset.mode === S.ordMode));
  $("data-hint").textContent = HINTS[key];
  const ex = S.exampleText[key];
  $("example-text").hidden = !ex;
  $("example-text").textContent = ex ?? "";
  renderExamples();
  renderEditor();
  renderTests();
  renderResults();
  $("power-card").hidden = key !== "mult";
  if (key === "mult") syncPowerDefaults();
}

// ---------------------------------------------------------------- data editors

function renderEditor() {
  const key = dataKey();
  if (isTable(key)) renderTable(key);
  else renderList(key);
  validateAndMark();
}

function renderTable(key) {
  const t = S.tables[key];
  const r = t.cells.length;
  const c = t.cells[0].length;
  const addRows = key === "rxc";
  const addCols = key !== "t22";
  let h = '<table class="grid"><thead>';
  if (addCols) {
    h += '<tr><th></th>';
    for (let j = 0; j < c; j++)
      h += `<th class="col-del"><button type="button" class="del" data-del-col="${j}" title="Remove this column" aria-label="Remove column ${esc(t.colNames[j])}" ${c <= 2 ? "disabled hidden" : ""}>×</button></th>`;
    h += "<th></th></tr>";
  }
  h += `<tr><th class="corner">${key === "ord2k" ? "Group \\ Level" : ""}</th>`;
  for (let j = 0; j < c; j++)
    h += `<th><input class="name" data-col-name="${j}" value="${esc(t.colNames[j])}" aria-label="Name of column ${j + 1}" autocomplete="off" /></th>`;
  h += '<th class="total-label">Total</th></tr></thead><tbody>';
  for (let i = 0; i < r; i++) {
    h += `<tr><th><input class="name" data-row-name="${i}" value="${esc(t.rowNames[i])}" aria-label="Name of row ${i + 1}" autocomplete="off" /></th>`;
    for (let j = 0; j < c; j++)
      h += `<td><input class="num" data-r="${i}" data-c="${j}" value="${esc(t.cells[i][j])}" placeholder="0" inputmode="numeric" autocomplete="off" aria-label="${esc(t.rowNames[i])}, ${esc(t.colNames[j])}" /></td>`;
    h += `<td class="total" data-row-total="${i}"></td>`;
    if (addRows)
      h += `<td><button type="button" class="del del-row" data-del-row="${i}" title="Remove this row" aria-label="Remove row ${esc(t.rowNames[i])}" ${r <= 2 ? "disabled hidden" : ""}>×</button></td>`;
    h += "</tr>";
  }
  h += '<tr><th class="total-label">Total</th>';
  for (let j = 0; j < c; j++) h += `<td class="total" data-col-total="${j}"></td>`;
  h += '<td class="total" data-grand-total></td></tr></tbody></table>';
  if (addRows || addCols) {
    h += '<div class="grid-actions">';
    if (addRows) h += '<button type="button" class="btn btn-small" data-add="row">+ Row</button>';
    if (addCols) h += `<button type="button" class="btn btn-small" data-add="col">+ ${key === "ord2k" ? "Level" : "Column"}</button>`;
    h += "</div>";
  }
  h += '<div class="cell-tip" id="cell-tip" role="tooltip" hidden></div>';
  $("editor").innerHTML = h;
  sizeColumns();
}

// the message of an invalid cell of the table editor, below the cell
function cellTip(el) {
  const tip = $("cell-tip");
  if (!tip) return;
  if (!el || el.getAttribute("aria-invalid") !== "true" || !el.title) {
    tip.hidden = true;
    return;
  }
  const ed = $("editor");
  const r = el.getBoundingClientRect();
  const e = ed.getBoundingClientRect();
  tip.textContent = el.title;
  tip.hidden = false;
  tip.style.left = `${r.left - e.left + ed.scrollLeft}px`;
  tip.style.top = `${r.bottom - e.top + ed.scrollTop + 4}px`;
}

// each column of the table editor: as wide as its name (within limits); the
// widths are set from JavaScript (the Content Security Policy blocks inline styles)
function sizeColumns() {
  const narrow = window.matchMedia("(max-width: 720px)").matches;
  const [lo, hi, per] = narrow ? [72, 120, 7.5] : [96, 170, 8.5];
  for (const name of $("editor").querySelectorAll("input[data-col-name]")) {
    const w = `${Math.round(Math.min(hi, Math.max(lo, name.value.length * per + 22)))}px`;
    name.style.width = w;
    for (const cell of $("editor").querySelectorAll(`input[data-c="${name.dataset.colName}"]`)) cell.style.width = w;
  }
}

function renderList(key) {
  const L = S.lists[key];
  const k = L.counts.length;
  let h = `<label class="check"><input type="checkbox" id="equal" ${L.equal ? "checked" : ""} /> Equal probabilities (1/${k} each)</label>`;
  h += `<table class="grid list"><thead><tr><th class="corner">${key === "ordp" ? "Level (in order)" : "Category"}</th>
    <th class="total-label">Count</th><th class="total-label">Expected probability</th><th></th></tr></thead><tbody>`;
  for (let i = 0; i < k; i++) {
    h += `<tr><th><input class="name" data-name="${i}" value="${esc(L.names[i])}" aria-label="Name of category ${i + 1}" autocomplete="off" /></th>
      <td><input class="num" data-count="${i}" value="${esc(L.counts[i])}" placeholder="0" inputmode="numeric" autocomplete="off" aria-label="Count of ${esc(L.names[i])}" /></td>
      <td class="prob"><input class="num" data-prob="${i}" value="${esc(L.equal ? `1/${k}` : L.probs[i])}" ${L.equal ? "disabled" : ""} inputmode="decimal" autocomplete="off" aria-label="Expected probability of ${esc(L.names[i])}" /></td>
      <td><button type="button" class="del del-row" data-del-item="${i}" title="Remove this category" aria-label="Remove ${esc(L.names[i])}" ${k <= 2 ? "disabled hidden" : ""}>×</button></td></tr>
      <tr class="msg-row" data-msg="${i}" hidden><td></td><td colspan="3" class="inline-error"></td></tr>`;
  }
  h += `</tbody><tfoot><tr><th class="total-label">Total</th><td class="total" id="list-n"></td><td class="total" id="list-sum"></td><td></td></tr></tfoot></table>
    <div class="grid-actions"><button type="button" class="btn btn-small" data-add="item">+ ${key === "ordp" ? "Level" : "Category"}</button></div>`;
  $("editor").innerHTML = h;
}

// ---- checks of the data

// { ok, data, errors: [html], cellErrors: Map("i,j"|"c:i"|"p:i" -> text), fix }
function validate(key = dataKey()) {
  const errors = [];
  const cellErrors = new Map();
  if (isTable(key)) {
    const t = S.tables[key];
    const rowName = (i) => t.rowNames[i] || `Row ${i + 1}`;
    const colName = (j) => t.colNames[j] || `Column ${j + 1}`;
    const cells = t.cells.map((row, i) =>
      row.map((v, j) => {
        const r = parseCount(v);
        if (r.error) {
          cellErrors.set(`${i},${j}`, r.error);
          errors.push(`<b>${esc(rowName(i))}, ${esc(colName(j))}</b>: ${esc(r.error)}`);
          return 0;
        }
        return r.value;
      }),
    );
    if (!cellErrors.size) {
      const N = sum(cells.flat());
      if (N === 0) errors.push("All the counts are 0. Enter the counts of your table.");
      else {
        cells.forEach((row, i) => {
          if (sum(row) === 0)
            errors.push(`Row <b>${esc(rowName(i))}</b> is empty (all its counts are 0). Remove it, or enter its counts.`);
        });
        if (key !== "ord2k")
          cells[0].forEach((_, j) => {
            if (sum(cells.map((row) => row[j])) === 0)
              errors.push(`Column <b>${esc(colName(j))}</b> is empty (all its counts are 0). Remove it, or enter its counts.`);
          });
      }
    }
    const data = {
      rowNames: t.rowNames.map((_, i) => rowName(i)),
      colNames: t.colNames.map((_, j) => colName(j)),
      cells,
    };
    return { ok: !errors.length, data, errors, cellErrors };
  }
  const L = S.lists[key];
  const k = L.counts.length;
  const name = (i) => L.names[i] || `Category ${i + 1}`;
  const counts = L.counts.map((v, i) => {
    const r = parseCount(v);
    if (r.error) {
      cellErrors.set(`c:${i}`, r.error);
      errors.push(`<b>${esc(name(i))}</b>, count: ${esc(r.error)}`);
      return 0;
    }
    return r.value;
  });
  let probs = Array(k).fill(1 / k);
  let fix = null;
  let psum = 1;
  if (!L.equal) {
    probs = L.probs.map((v, i) => {
      const r = parseProb(v);
      if (r.error) {
        cellErrors.set(`p:${i}`, r.error);
        errors.push(`<b>${esc(name(i))}</b>, probability: ${esc(r.error)}`);
        return 0;
      }
      return r.value;
    });
    if (![...cellErrors.keys()].some((x) => x.startsWith("p:"))) {
      psum = sum(probs);
      if (!(psum > 0)) errors.push("All the probabilities are 0. Enter the expected probabilities.");
      else if (Math.abs(psum - 1) > 1e-6) {
        errors.push(`The probabilities sum to ${Number(psum.toPrecision(6))}, not to 1.`);
        fix = "normalize";
      }
    }
  }
  if (k < 2) errors.push("Enter at least 2 categories.");
  if (!cellErrors.size && sum(counts) === 0) errors.push("All the counts are 0. Enter at least one count.");
  return {
    ok: !errors.length,
    data: { names: L.names.map((_, i) => name(i)), counts, probs },
    errors,
    cellErrors,
    fix,
    psum,
  };
}

// marks the fields with an error, and updates the totals
function validateAndMark() {
  const key = dataKey();
  const v = validate(key);
  const ed = $("editor");
  if (isTable(key)) {
    for (const inp of ed.querySelectorAll("input.num")) {
      const msg = v.cellErrors.get(`${inp.dataset.r},${inp.dataset.c}`);
      inp.setAttribute("aria-invalid", msg ? "true" : "false");
      inp.title = msg ?? "";
    }
    const cells = v.data.cells;
    cells.forEach((row, i) => {
      const el = ed.querySelector(`[data-row-total="${i}"]`);
      if (el) el.textContent = formatInt(sum(row));
    });
    cells[0].forEach((_, j) => {
      const el = ed.querySelector(`[data-col-total="${j}"]`);
      if (el) el.textContent = formatInt(sum(cells.map((r) => r[j])));
    });
    const g = ed.querySelector("[data-grand-total]");
    if (g) g.textContent = formatInt(sum(cells.flat()));
    cellTip(ed.contains(document.activeElement) ? document.activeElement : null);
  } else {
    const L = S.lists[key];
    for (let i = 0; i < L.counts.length; i++) {
      const cm = v.cellErrors.get(`c:${i}`);
      const pm = v.cellErrors.get(`p:${i}`);
      const ci = ed.querySelector(`[data-count="${i}"]`);
      const pi = ed.querySelector(`[data-prob="${i}"]`);
      ci?.setAttribute("aria-invalid", cm ? "true" : "false");
      pi?.setAttribute("aria-invalid", pm ? "true" : "false");
      const row = ed.querySelector(`[data-msg="${i}"]`);
      if (row) {
        row.hidden = !(cm || pm);
        row.querySelector("td.inline-error").textContent = [cm, pm].filter(Boolean).join(" ");
      }
    }
    const n = ed.querySelector("#list-n");
    if (n) n.textContent = formatInt(sum(v.data.counts));
    const s = ed.querySelector("#list-sum");
    if (s) {
      if (L.equal) s.innerHTML = '<span class="sum-ok">1 ✓</span>';
      else if ([...v.cellErrors.keys()].some((x) => x.startsWith("p:"))) s.textContent = "";
      else {
        const ok = Math.abs(v.psum - 1) <= 1e-6;
        s.innerHTML = `<span class="${ok ? "sum-ok" : "sum-bad"}">${esc(formatShare(v.psum))}${ok ? " ✓" : ""}</span>`;
      }
    }
  }
  showDataErrors(v);
  return v;
}

function showDataErrors(v) {
  const box = $("data-errors");
  if (!v.errors.length) {
    box.innerHTML = "";
    return;
  }
  const shown = v.errors.slice(0, 5);
  let h = `<ul>${shown.map((e) => `<li>${e}</li>`).join("")}</ul>`;
  if (v.errors.length > 5) h += `<div>And ${v.errors.length - 5} more.</div>`;
  if (v.fix === "normalize")
    h += '<button type="button" class="btn btn-small" id="normalize">Divide the probabilities by their sum</button>';
  box.innerHTML = h;
}

function dataChanged() {
  const key = dataKey();
  validateAndMark();
  delete S.exampleText[key];
  $("example-text").hidden = true;
  markStale(key);
  if (key === "mult") syncPowerDefaults();
}

function markStale(key) {
  const run = S.runs[key];
  if (run && !run.stale) {
    run.stale = true;
    renderResults();
  }
}

// ---- editing

function onEditorInput(e) {
  const el = e.target;
  const key = dataKey();
  if (isTable(key)) {
    const t = S.tables[key];
    if (el.dataset.r !== undefined) t.cells[+el.dataset.r][+el.dataset.c] = el.value;
    else if (el.dataset.rowName !== undefined) t.rowNames[+el.dataset.rowName] = el.value;
    else if (el.dataset.colName !== undefined) {
      t.colNames[+el.dataset.colName] = el.value;
      sizeColumns();
    } else return;
  } else {
    const L = S.lists[key];
    if (el.id === "equal") {
      L.equal = el.checked;
      if (!L.equal && L.probs.every((p) => p === "")) L.probs = L.counts.map(() => `1/${L.counts.length}`);
      renderEditor();
    } else if (el.dataset.count !== undefined) L.counts[+el.dataset.count] = el.value;
    else if (el.dataset.prob !== undefined) L.probs[+el.dataset.prob] = el.value;
    else if (el.dataset.name !== undefined) L.names[+el.dataset.name] = el.value;
    else return;
  }
  dataChanged();
}

function onEditorClick(e) {
  const b = e.target.closest("button");
  if (!b) return;
  const key = dataKey();
  if (isTable(key)) {
    const t = S.tables[key];
    if (b.dataset.add === "row") {
      t.cells.push(Array(t.cells[0].length).fill(""));
      t.rowNames.push(`Row ${t.cells.length}`);
    } else if (b.dataset.add === "col") {
      t.cells.forEach((r) => r.push(""));
      t.colNames.push(key === "ord2k" ? `Level ${t.colNames.length + 1}` : `Column ${t.colNames.length + 1}`);
    } else if (b.dataset.delRow !== undefined) {
      const i = +b.dataset.delRow;
      t.cells.splice(i, 1);
      t.rowNames.splice(i, 1);
    } else if (b.dataset.delCol !== undefined) {
      const j = +b.dataset.delCol;
      t.cells.forEach((r) => r.splice(j, 1));
      t.colNames.splice(j, 1);
    } else return;
  } else {
    const L = S.lists[key];
    if (b.dataset.add === "item") {
      L.counts.push("");
      L.probs.push("");
      L.names.push(`${key === "ordp" ? "Level" : "Category"} ${L.counts.length}`);
    } else if (b.dataset.delItem !== undefined) {
      const i = +b.dataset.delItem;
      for (const a of [L.counts, L.probs, L.names]) a.splice(i, 1);
    } else return;
  }
  renderEditor();
  dataChanged();
  if (b.dataset.add) {
    // focus the first new field
    const ins = $("editor").querySelectorAll(b.dataset.add === "col" ? "input.num[data-r='0']" : "input.num");
    const target = b.dataset.add === "col" ? ins[ins.length - 1] : b.dataset.add === "row" ? $("editor").querySelector(`input.num[data-r="${S.tables[key].cells.length - 1}"]`) : $("editor").querySelector(`[data-count="${S.lists[key].counts.length - 1}"]`);
    target?.focus();
  }
}

// a block pasted into a field of the editor: fills the fields from there
function onEditorPaste(e) {
  const el = e.target;
  if (!(el instanceof HTMLInputElement)) return;
  const text = e.clipboardData?.getData("text/plain") ?? "";
  if (!/[\t\n]/.test(text.trim())) return; // one value: the normal paste
  e.preventDefault();
  const key = dataKey();
  const block = parseBlock(text);
  if (isTable(key)) {
    const t = S.tables[key];
    if (el.dataset.r === undefined) {
      // into a name: the whole table, with its names
      applyTable(key, interpretTable(block));
      return;
    }
    const i0 = +el.dataset.r;
    const j0 = +el.dataset.c;
    block.forEach((row, a) =>
      row.forEach((v, b) => {
        const i = i0 + a;
        const j = j0 + b;
        if (i >= t.cells.length && key === "rxc") {
          t.cells.push(Array(t.cells[0].length).fill(""));
          t.rowNames.push(`Row ${t.cells.length}`);
        }
        if (j >= t.cells[0].length && key !== "t22") {
          t.cells.forEach((r) => r.push(""));
          t.colNames.push(key === "ord2k" ? `Level ${t.colNames.length + 1}` : `Column ${t.colNames.length + 1}`);
        }
        if (i < t.cells.length && j < t.cells[0].length) t.cells[i][j] = v;
      }),
    );
  } else {
    const L = S.lists[key];
    const flat = block.length === 1 ? block[0] : block.every((r) => r.length === 1) ? block.map((r) => r[0]) : null;
    if (!flat || el.dataset.name !== undefined) {
      applyList(key, interpretCounts(block));
      return;
    }
    const field = el.dataset.prob !== undefined ? "probs" : "counts";
    const i0 = +(el.dataset.prob ?? el.dataset.count);
    flat.forEach((v, a) => {
      const i = i0 + a;
      if (i >= L.counts.length) {
        L.counts.push("");
        L.probs.push("");
        L.names.push(`${key === "ordp" ? "Level" : "Category"} ${L.counts.length}`);
      }
      L[field][i] = v;
    });
    if (field === "probs") L.equal = false;
  }
  renderEditor();
  dataChanged();
}

// replaces the table of `key` with a pasted table; returns an error or null
function applyTable(key, p) {
  if (!p || !p.cells.length || !p.cells[0].length) return "No data found in the pasted text.";
  let { rowNames, colNames, cells } = p;
  if (key === "ord2k" && cells.length !== 2 && cells[0].length === 2) {
    // the levels in rows: transpose
    [rowNames, colNames] = [colNames, rowNames];
    cells = cells[0].map((_, j) => cells.map((r) => r[j]));
  }
  const r = cells.length;
  const c = cells[0].length;
  if (key === "t22" && (r !== 2 || c !== 2))
    return `A 2 × 2 table needs 2 rows and 2 columns (the pasted table is ${r} × ${c}). For a larger table, choose “r × c table”.`;
  if (key === "ord2k" && r !== 2) return `A 2 × k table needs 2 rows, one for each group (the pasted table has ${r} rows).`;
  if (r < 2 || c < 2) return `A table needs at least 2 rows and 2 columns (the pasted table is ${r} × ${c}).`;
  const old = S.tables[key];
  S.tables[key] = {
    rowNames: rowNames ?? cells.map((_, i) => old.rowNames[i] ?? `Row ${i + 1}`),
    colNames: colNames ?? cells[0].map((_, j) => old.colNames[j] ?? (key === "ord2k" ? `Level ${j + 1}` : `Column ${j + 1}`)),
    cells: cells.map((row) => row.map((v) => v)),
  };
  renderEditor();
  dataChanged();
  return null;
}

function applyList(key, p) {
  if (!p || !p.counts.length) return "No data found in the pasted text.";
  if (p.counts.length < 2) return "Enter at least 2 categories.";
  const k = p.counts.length;
  S.lists[key] = {
    names: p.names ?? p.counts.map((_, i) => `${key === "ordp" ? "Level" : "Category"} ${i + 1}`),
    counts: p.counts,
    probs: p.probs ?? Array(k).fill(""),
    equal: !p.probs,
  };
  renderEditor();
  dataChanged();
  return null;
}

function loadExample(id) {
  const ex = EXAMPLES[S.kind].find((e) => e.id === id);
  if (!ex) return;
  if (S.kind === "ord") S.ordMode = ex.mode;
  const key = dataKey();
  if (isTable(key))
    S.tables[key] = {
      rowNames: [...ex.rowNames],
      colNames: [...ex.colNames],
      cells: ex.cells.map((r) => r.map(String)),
    };
  else
    S.lists[key] = {
      names: [...ex.names],
      counts: ex.counts.map(String),
      probs: ex.probs ? [...ex.probs] : Array(ex.counts.length).fill(""),
      equal: !!ex.equal,
    };
  S.power.nEdited = false;
  if (key === "mult") $("power-q").value = "";
  $("power-out").innerHTML = "";
  renderAll();
  S.exampleText[key] = `${ex.title}. ${ex.text}`;
  $("example-text").hidden = false;
  $("example-text").textContent = S.exampleText[key];
  run();
}

function clearData() {
  const key = dataKey();
  if (isTable(key)) S.tables[key].cells = S.tables[key].cells.map((r) => r.map(() => ""));
  else {
    const L = S.lists[key];
    L.counts = L.counts.map(() => "");
  }
  renderEditor();
  dataChanged();
  $("editor").querySelector("input.num")?.focus();
}

// ---------------------------------------------------------------- settings

function readSettings() {
  const a = parseAlpha($("alpha").value);
  const m = parseSeconds($("max-seconds").value);
  const l = parseLambda($("lam").value);
  $("alpha-error").textContent = a.error ?? "";
  $("max-seconds-error").textContent = m.error ?? "";
  $("lam-error").textContent = dataKey() === "mult" ? (l.error ?? "") : "";
  for (const [id, r] of [
    ["alpha", a],
    ["max-seconds", m],
    ["lam", l],
  ])
    $(id).setAttribute("aria-invalid", r.error ? "true" : "false");
  const ok = !a.error && !m.error && (dataKey() !== "mult" || !l.error);
  return { ok, alpha: a.value ?? 0.05, maxSeconds: m.value ?? 10, lam: l.value ?? 2 / 3 };
}

// ---------------------------------------------------------------- running the tests

let runCounter = 0;
let current = null; // the run in progress: { runId, key, ... }
let ticker = null;

function run() {
  const key = dataKey();
  const v = validateAndMark();
  const st = readSettings();
  if (!v.ok || !st.ok) {
    (v.ok ? $("tests-card") : $("data-errors")).scrollIntoView({ behavior: "smooth", block: "center" });
    toast(v.ok ? "Correct the settings first." : "Correct the data first.");
    return;
  }
  const off = S.unchecked[key] ?? new Set();
  const plan = planTests(key, { lam: st.lam }).filter((t) => !off.has(t.id));
  if (!plan.length) {
    toast("Select at least one test.");
    return;
  }
  if (current) cancel(false);
  const settings = { maxSeconds: st.maxSeconds, lam: st.lam };
  const runId = ++runCounter;
  S.runs[key] = { runId, key, data: v.data, settings, plan, rows: {}, stale: false, done: false, started: performance.now(), currentId: null };
  current = S.runs[key];
  engine.post({ type: "run", runId, kind: key, data: v.data, settings, ids: plan.map((t) => t.id) });
  clearInterval(ticker);
  ticker = setInterval(updateProgress, 100);
  renderResults();
  const card = $("results");
  const r = card.getBoundingClientRect();
  if (r.top > window.innerHeight - 120) card.scrollIntoView({ behavior: "smooth", block: "start" });
}

function runMessage(m) {
  const run = Object.values(S.runs).find((r) => r.runId === m.runId);
  if (!run) return;
  if (m.type === "start") {
    run.currentId = m.id;
    run.currentStart = performance.now();
  } else if (m.type === "row") {
    run.rows[m.row.id] = m.row;
    run.currentId = null;
  } else if (m.type === "done") {
    run.done = true;
    run.ms = performance.now() - run.started;
    engine.busy = false;
    if (current === run) current = null;
    clearInterval(ticker);
    // the memory of the module never shrinks: start a new worker after a large computation
    if (m.heap > 256 * 2 ** 20) engine.restart();
  }
  if (run.key === dataKey()) renderResults();
}

function cancel(show = true) {
  if (!current) return;
  engine.restart();
  for (const t of current.plan)
    if (!current.rows[t.id])
      current.rows[t.id] = { id: t.id, name: t.name, explain: t.explain, error: { kind: "cancelled", message: "Cancelled." } };
  current.done = true;
  current.cancelled = true;
  current.ms = performance.now() - current.started;
  current = null;
  clearInterval(ticker);
  if (show) toast("The computation was cancelled.");
  renderResults();
}

function updateProgress() {
  const run = S.runs[dataKey()];
  if (!run || run.done) return;
  const done = Object.keys(run.rows).length;
  const total = run.plan.length;
  $("progress-fill").style.width = `${Math.max(4, (100 * done) / total)}%`;
  const t = run.plan.find((x) => x.id === run.currentId);
  const secs = ((performance.now() - (run.currentStart ?? run.started)) / 1000).toFixed(1);
  $("progress-text").textContent = t ? `Test ${done + 1} of ${total}: ${t.name} · ${secs} s` : `Starting · ${secs} s`;
}

// ---------------------------------------------------------------- results

const METHODS = {
  bypass: "Last-level bypass",
  mitm: "Meet in the middle",
  dp: "Dynamic programming",
  fourier: "Fourier bounds",
  chernoff: "Chernoff bound",
  trivial: "No computation needed",
  sum: "Hypergeometric sum",
};

function alphaNow() {
  const a = parseAlpha($("alpha").value);
  return a.error ? 0.05 : a.value;
}

// the exact p-value as text: a value, an interval, or an upper bound
function exactText(e) {
  // 0: an outcome that is impossible under the null (the note says so), else below 1e-308
  if (e.exact && e.pvalue === 0 && / p = 0 /.test(e.note)) return "0";
  if (e.exact) return formatP(e.log10p !== undefined ? { p: e.pvalue, log10p: e.log10p } : e.pvalue);
  if (noBounds(e)) return "unknown";
  if (e.p_lower === 0) return `< ${formatP(e.p_upper)}`;
  return `${formatP(e.p_lower)} to ${formatP(e.p_upper)}`;
}

function errorText(err, settings) {
  if (err.kind === "time_limit")
    return `No result in ${settings.maxSeconds} s. This test has no certified bounds. Increase the time limit.`;
  if (err.kind === "memory_limit") return "Not enough memory in the browser for this test. Use the Python or R package.";
  if (err.kind === "cancelled") return "Cancelled.";
  // the messages of the core start with the name of the function
  return err.message.replace(/^[a-z_]+( and [a-z_]+)?: /, "").replace(/^./, (c) => c.toUpperCase());
}

// The notes of the library in plain words: each part of a note (parts are
// separated by "; "), or the part itself if it is not in this list.
const NOTE_PARTS = [
  [/^predicted time of the exact method above max_seconds$/, "the exact method needs more time than the time limit"],
  [/^time limit of the (exact method|exact search|exact lists|listing)$/, "the exact computation did not end within the time limit"],
  [/^memory limit of the (exact method|exact search|listing)$/, "the exact computation needs more memory than its budget"],
  [/^time limit$/, "the time limit stopped the refinement of the bounds"],
  [/^memory limit$/, "the memory budget stopped the refinement of the bounds"],
  [/^(cut|cuts|ties or cuts)$/, "the method leaves out outcomes of very small probability, so the upper bound stays above about 10⁻²⁰"],
  [/^binning with (\d+) (cells|steps)$/, (m) => `the method rounds the statistic to a grid of ${formatInt(+m[1])} ${m[2]}`],
  [/^lower: (\w+)$/, (m) => (m[1] === "none" ? null : `lower bound: ${m[1] === "fourier" ? "Fourier method" : m[1]}`)],
  [/^upper: (\w+)$/, (m) => (m[1] === "none" ? null : `upper bound: ${m[1] === "fourier" ? "Fourier method" : m[1]}`)],
  [/^lattice too large$/, "the Fourier method needs too much memory for this table"],
  [/^upper bound from U\^2$/, "an upper bound from Watson's U²"],
];
function plainNote(note) {
  return note
    .split("; ")
    .map((part) => {
      for (const [re, out] of NOTE_PARTS) {
        const m = part.match(re);
        if (m) return typeof out === "function" ? out(m) : out;
      }
      return part;
    })
    .filter(Boolean)
    .join("; ");
}

// true when certified bounds say nothing (0 to 1)
const noBounds = (e) => !e.exact && e.p_lower <= 0 && e.p_upper >= 1;

// the body of the footnote of a row: the certified bounds, and the note of the library
function noteBody(row) {
  const e = row.exact;
  const out = [];
  if (noBounds(e)) out.push("No useful bounds within the time limit.");
  else if (!e.exact) {
    if (e.p_lower === 0) out.push(`The exact p-value is below ${formatP(e.p_upper)}: a certified upper bound.`);
    else out.push(`The exact p-value is between ${formatP(e.p_lower)} and ${formatP(e.p_upper)}: certified bounds.`);
  }
  const plain = e.note ? plainNote(e.note) : "";
  if (plain) out.push(`${plain.charAt(0).toUpperCase()}${plain.slice(1)}.`);
  if (!e.exact && /time/.test(e.note)) out.push("A longer time limit can give narrower bounds.");
  return out.join(" ");
}

// footnotes: rows with the same note share one footnote
function footnotes() {
  const list = [];
  return {
    add(row) {
      const body = noteBody(row);
      let i = list.findIndex((n) => n.body === body);
      if (i < 0) i = list.push({ names: [], body }) - 1;
      list[i].names.push(row.name);
      return i + 1;
    },
    texts: () => list.map((n) => `${n.names.join(", ")}: ${n.body}`),
  };
}

// a cell of the results: the label is for the narrow screens (one card for each test)
const td = (label, content, cls = "") =>
  `<td data-label="${label}" class="${cls}${content ? "" : " blank"}">${content ? `<div>${content}</div>` : ""}</td>`;

function renderResults() {
  const key = dataKey();
  const run = S.runs[key];
  const card = $("results");
  if (!run) {
    card.hidden = true;
    return;
  }
  card.hidden = false;
  card.classList.toggle("is-stale", run.stale);
  $("stale").hidden = !run.stale;
  const alpha = alphaNow();
  $("progress").hidden = run.done;
  if (!run.done) updateProgress();
  // facts
  $("facts").innerHTML = describe(key, run.data)
    .map((f) => {
      const v = typeof f.value === "number" ? (f.digits ? formatStat(Number(f.value.toPrecision(f.digits))) : formatInt(f.value)) : esc(f.value);
      return `<span class="fact${f.warn ? " warn" : ""}">${esc(f.label)} <b>${v}</b></span>`;
    })
    .join("");
  // rows
  const notes = footnotes();
  const mismatches = [];
  const body = run.plan
    .map((t) => {
      const row = run.rows[t.id];
      if (!row) {
        const active = run.currentId === t.id && !run.done;
        return `<tr><td data-label="Test"><div class="r-name">${esc(t.name)}</div><div class="r-explain">${esc(t.explain)}</div></td>
          ${td("Statistic", "")}${td("Exact p-value", active ? '<span class="spinner" aria-label="Computing"></span>' : '<span class="pending">Waiting</span>')}
          ${td("Approximate p-value", "")}${td("Method", "")}${td("Time", "", "num")}</tr>`;
      }
      const de = row.exact ? decision(row, alpha, "exact") : null;
      const da = decision(row, alpha, "approx");
      const mismatch = de && da && de !== "undecided" && de !== da;
      if (mismatch) mismatches.push(row.name);
      let exactCell;
      if (row.error) exactCell = `<div class="r-error">${esc(errorText(row.error, run.settings))}</div>`;
      else if (!row.exact) exactCell = '<span class="na">—</span><span class="sub">approximation only</span>';
      else {
        let ref = "";
        if (row.exact.note || !row.exact.exact) ref = `<sup class="ref">${notes.add(row)}</sup>`;
        exactCell = `<span class="pval${de === "reject" ? " sig" : ""}">${esc(exactText(row.exact))}</span>${ref}`;
        if (noBounds(row.exact)) exactCell += '<span class="sub">no bounds in time</span>';
        else if (!row.exact.exact) exactCell += '<span class="sub">certified bounds</span>';
        if (de === "undecided" && !noBounds(row.exact)) exactCell += `<span class="tag tag-grey">undecided at α</span>`;
      }
      let approxCell = '<span class="na">—</span>';
      if (row.approx && !row.error) {
        approxCell = `<span class="pval${da === "reject" ? " sig" : ""}">${esc(formatP(row.approx))}</span><span class="sub">${esc(row.approx.label)}</span>`;
        if (mismatch) approxCell += '<span class="tag tag-warn">different decision</span>';
      }
      const stat = row.stat && !row.error ? `<span class="lbl">${esc(row.stat.label)} =</span> ${esc(formatStat(row.stat.value))}` : "";
      const method = row.exact && !row.error ? METHODS[row.exact.method] ?? row.exact.method : row.approx && !row.error ? "Formula" : "";
      const methodSub = row.id === "midp" || (!row.exact && row.approx) ? '<span class="sub">in JavaScript</span>' : "";
      return `<tr class="${mismatch ? "mismatch" : ""}"><td data-label="Test"><div class="r-name">${esc(row.name)}</div><div class="r-explain">${esc(row.explain)}</div></td>
        ${td("Statistic", stat, "r-stat")}${td("Exact p-value", exactCell)}${td("Approximate p-value", approxCell)}
        ${td("Method", method ? esc(method) + methodSub : "", "r-method")}
        ${td("Time", row.ms !== undefined && !row.error ? esc(formatTime(row.ms)) : "", "num r-time")}</tr>`;
    })
    .join("");
  $("results-body").innerHTML = body;
  $("notes").innerHTML = notes
    .texts()
    .map((n) => `<li>${esc(n)}</li>`)
    .join("");
  const mm = $("mismatch");
  mm.hidden = !mismatches.length;
  if (mismatches.length)
    mm.innerHTML = `<strong>Different decisions at α = ${esc(String(alpha))}.</strong> For ${mismatches.length === 1 ? "1 test" : `${mismatches.length} tests`} (${mismatches.map(esc).join(", ")}), the approximate p-value and the exact p-value are on the two sides of α. Use the exact p-value.`;
  $("legend").innerHTML =
    `<span class="dot"></span> p-value below α = ${esc(String(alpha))}. <span class="swatch"></span> Amber row: the exact and the approximate p-value give different decisions at α. ` +
    "Exact p-values: the exactcounts library, compiled to WebAssembly. Approximate p-values: the usual formulas for a large n, computed in JavaScript." +
    (run.done && run.ms !== undefined ? ` Total time: ${esc(formatTime(run.ms))}.` : "");
}

// ---------------------------------------------------------------- export

const KIND_NAMES = { t22: "2 × 2 table", rxc: "r × c table", mult: "counts with expected probabilities", ord2k: "ordered categories, 2 × k table", ordp: "ordered categories, counts with expected probabilities" };

function resultRows(run) {
  return run.plan.map((t) => run.rows[t.id] ?? { id: t.id, name: t.name, error: { kind: "pending", message: "Not computed." } });
}

function dataText(run) {
  const d = run.data;
  if (d.cells) {
    const head = ["", ...d.colNames];
    const rows = d.cells.map((r, i) => [d.rowNames[i], ...r.map(String)]);
    return pad([head, ...rows]);
  }
  return pad([["Category", "Count", "Expected probability"], ...d.names.map((n, i) => [n, String(d.counts[i]), formatShare(d.probs[i])])]);
}

function pad(rows) {
  const w = rows[0].map((_, j) => Math.max(...rows.map((r) => String(r[j] ?? "").length)));
  return rows.map((r) => r.map((c, j) => String(c ?? "").padEnd(w[j])).join("  ").trimEnd()).join("\n");
}

function resultsText() {
  const run = S.runs[dataKey()];
  if (!run) return "";
  const alpha = alphaNow();
  const lines = [`exactcounts ${$("version").textContent}: ${KIND_NAMES[run.key]}, level α = ${alpha}`, "", dataText(run), ""];
  const table = [["Test", "Statistic", "Exact p-value", "Approximate p-value", "Method", "Time"]];
  const notes = footnotes();
  let differ = false;
  for (const row of resultRows(run)) {
    const stat = row.stat && !row.error ? `${row.stat.label} = ${formatStat(row.stat.value)}` : "";
    let ex = row.error ? errorText(row.error, run.settings) : row.exact ? exactText(row.exact) : "—";
    if (row.exact && !row.error && (row.exact.note || !row.exact.exact)) ex += ` [${notes.add(row)}]`;
    let ap = row.approx && !row.error ? `${formatP(row.approx)} (${row.approx.label})` : "—";
    const de = row.exact && !row.error ? decision(row, alpha, "exact") : null;
    const da = row.error ? null : decision(row, alpha, "approx");
    if (de && da && de !== "undecided" && de !== da) {
      ap += " *";
      differ = true;
    }
    const method = row.exact && !row.error ? METHODS[row.exact.method] ?? row.exact.method : row.approx ? "Formula" : "";
    table.push([row.name, stat, ex, ap, method, row.ms !== undefined && !row.error ? formatTime(row.ms) : ""]);
  }
  lines.push(pad(table));
  const texts = notes.texts();
  if (differ) lines.push("", `* The approximate and the exact p-value give different decisions at α = ${alpha}.`);
  if (texts.length) lines.push("", ...texts.map((n, i) => `[${i + 1}] ${n}`));
  lines.push("", "Exact p-values: exactcounts (https://github.com/louisabraham/exactcounts). Approximate p-values: the usual formulas for a large n.");
  return lines.join("\n");
}

function csvCell(v) {
  const s = v === null || v === undefined ? "" : String(v);
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}

function resultsCsv() {
  const run = S.runs[dataKey()];
  if (!run) return "";
  const alpha = alphaNow();
  const head = ["test", "statistic_name", "statistic", "p_exact", "p_lower", "p_upper", "exact", "p_approx", "approx_method", "alpha", "decision_exact", "decision_approx", "method", "note", "error", "time_ms"];
  const rows = resultRows(run).map((r) => {
    const e = !r.error && r.exact ? r.exact : null;
    const a = !r.error && r.approx ? r.approx : null;
    return [
      r.name,
      r.stat?.label ?? "",
      r.stat && !r.error ? r.stat.value : "",
      e ? e.pvalue : "",
      e ? e.p_lower : "",
      e ? e.p_upper : "",
      e ? e.exact : "",
      a ? (a.p > 0 || !Number.isFinite(a.log10p) ? a.p : `1e${a.log10p.toFixed(3)}`) : "",
      a ? a.label : "",
      alpha,
      e ? decision(r, alpha, "exact") : "",
      a ? decision(r, alpha, "approx") : "",
      e ? e.method : a ? "formula" : "",
      e ? e.note : "",
      r.error ? errorText(r.error, run.settings) : "",
      r.ms !== undefined ? r.ms.toFixed(1) : "",
    ];
  });
  return [head, ...rows].map((r) => r.map(csvCell).join(",")).join("\n") + "\n";
}

async function copyText(text, what) {
  try {
    await navigator.clipboard.writeText(text);
    toast(`${what} copied.`);
  } catch {
    // without the clipboard API (for example over http): a selection
    const ta = document.createElement("textarea");
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand("copy");
    ta.remove();
    toast(ok ? `${what} copied.` : "The browser did not allow the copy.");
  }
}

function downloadCsv() {
  const csv = resultsCsv();
  if (!csv) return;
  const url = URL.createObjectURL(new Blob([csv], { type: "text/csv;charset=utf-8" }));
  const a = document.createElement("a");
  a.href = url;
  a.download = `exactcounts-${dataKey()}.csv`;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

let toastTimer = null;
function toast(text) {
  const t = $("toast");
  t.textContent = text;
  t.hidden = false;
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => (t.hidden = true), 2400);
}

// ---------------------------------------------------------------- power and critical value

let powerRun = 0;

function syncPowerDefaults() {
  const v = validate("mult");
  const n = sum(v.data.counts);
  if (!S.power.nEdited && n > 0) $("power-n").value = String(n);
  // a new list of categories: the observed shares as the alternative
  const nq = $("power-q").value.trim().split(/[\s;]+/).filter(Boolean).length;
  if (nq !== v.data.counts.length && n > 0) setObservedShares();
}

function setObservedShares() {
  const v = validate("mult");
  const n = sum(v.data.counts);
  if (!(n > 0)) return;
  $("power-q").value = v.data.counts.map((c) => `${c}/${n}`).join("  ");
}

function computePower() {
  const v = validate("mult");
  const out = $("power-out");
  $("power-n-error").textContent = "";
  $("power-q-error").textContent = "";
  if (!v.ok) {
    out.innerHTML = '<div class="inline-error">Correct the data first: the null probabilities come from the table of counts.</div>';
    return;
  }
  const st = readSettings();
  const n = parseCount($("power-n").value);
  let bad = false;
  if (n.error || !(n.value > 0)) {
    $("power-n-error").textContent = n.error ?? "Enter a total above 0.";
    bad = true;
  }
  const qs = $("power-q").value.trim().split(/[\s;]+/).filter(Boolean);
  const q = qs.map(parseProb);
  const k = v.data.counts.length;
  if (q.length !== k) {
    $("power-q-error").textContent = `Enter ${k} probabilities, one for each category (now: ${q.length}).`;
    bad = true;
  } else if (q.some((r) => r.error)) {
    $("power-q-error").textContent = q.find((r) => r.error).error;
    bad = true;
  } else if (Math.abs(sum(q.map((r) => r.value)) - 1) > 1e-6) {
    $("power-q-error").textContent = `The probabilities sum to ${Number(sum(q.map((r) => r.value)).toPrecision(6))}, not to 1.`;
    bad = true;
  }
  if (bad || !st.ok) return;
  const stat = $("power-stat").value;
  const runId = ++powerRun;
  out.innerHTML = '<div class="pending"><span class="spinner"></span> Computing… <button type="button" class="btn btn-small btn-danger" id="power-cancel">Cancel</button></div>';
  S.power.pending = { runId, stat, alpha: st.alpha, n: n.value };
  engine.post({ type: "power", runId, p: v.data.probs, q: q.map((r) => r.value), n: n.value, alpha: st.alpha, stat, lam: st.lam });
}

const STAT_SYMBOL = { chisq: "X²", llr: "G", cressie_read: "CR", prob: "−log P" };

function powerAnswer(m) {
  engine.busy = false;
  const p = S.power.pending;
  if (!p || m.runId !== p.runId) return;
  S.power.pending = null;
  const out = $("power-out");
  if (m.error) {
    out.innerHTML = `<div class="inline-error">${esc(m.error)}</div>`;
    return;
  }
  const r = m.result;
  const sym = STAT_SYMBOL[p.stat];
  out.innerHTML = `
    <div class="metric"><div class="m-label">Critical value</div><div class="m-value">${esc(sym)} ≥ ${esc(formatStat(r.t))}</div>
      <div class="m-text">The test rejects when ${esc(sym)} is at least this value.</div></div>
    <div class="metric"><div class="m-label">Exact level</div><div class="m-value">${esc(formatP(r.size, 4))}</div>
      <div class="m-text">The probability to reject under the null. It is at most α = ${esc(String(p.alpha))}.</div></div>
    <div class="metric"><div class="m-label">Power</div><div class="m-value">${esc(formatP(r.power))}</div>
      <div class="m-text">The probability to reject at the alternative, with n = ${esc(formatInt(p.n))}. Time: ${esc(formatTime(r.ms))}.</div></div>`;
}

// ---------------------------------------------------------------- events

function bind() {
  $("kinds").addEventListener("click", (e) => {
    const b = e.target.closest(".kind");
    if (!b) return;
    S.kind = b.dataset.kind;
    renderAll();
  });
  $("kinds").addEventListener("keydown", (e) => {
    if (!["ArrowRight", "ArrowLeft", "ArrowDown", "ArrowUp"].includes(e.key)) return;
    e.preventDefault();
    const i = KINDS.findIndex((k) => k.id === S.kind);
    const d = e.key === "ArrowRight" || e.key === "ArrowDown" ? 1 : -1;
    S.kind = KINDS[(i + d + KINDS.length) % KINDS.length].id;
    renderAll();
    document.querySelector(`.kind[data-kind="${S.kind}"]`).focus();
  });
  $("ord-mode").addEventListener("click", (e) => {
    const b = e.target.closest("button");
    if (!b) return;
    S.ordMode = b.dataset.mode;
    renderAll();
  });
  const ed = $("editor");
  ed.addEventListener("input", onEditorInput);
  ed.addEventListener("click", onEditorClick);
  ed.addEventListener("paste", onEditorPaste);
  ed.addEventListener("focusin", (e) => cellTip(e.target));
  ed.addEventListener("focusout", () => cellTip(null));
  ed.addEventListener("keydown", (e) => {
    // Enter: the next field down
    if (e.key !== "Enter" || e.ctrlKey || e.metaKey || !(e.target instanceof HTMLInputElement)) return;
    const el = e.target;
    let next = null;
    if (el.dataset.r !== undefined) next = ed.querySelector(`[data-r="${+el.dataset.r + 1}"][data-c="${el.dataset.c}"]`);
    else if (el.dataset.count !== undefined) next = ed.querySelector(`[data-count="${+el.dataset.count + 1}"]`);
    else if (el.dataset.prob !== undefined) next = ed.querySelector(`[data-prob="${+el.dataset.prob + 1}"]`);
    if (next) {
      e.preventDefault();
      next.focus();
      next.select();
    }
  });
  $("data-errors").addEventListener("click", (e) => {
    if (e.target.id !== "normalize") return;
    const key = dataKey();
    const L = S.lists[key];
    const v = validate(key);
    const s = sum(v.data.probs);
    // 10 digits: the sum of the rounded values is 1 within 1e-6
    L.probs = v.data.probs.map((p) => formatShare(p / s, 10));
    renderEditor();
    dataChanged();
  });
  $("example").addEventListener("change", (e) => {
    const id = e.target.value;
    e.target.value = "";
    if (id) loadExample(id);
  });
  $("clear-btn").addEventListener("click", clearData);
  $("paste-btn").addEventListener("click", () => {
    const p = $("paste-panel");
    p.hidden = !p.hidden;
    $("paste-error").textContent = "";
    if (!p.hidden) $("paste-area").focus();
  });
  $("paste-cancel").addEventListener("click", () => ($("paste-panel").hidden = true));
  $("paste-use").addEventListener("click", () => {
    const key = dataKey();
    const block = parseBlock($("paste-area").value);
    const err = isTable(key) ? applyTable(key, interpretTable(block)) : applyList(key, interpretCounts(block));
    if (err) {
      $("paste-error").textContent = err;
      return;
    }
    $("paste-panel").hidden = true;
    $("paste-area").value = "";
  });
  $("test-list").addEventListener("change", (e) => {
    const id = e.target.dataset.test;
    if (!id) return;
    const key = dataKey();
    const off = (S.unchecked[key] ??= new Set());
    if (e.target.checked) off.delete(id);
    else off.add(id);
  });
  $("alpha").addEventListener("input", () => {
    readSettings();
    renderResults();
  });
  for (const id of ["max-seconds", "lam"])
    $(id).addEventListener("input", () => {
      readSettings();
      if (id === "lam") renderTests();
      markStale(dataKey());
    });
  $("run").addEventListener("click", run);
  $("cancel-btn").addEventListener("click", () => cancel(true));
  document.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && (e.ctrlKey || e.metaKey) && e.target.id !== "paste-area") {
      e.preventDefault();
      run();
    }
  });
  $("copy-btn").addEventListener("click", () => copyText(resultsText(), "The results were"));
  $("csv-btn").addEventListener("click", downloadCsv);
  $("cite-copy").addEventListener("click", () => copyText($("citation-text").textContent.trim().replace(/\s+/g, " "), "The citation was"));
  $("bibtex-copy").addEventListener("click", () => copyText($("bibtex").textContent.trim(), "The BibTeX entry was"));
  $("power-btn").addEventListener("click", computePower);
  $("power-observed").addEventListener("click", setObservedShares);
  $("power-n").addEventListener("input", () => (S.power.nEdited = true));
  $("power-out").addEventListener("click", (e) => {
    if (e.target.id !== "power-cancel") return;
    S.power.pending = null;
    $("power-out").innerHTML = '<div class="inline-error">Cancelled.</div>';
    if (current) cancel(false);
    else engine.restart();
  });
}

// ---------------------------------------------------------------- start

renderKinds();
bind();
engine.start();
S.kind = "t22";
loadExample("trial");
