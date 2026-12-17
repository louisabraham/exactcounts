// Opens the page of web/dist/ in headless Chrome, checks it, and writes the
// screenshots of web/screenshots/.
//
//   npm run browser              (after web/build.sh)
//
// Needs playwright-core (npm install) and Google Chrome, or the Chromium of
// Playwright (CHROME=/path/to/chrome to choose one). The checks: no error in
// the console, no request to another site, the results of each kind of data,
// the checks of the inputs, paste, Cancel, the power, the CSV file.
import assert from "node:assert/strict";
import { createReadStream, existsSync, mkdirSync, readFileSync, statSync } from "node:fs";
import http from "node:http";
import { extname, join, normalize } from "node:path";

import { chromium } from "playwright-core";

import { DIST, WEB } from "./helpers.js";

const TYPES = {
  ".html": "text/html",
  ".js": "text/javascript",
  ".mjs": "text/javascript",
  ".css": "text/css",
  ".wasm": "application/wasm",
  ".svg": "image/svg+xml",
};

function serve() {
  const server = http.createServer((req, res) => {
    const url = new URL(req.url, "http://localhost");
    const path = normalize(join(DIST, url.pathname === "/" ? "index.html" : decodeURIComponent(url.pathname)));
    if (!path.startsWith(DIST) || !existsSync(path) || statSync(path).isDirectory()) {
      res.writeHead(404);
      res.end("not found");
      return;
    }
    res.writeHead(200, { "Content-Type": TYPES[extname(path)] ?? "application/octet-stream" });
    createReadStream(path).pipe(res);
  });
  return new Promise((resolve) => server.listen(0, "127.0.0.1", () => resolve(server)));
}

async function launch() {
  if (process.env.CHROME) return chromium.launch({ executablePath: process.env.CHROME });
  try {
    return await chromium.launch({ channel: "chrome" });
  } catch {
    return chromium.launch();
  }
}

const SHOTS = join(WEB, "screenshots");
mkdirSync(SHOTS, { recursive: true });

const server = await serve();
const origin = `http://127.0.0.1:${server.address().port}`;
const browser = await launch();
const problems = [];

async function newPage(viewport, deviceScaleFactor = 1) {
  const context = await browser.newContext({ viewport, deviceScaleFactor, acceptDownloads: true });
  const page = await context.newPage();
  page.on("console", (m) => {
    if (m.type() === "error") problems.push(`console: ${m.text()}`);
  });
  page.on("pageerror", (e) => problems.push(`page error: ${e.message}`));
  page.on("request", (r) => {
    if (!r.url().startsWith(origin) && !r.url().startsWith("blob:") && !r.url().startsWith("data:"))
      problems.push(`request to another site: ${r.url()}`);
  });
  await page.goto(`${origin}/`);
  return page;
}

// waits until no row of the results waits for its test
async function results(page) {
  await page.waitForSelector("#results:not([hidden])");
  await page.waitForFunction(() => {
    const p = document.getElementById("progress");
    return p.hidden && !document.querySelector("#results-body .spinner, #results-body .pending");
  }, null, { timeout: 60000 });
  return page.$$eval("#results-body tr", (trs) =>
    trs.map((tr) => ({
      name: tr.querySelector(".r-name")?.textContent,
      cells: [...tr.querySelectorAll("td")].map((td) => td.textContent.trim()),
      mismatch: tr.classList.contains("mismatch"),
    })),
  );
}

// a screenshot with no toast: the whole page, or from the top to the bottom of `until`
async function shot(page, name, until = null) {
  await page.waitForSelector("#toast", { state: "hidden" });
  if (!until) return page.screenshot({ path: join(SHOTS, name), fullPage: true });
  const bottom = await page.$eval(until, (el) => el.getBoundingClientRect().bottom + window.scrollY);
  const width = page.viewportSize().width;
  await page.screenshot({ path: join(SHOTS, name), fullPage: true, clip: { x: 0, y: 0, width, height: bottom + 24 } });
}

async function kind(page, id) {
  await page.click(`.kind[data-kind="${id}"]`);
}

async function example(page, id) {
  await page.selectOption("#example", id);
  return results(page);
}

try {
  // ---- desktop: the 2 x 2 table of the start
  const page = await newPage({ width: 1280, height: 900 });
  let rows = await results(page);
  assert.equal(rows.length, 9, "9 tests of a 2 x 2 table");
  assert.ok(rows.some((r) => r.mismatch), "the clinical trial: the chi-squared test gives another decision");
  assert.match(rows[0].cells[2], /^0\.0995/, `Fisher: ${rows[0].cells[2]}`);
  assert.equal(await page.isVisible("#mismatch"), true);
  await shot(page, "desktop-2x2.png");

  // α changes the marks at once, with no new computation
  await page.fill("#alpha", "0.1");
  rows = await results(page);
  assert.ok(!rows.some((r) => r.mismatch && r.name.startsWith("Fisher")));
  await page.fill("#alpha", "0.05");

  // copy as text: the data, the table of results and the notes
  await page.context().grantPermissions(["clipboard-read", "clipboard-write"], { origin });
  await page.click("#copy-btn");
  const text = await page.evaluate(() => navigator.clipboard.readText());
  assert.match(text, /Treatment\s+9\s+3/);
  assert.match(text, /Pearson X² test\s+X² = 4\.196\s+0\.0995\s+0\.0405 \(χ², 1 df\) \*/);
  assert.match(text, /\* The approximate and the exact p-value give different decisions at α = 0\.05/);
  assert.match(text, /\[1\] Barnard's test, Boschloo's test: /);
  if (process.env.SHOW_TEXT) console.log(text);

  // the CSV file
  const [download] = await Promise.all([page.waitForEvent("download"), page.click("#csv-btn")]);
  const csv = readFileSync(await download.path(), "utf8");
  assert.match(csv, /^test,statistic_name,statistic,p_exact/);
  assert.equal(csv.trim().split("\n").length, 10);

  // checks of the inputs: a count that is not an integer
  await page.fill('#editor input[data-r="0"][data-c="0"]', "2.5");
  assert.match(await page.textContent("#data-errors"), /not a whole number/);
  assert.equal(await page.getAttribute('#editor input[data-r="0"][data-c="0"]', "aria-invalid"), "true");
  assert.match(await page.textContent("#cell-tip"), /not a whole number/);
  assert.equal(await page.isVisible("#cell-tip"), true);
  assert.equal(await page.isVisible("#stale"), true);
  await page.fill('#editor input[data-r="0"][data-c="0"]', "9");
  assert.equal((await page.textContent("#data-errors")).trim(), "");

  // ---- r x c: paste a table with names, then the example of Agresti
  await kind(page, "rxc");
  await page.click("#paste-btn");
  await page.fill("#paste-area", "\tA\tB\tC\nX\t3\t1\t2\nY\t0\t4\t1\nZ\t2\t1\t5\n");
  await page.click("#paste-use");
  assert.equal(await page.inputValue('#editor input[data-col-name="2"]'), "C");
  await page.click("#run");
  rows = await results(page);
  assert.match(rows[0].cells[2], /^0\.117/, `Fisher-Freeman-Halton: ${rows[0].cells[2]}`);
  rows = await example(page, "job");
  assert.match(rows[0].cells[2], /^0\.783/, `job satisfaction: ${rows[0].cells[2]}`);

  // an empty row
  await page.click("#clear-btn");
  assert.match(await page.textContent("#data-errors"), /All the counts are 0/);

  // ---- Cancel: a long computation, then a new one in the new worker
  await page.click("#paste-btn");
  const big = Array.from({ length: 6 }, (_, i) => Array.from({ length: 6 }, (_, j) => 20 + ((i * 7 + j * 3) % 11)).join("\t")).join("\n");
  await page.fill("#paste-area", big);
  await page.click("#paste-use");
  await page.fill("#max-seconds", "60");
  await page.click("#run");
  await page.waitForSelector("#progress:not([hidden])");
  await page.waitForTimeout(1500);
  await page.click("#cancel-btn");
  rows = await page.$$eval("#results-body tr", (trs) => trs.map((tr) => tr.textContent));
  assert.ok(rows.some((t) => t.includes("Cancelled")), "cancelled rows");
  await page.fill("#max-seconds", "10");
  rows = await example(page, "dose");
  assert.equal(rows.length, 3);
  assert.ok(rows.some((r) => r.mismatch), "sparse 2 x 3 table: different decisions");

  // ---- counts with expected probabilities: Mendel, a sum that is not 1, the power
  await kind(page, "mult");
  rows = await example(page, "mendel");
  assert.match(rows[0].cells[2], /^0\.927/, `Mendel X²: ${rows[0].cells[2]}`);
  await page.fill('#editor input[data-prob="0"]', "0.5");
  assert.match(await page.textContent("#data-errors"), /sum to 0\.9375/);
  await page.click("#normalize");
  assert.equal((await page.textContent("#data-errors")).trim(), "");
  await example(page, "mendel");
  await page.fill("#power-q", "0.6 0.17 0.17 0.06");
  await page.click("#power-btn");
  await page.waitForSelector("#power-out .metric");
  const power = await page.textContent("#power-out");
  assert.match(power, /Critical value/);
  await shot(page, "desktop-multinomial.png", "#power-card");
  rows = await example(page, "benford");
  assert.match(rows[0].cells[2], /^< /, `Benford: an upper bound, ${rows[0].cells[2]}`);

  // ---- ordered categories
  await kind(page, "ord");
  rows = await example(page, "likert");
  assert.equal(rows.length, 3);
  assert.match(rows[0].cells[2], /^0\.0137/, `Mann-Whitney: ${rows[0].cells[2]}`);
  await shot(page, "desktop-ordered.png", "#results");
  rows = await example(page, "week");
  assert.equal(rows.length, 4);
  await page.close();

  // ---- phone
  const phone = await newPage({ width: 390, height: 844 }, 2);
  await results(phone);
  const width = await phone.evaluate(() => document.documentElement.scrollWidth);
  assert.ok(width <= 390, `no horizontal scroll on a phone (width ${width})`);
  await kind(phone, "mult");
  await example(phone, "benford");
  const width2 = await phone.evaluate(() => document.documentElement.scrollWidth);
  assert.ok(width2 <= 390, `no horizontal scroll on a phone, list of counts (width ${width2})`);
  await kind(phone, "t22");
  await phone.waitForSelector("#results-body tr");
  // the first results, one card for each test
  await phone.evaluate(() => document.getElementById("results").scrollIntoView());
  await phone.waitForSelector("#toast", { state: "hidden" });
  await phone.screenshot({ path: join(SHOTS, "phone-results.png") });
  await phone.close();

  assert.deepEqual(problems, []);
  console.log("browser checks: all passed; screenshots in", SHOTS);
} catch (e) {
  console.error(e);
  if (problems.length) console.error(problems.join("\n"));
  process.exitCode = 1;
} finally {
  await browser.close();
  server.close();
}
