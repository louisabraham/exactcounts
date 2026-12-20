# exactcounts in the browser

A static web page that gives the exact p-values of `exactcounts` for data that
a scientist types or pastes: 2 × 2 tables, r × c tables, counts with expected
probabilities, and ordered categories. The C++ core (`core/exactcounts/`) is
compiled to WebAssembly with emscripten. The tests run in the browser, in a Web
Worker: the counts and the results stay on the computer of the user. The page
counts visits with PostHog (see [Analytics](#analytics)).

For each kind of data, the page shows all the tests that fit it in one table:
the statistic, the exact p-value (or certified bounds), the method and the
time. It marks the p-values below the level α.

![The results of a 2 × 2 table](screenshots/desktop-2x2.png)

## Build

Needs emscripten (`em++`, tested with 6.0.13) and Node 18 or later.

```
web/build.sh            # or: cd web && npm run build
```

The script compiles `src/bindings.cpp` into `dist/exactcounts_wasm.mjs` and
`dist/exactcounts_wasm.wasm` (about 630 KB), and copies the page
(`src/*.html`, `*.css`, `*.js`) into `dist/`. There is no other build step: the
page uses ES modules, and no framework.

## Test

```
cd web
npm test                 # Node: about 95 tests, 2 s
npm install              # once: playwright-core, for the browser checks
npm run browser          # headless Chrome: checks, and the screenshots of screenshots/
```

- `tests/reference.test.js`: the shared reference cases of the library
  (`core/tests/reference_cases.json`), with the WebAssembly module.
- `tests/python.test.js`: calls with other options, against the values of the
  Python package (`tests/python_cases.json`).
- `tests/tables.test.js`: Fisher's test and the mid-p of 2 × 2 tables in
  JavaScript, against SciPy and the module.
- `tests/limits.test.js`: time limits, interrupts and memory limits in
  WebAssembly.
- `tests/page.test.js`: the parsing of the data, the formats, every example, the
  code for R and Python of every example, and the head of `index.html` (the
  analytics script, the Content Security Policy).
- `tests/browser.js`: the page in headless Chrome: no console error, no request
  to another site, each kind of data, the checks of the inputs, paste, Cancel,
  the power, the CSV file, the code for R and Python. The local server has no `/assets/js/ph.js`: its 404
  is expected.

After a change that moves a result on purpose, write the Python values again
(with the Python package of the same version, numpy and scipy):

```
python3 web/tests/make_python_cases.py
```

## Serve

The page must come from a web server (a module worker does not start from a
`file://` URL):

```
python3 -m http.server -d web/dist 8000
```

Then open http://localhost:8000.

## Deploy

The workflow `.github/workflows/web.yml` builds and tests the page on each push
that changes `web/` or `core/`. To deploy to GitHub Pages: set Settings > Pages
> Source to "GitHub Actions", then run the workflow by hand (Actions > web > Run
workflow) with "Deploy" checked.

`web/dist/` is not in git: CI builds it. It holds a binary (the `.wasm` file)
that each change of `core/` changes, so a committed copy would make the
history larger and could differ from the core of the same commit. The
deployed page is always built from the source of its commit.

## Files

| File | Content |
|---|---|
| `src/bindings.cpp` | embind bindings: one function for each function of the Python module `_core` |
| `src/exactcounts.js` | the JavaScript API, with the functions and options of the Python package |
| `src/worker.js` | the Web Worker that runs the tests |
| `src/suite.js` | the tests of each kind of data, and one row of results for each |
| `src/tables.js` | the margins and the expected counts of a table, and Fisher's mid-p of a 2 × 2 table (the module has no mid-p) |
| `src/snippets.js` | the code for R and Python that runs the tests of the results with the same options, with a placeholder for each count |
| `src/app.js`, `index.html`, `style.css` | the page |
| `src/parse.js`, `format.js`, `examples.js` | parsing of typed and pasted data, formats, examples |

## The JavaScript API

The functions and options of the Python package, with the options after the
data in an object:

```js
import { load } from "./exactcounts.js";
const ec = await load();
ec.multinomial_test([315, 108, 101, 32], [9 / 16, 3 / 16, 3 / 16, 1 / 16], { stat: "llr" });
ec.table_test([[3, 1, 2], [0, 4, 1], [2, 1, 5]], { stat: "chisq", max_seconds: 10 });
ec.ks_test([5, 10, 12, 8, 3], null, { y: [2, 6, 10, 12, 9] });
ec.multinomial_power([0.4, 0.2, 0.2, 0.2], [0.25, 0.25, 0.25, 0.25], 40, { alpha: 0.05 });
```

Differences from Python: the probabilities must sum to 1 (no division by the
sum), `threads` must be 1, `max_seconds = 0` is an error, and the errors are
`ExactCountsError` with a `kind` ("invalid_argument", "time_limit",
"memory_limit", "interrupted", "error").

## How it works, and the limits

- One thread. The memory grows from 32 MB up to 2 GB; when it cannot grow,
  the core gets `std::bad_alloc` and gives certified bounds or a memory error.
  Some memory budgets of the core are larger than 2 GB (Mann–Whitney with many
  levels): for these very large cases, use the Python or R package.
- The time limit (`max_seconds`, 10 s by default on the page) works as in
  Python: the core reads `std::chrono::steady_clock`.
- A worker cannot read a message during a computation. The Cancel button
  terminates the worker and starts a new one. The core also calls
  `Module.shouldInterrupt()` about every 0.1 s (the hook of Ctrl-C in Python
  and R); the tests use it.
- C++ exceptions use `-fwasm-exceptions`: the page needs a browser of 2022 or
  later (Chrome 95, Firefox 100, Safari 15.2), with module workers (Firefox
  114).
- The mid-p of a 2 × 2 table is computed in JavaScript (`src/tables.js`): a sum
  of the hypergeometric law, in logs. All the other p-values come from the
  module. The code for R and Python (`src/snippets.js`) has the same sum, with
  `dhyper` (R) or `scipy.stats.hypergeom` (Python).
- The code for R and Python under the results does not contain the counts: each
  count is `NA` (R) or `None` (Python), with the names of the rows, columns or
  categories in comments. The expected probabilities are in the code: they are
  the null hypothesis, not the data. The code was checked by hand: with the
  counts of each example, R and Python give the p-values of the page.
- The page sets a Content Security Policy: scripts, styles and the worker come
  from the site of the page; the hosts of PostHog (US) are allowed for the
  analytics.

## Analytics

The page loads `/assets/js/ph.js`, the PostHog script of the user site
`louisabraham.github.io`, as the other pages of that site do. The path is
root-relative on purpose: on GitHub Pages
(`https://louisabraham.github.io/exactcounts/`) it finds the file of the user
site. Locally there is no such file (a 404), and `ph.js` also stops on
localhost.

PostHog counts the visits. The sections of the data, the results and the power
have the class `ph-no-capture`: PostHog does not capture clicks in them and
does not record their content.
