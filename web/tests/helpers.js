// Shared helpers of the Node tests: the API, loaded from web/dist/ (run
// web/build.sh first), and the comparison of numbers.
import { existsSync, readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

export const WEB = join(dirname(fileURLToPath(import.meta.url)), "..");
export const ROOT = join(WEB, "..");
export const DIST = join(WEB, "dist");

export async function loadApi() {
  const path = join(DIST, "exactcounts.js");
  if (!existsSync(path)) throw new Error("web/dist/ is missing: run web/build.sh first");
  const mod = await import(path);
  return mod.load();
}

// JSON has no Infinity: the strings "Infinity" and "-Infinity" become numbers
export function readJson(...parts) {
  return JSON.parse(readFileSync(join(...parts), "utf8"), (_, v) =>
    v === "Infinity" ? Infinity : v === "-Infinity" ? -Infinity : v,
  );
}

// |a - b| <= rtol * max(|a|, |b|) + atol
export function close(a, b, rtol = 1e-9, atol = 1e-15) {
  if (a === b) return true;
  if (Number.isNaN(a) && Number.isNaN(b)) return true;
  return Math.abs(a - b) <= rtol * Math.max(Math.abs(a), Math.abs(b)) + atol;
}
