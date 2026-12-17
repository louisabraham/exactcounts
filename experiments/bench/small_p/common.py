"""Helpers of the small-p experiments: the exact enumerator, and the relative error."""
from __future__ import annotations

import os
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
ENUM = os.path.join(HERE, "build", "enum_exact")
sys.path.insert(0, os.path.dirname(HERE))  # experiments/bench, for tools.py

# Margin of the near-tie check, on the scale of the statistic. It is larger
# than every tie tolerance of the tools:
#   ours: 1e-8 max(|T|, 1) for multinomial tests, 1e-7 on log Pr for tables;
#   ExactMultinom: a relative 1e-8; fisher.test: a relative 1e-7 (2 x 2),
#   3.5e-7 on log Pr (network algorithm FEXACT).
NEAR_REL = 1e-6   # multinomial tests: margin = NEAR_REL * max(|T(x)|, 1)
NEAR_TABLE = 1e-6  # tables: margin on log Pr


def run_enum(spec: str, timeout=3600) -> dict:
    """Run the enumerator on one input line; return its output as a dict."""
    o = subprocess.run([ENUM], input=spec, capture_output=True, text=True, timeout=timeout, check=True)
    out = {}
    for line in o.stdout.split("\n"):
        if line.strip():
            k, v = line.split(None, 1)
            out[k] = v.strip()
    for k in ("count", "ntail", "ties", "near", "update_errors", "total_ok"):
        out[k] = int(out[k])
    out["gap"] = float(out["gap"])
    out["key_x"] = float(out["key_x"])
    if out["total_ok"] != 1 or out["update_errors"] != 0:
        raise RuntimeError(f"enumerator check failed: {spec!r} -> {out}")
    return out


def mult_spec(a, x, stat, margin):
    return f"mult {len(a)} {sum(x)} {stat} {margin!r} " + " ".join(map(str, a)) + " " + " ".join(map(str, x))


def table_spec(t, margin):
    return f"table {len(t)} {len(t[0])} {margin!r} " + " ".join(str(v) for r in t for v in r)


def rel_err(p_tool, p_ref: str):
    """|p_tool - p_ref| / p_ref, with p_ref the 40-digit decimal of the enumerator."""
    if p_tool is None:
        return None
    ref = Fraction(p_ref)
    return float(abs(Fraction(p_tool) - ref) / ref)


def dyadic(a, m):
    """The probabilities a_i / 2^m as floats (exact), with sum 1."""
    assert sum(a) == 2 ** m, (a, m)
    return [v / 2 ** m for v in a]
