"""The result of every test of exactcounts, and the checks of the inputs."""
from __future__ import annotations

import math
import numbers
import warnings
from dataclasses import dataclass

# The largest count and the largest total that the C++ core accepts.
MAX_COUNT = 2**31 - 1


class WideIntervalWarning(UserWarning):
    """The p-value is not exact, and its certified interval is wide."""


@dataclass(frozen=True)
class TestResult:
    """Result of an exact test.

    statistic: the value of the test statistic.
    pvalue: the p-value. When exact is True, p_lower == p_upper == pvalue.
    p_lower, p_upper: certified bounds, p_lower <= true p-value <= p_upper.
        When exact is False, pvalue == p_upper, which is a valid
        (conservative) p-value.
    exact: True when the p-value is exact (up to rounding, about 1e-13).
    method: the algorithm, with the names of the paper: "bypass" (last-level
        bypass), "mitm" (meet in the middle), "dp" (dynamic programming over
        the cumulative counts), "fourier" (bounds of r x c tables),
        "chernoff" (a certified upper bound), "trivial" (no computation).
    note: why the p-value is not exact ("time limit", "memory limit", ...),
        or other details of the method; empty when there is nothing to say.
    work: the number of points, states or operations (a diagnostic).
    grid: multinomial_test with method "dp": the number of bins of the last
        run (0: the exact lists).
    below_theta: multinomial_test with theta > 0: pvalue is only a certified
        upper bound below theta.
    """

    __test__ = False  # not a test class for pytest

    statistic: float
    pvalue: float
    p_lower: float
    p_upper: float
    exact: bool
    method: str
    note: str = ""
    work: int = 0
    grid: int = 0
    below_theta: bool = False

    @classmethod
    def _from_core(cls, d, test=None):
        r = cls(float(d["statistic"]), float(d["pvalue"]), float(d["p_lower"]),
                float(d["p_upper"]), bool(d["exact"]), str(d["method"]), str(d.get("note", "")),
                int(d.get("work", 0)))
        if test:
            r._warn_if_wide(test)
        return r

    def _warn_if_wide(self, test, tol=0.1):
        """A warning when the interval is wider than tol * p_upper."""
        if self.exact or self.below_theta or not self.p_upper - self.p_lower > tol * self.p_upper:
            return
        why = f" ({self.note})" if self.note else ""
        hint = ("The p-value is below about 1e-300, the limit of the computation."
                if self.p_upper < 1e-290 else "Increase max_seconds for a narrower interval.")
        warnings.warn(
            f"{test}: the p-value is not exact; it is in the certified interval "
            f"[{self.p_lower:.4g}, {self.p_upper:.4g}]{why}. pvalue = p_upper is a valid "
            f"but conservative p-value. {hint}",
            WideIntervalWarning, stacklevel=3)


_TABULATE = ("x holds the counts per category, not observations; to test observations, "
             "tabulate them first (numpy.bincount or numpy.unique(..., return_counts=True))")


def counts(x, name="x", kmin=2):
    """x as a list of int. Each value must be an integer >= 0 and <= 2**31 - 1
    (3.0 is accepted, 2.7, NaN and -1 are not)."""
    if isinstance(x, (str, bytes)):
        raise ValueError(f"{name} must be a sequence of counts")
    try:
        vals = list(x)
    except TypeError:
        raise ValueError(f"{name} must be a sequence of counts") from None
    out = []
    for v in vals:
        if isinstance(v, bool) or not isinstance(v, numbers.Real):
            raise ValueError(f"{name} must hold numbers (got {v!r}); {_TABULATE}")
        f = float(v)
        if not math.isfinite(f) or f != math.floor(f) or f < 0 or f > MAX_COUNT:
            raise ValueError(f"{name} must hold integers >= 0 and <= 2**31 - 1 (got {v!r}); "
                             f"{_TABULATE.replace('x holds', name + ' holds')}")
        out.append(int(f))
    if len(out) < kmin:
        raise ValueError(f"{name} must have at least {kmin} categories")
    return out


def probs(p, name="p", k=None, normalize=False):
    """p as a list of float: finite, >= 0, with a sum of 1 (within 1e-6).

    normalize=True (the multinomial functions): a sum other than 1 gives a
    DeprecationWarning, and p is divided by its sum.
    """
    if isinstance(p, (str, bytes)):
        raise ValueError(f"{name} must be a sequence of probabilities")
    try:
        p = [float(v) for v in p]
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a sequence of probabilities") from None
    if len(p) < 2:
        raise ValueError(f"{name} must have at least 2 categories")
    if k is not None and len(p) != k:
        raise ValueError(f"x and {name} must have the same length")
    if not all(math.isfinite(v) and v >= 0 for v in p):
        raise ValueError(f"all entries of {name} must be finite and >= 0")
    s = math.fsum(p)
    if not s > 0:
        raise ValueError(f"{name} must have a positive sum")
    if abs(s - 1.0) > 1e-6:
        if not normalize:
            raise ValueError(
                f"{name} must sum to 1 (its sum is {s:.6g}): {name} holds the null probabilities. "
                "For a 2 x k table, give the second row as y=...")
        warnings.warn(f"{name} does not sum to 1 (its sum is {s:.6g}); it is divided by its sum. "
                      "From the next version, this is an error.", DeprecationWarning, stacklevel=3)
        p = [v / s for v in p]
    return p


def max_seconds(v):
    """The time limit for the C++ core: a float > 0, or inf for no limit.

    None and math.inf: no limit. 0 (the old value for no limit) gives a
    DeprecationWarning.
    """
    if v is None:
        return math.inf
    v = float(v)
    if v == 0:
        warnings.warn("max_seconds=0 for no time limit is deprecated; use max_seconds=math.inf "
                      "(or None)", DeprecationWarning, stacklevel=3)
        return math.inf
    if not v > 0:
        raise ValueError("max_seconds must be > 0 (math.inf or None: no time limit)")
    return v


def max_memory_gb(v):
    """The memory budget for the C++ core, in GB: a float > 0, or inf for no limit (None too)."""
    if v is None:
        return math.inf
    v = float(v)
    if not v > 0:
        raise ValueError("max_memory_gb must be > 0 (math.inf or None: no limit)")
    return v


def method_alias(method, old, new, test):
    """The new name of a method, with a DeprecationWarning for the old one."""
    if method == old:
        warnings.warn(f"{test}: method='{old}' is deprecated; use method='{new}'",
                      DeprecationWarning, stacklevel=3)
        return new
    return method
