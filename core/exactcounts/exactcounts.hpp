// exactcounts: exact p-values for tests on counts. Header-only, C++17.
// One header per family of tests; this one includes them all.
//
//   multinomial.hpp    multinomial tests: last-level bypass, meet in the
//                      middle, dynamic programming (exact lists, binning)
//   table2k.hpp        2 x k tables, conditional on the margins
//   rxc.hpp            r x c tables
//   rxc_bounds.hpp     certified bounds of r x c tables from the conditional law
//   ranks.hpp          Mann-Whitney / Wilcoxon with ties
//   unconditional.hpp  Barnard and Boschloo 2 x 2 tests
//   ordered.hpp        KS, CvM, Anderson-Darling, Watson, boxes
//   tail_update.hpp    binomial and hypergeometric tails updated step by step
//   lpmf.hpp           the parts of Loader's log-probabilities
//   control.hpp        time limits, memory limits and interrupts
//   result.hpp         TestResult
//
// Copyright (c) 2026 Louis Abraham. MIT license.
#pragma once

#include "control.hpp"
#include "result.hpp"
#include "multinomial.hpp"
#include "table2k.hpp"
#include "rxc.hpp"
#include "ranks.hpp"
#include "unconditional.hpp"
#include "ordered.hpp"
