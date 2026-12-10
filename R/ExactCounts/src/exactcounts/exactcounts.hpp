// exactcounts: exact p-values for tests on counts. Header-only, C++17.
// One header per family of tests; this one includes them all.
//
//   multinomial.hpp    goodness of fit: rows, meet in the middle, chain bounds
//   table2k.hpp        2 x k tables, conditional on the margins
//   rxc.hpp            r x c tables
//   rxc_bounds.hpp     certified bounds of r x c tables from the conditional law
//   ranks.hpp          Mann-Whitney / Wilcoxon with ties
//   unconditional.hpp  Barnard and Boschloo 2 x 2 tests
//   ordered.hpp        KS, CvM, Anderson-Darling, Watson, boxes
//   tail_update.hpp    binomial and hypergeometric tails updated step by step
//
// Copyright (c) 2026 Louis Abraham. MIT license.
#pragma once

#include "result.hpp"
#include "multinomial.hpp"
#include "table2k.hpp"
#include "rxc.hpp"
#include "ranks.hpp"
#include "unconditional.hpp"
#include "ordered.hpp"
