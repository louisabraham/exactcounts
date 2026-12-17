// Time limits, memory budgets and interrupts of the exactcounts library
// (header-only, C++17).
//
// Deadline: the time limit of a call (max_seconds). passed() also checks for
//   an interrupt (Ctrl-C), so each loop that checks its deadline can be
//   interrupted.
// check_interrupt(): call it often in a long loop. About every 0.1 s, it calls
//   interrupt_check, which the Python and R bindings set (PyErr_CheckSignals,
//   R_CheckUserInterrupt). When that returns true, it throws Interrupted.
//   interrupt_check is thread_local: the worker threads of a call do not check.
// TimeLimit, MemoryLimit: thrown when a test that has no certified bounds
//   reaches its time limit or its memory budget. The message names the
//   option to change.
//
// Copyright (c) 2026 Louis Abraham. MIT license.
#pragma once

#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace exactcounts {

// The user interrupted the computation (Ctrl-C).
struct Interrupted : std::runtime_error {
  Interrupted() : std::runtime_error("computation interrupted by the user") {}
};

// No result within max_seconds, and the test has no certified bounds.
struct TimeLimit : std::runtime_error {
  explicit TimeLimit(const std::string &what) : std::runtime_error(what) {}
};

// The computation needs more memory than its budget, and the test has no
// certified bounds.
struct MemoryLimit : std::runtime_error {
  explicit MemoryLimit(const std::string &what) : std::runtime_error(what) {}
};

// Set by the bindings for the duration of a call. Returns true when the user
// asked to stop.
using InterruptCheck = bool (*)();
inline thread_local InterruptCheck interrupt_check = nullptr;
inline thread_local std::chrono::steady_clock::time_point interrupt_next{};

// Calls interrupt_check about every 0.1 s; throws Interrupted when it returns
// true. The cost is one read of the clock.
inline void check_interrupt() {
  if (interrupt_check == nullptr)
    return;
  const auto now = std::chrono::steady_clock::now();
  if (now < interrupt_next)
    return;
  interrupt_next = now + std::chrono::milliseconds(100);
  if (interrupt_check())
    throw Interrupted();
}

// Sets interrupt_check for the life of the object (one call of a binding).
struct InterruptScope {
  InterruptCheck old;
  explicit InterruptScope(InterruptCheck f) : old(interrupt_check) {
    interrupt_check = f;
    interrupt_next = std::chrono::steady_clock::time_point{};
  }
  ~InterruptScope() { interrupt_check = old; }
  InterruptScope(const InterruptScope &) = delete;
  InterruptScope &operator=(const InterruptScope &) = delete;
};

// The time limit of a call. seconds <= 0 or infinite: no limit.
struct Deadline {
  bool active = false;
  std::chrono::steady_clock::time_point end;
  Deadline() = default;
  explicit Deadline(double seconds) { set(seconds); }
  void set(double seconds) {
    active = seconds > 0.0 && std::isfinite(seconds);
    if (active)
      end = std::chrono::steady_clock::now() +
            std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                std::chrono::duration<double>(seconds));
  }
  // true when the time is over. Also checks for an interrupt.
  bool passed() const {
    check_interrupt();
    return active && std::chrono::steady_clock::now() > end;
  }
  double left() const {
    if (!active)
      return std::numeric_limits<double>::infinity();
    return std::chrono::duration<double>(end - std::chrono::steady_clock::now())
        .count();
  }
};

// max_seconds of the bindings: 0 or infinite means no limit; NaN or negative
// is an error.
inline void check_max_seconds(double max_seconds) {
  if (!(max_seconds >= 0.0))
    throw std::invalid_argument("max_seconds must be > 0 (Inf: no time limit)");
}

// The message of TimeLimit for a test with no certified bounds.
inline std::string time_limit_message(const std::string &test) {
  return test + ": no result within max_seconds; increase max_seconds "
                "(max_seconds = Inf: no time limit)";
}

}  // namespace exactcounts
