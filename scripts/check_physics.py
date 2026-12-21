#!/usr/bin/env python3
"""Assert physics invariants on a simulation CSV output.

Usage: check_physics.py <result.csv>
Exits non-zero with a message on the first violated invariant.

Runs are intentionally non-reproducible (per-thread RNG seeding), so the
checker is invariant-based rather than value-exact. Invariants observed on
healthy runs with T0 = 300 K:
  - header matches exactly, steps strictly increasing from 0
  - every value finite
  - |SumForces| < 1e-6, |SumMomentum| < 1e-6  (Newton 3rd law / momentum conservation)
  - -2000 < U_LJ < 0, 0 < U_K < 5000          (energy in a sane band)
  - 0 < T < 600                               (near T0=300 K, not exploded)
"""

import math
import sys

HEADER = "Step,SumForces,SumMomentum,U_LJ,U_K,SumEnergy,T"


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def main(path: str) -> None:
    with open(path) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    if not lines or lines[0] != HEADER:
        fail(f"bad header: {lines[0] if lines else '<empty>'!r}")

    prev_step = -1
    for n, ln in enumerate(lines[1:], start=1):
        fields = ln.split(",")
        if len(fields) != 7:
            fail(f"line {n}: expected 7 columns, got {len(fields)}")
        step, s_f, s_p, u_lj, u_k, u_tot, t = (float(v) for v in fields)

        if not step.is_integer():
            fail(f"line {n}: step not an integer: {step}")
        if int(step) <= prev_step:
            fail(f"line {n}: steps not strictly increasing ({prev_step} -> {step})")
        prev_step = int(step)

        for name, v in (("SumForces", s_f), ("SumMomentum", s_p), ("U_LJ", u_lj),
                        ("U_K", u_k), ("SumEnergy", u_tot), ("T", t)):
            if not math.isfinite(v):
                fail(f"line {n}: {name} not finite: {v}")

        if abs(s_f) >= 1e-6:
            fail(f"line {n}: |SumForces| too large: {s_f}")
        if abs(s_p) >= 1e-6:
            fail(f"line {n}: |SumMomentum| too large: {s_p}")
        if not (-2000.0 < u_lj < 0.0):
            fail(f"line {n}: U_LJ out of band: {u_lj}")
        if not (0.0 < u_k < 5000.0):
            fail(f"line {n}: U_K out of band: {u_k}")
        if not (0.0 < t < 600.0):
            fail(f"line {n}: T out of band: {t}")

    print(f"OK: {len(lines) - 1} data lines, all invariants hold")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(f"usage: {sys.argv[0]} <result.csv>", file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1])
