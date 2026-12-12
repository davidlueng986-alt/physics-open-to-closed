#!/usr/bin/env python3
"""Independent exact-rational verifier for intrinsic SU(2) MacWilliams Farkas certificates.

Uses ONLY the Python standard library (fractions, functools, json, math, pathlib, sys) —
no solver, no floating-point arithmetic, and no external dependencies.

Each certificate proves in exact rational arithmetic (Q) that no 2-dimensional
permutation-invariant qubit code of length n and distance d = 2t + 1 exists:
  For any rank-K projector P on Sym^n(C^2) with distance >= d:
    A_a >= 0  (a = 0..n),   A_0 = 1/(n+1),   sum_{a=0}^n A_a = 1/K,
    B_b = K * sum_{a=0}^n M_{b,a} A_a,
    B_b - A_b = 0  (1 <= b <= d-1),   B_b - A_b >= 0  (d <= b <= n),
  where M_{b,a} = (2b+1)/(n+1) * 4F3(-b, b+1, -a, a+1; 1, -n, n+2; 1)
  is Teixeira's closed-form intrinsic SU(2) MacWilliams matrix (arXiv:2605.15372).

For every block length n checked, this script also verifies exact rational
involutivity M^2 == I_{n+1} over Q.

A Farkas certificate (alpha, beta, gamma[1..d-1], mu[d..n] >= 0) verifies:
  1) Exact involutivity M^2 == I_{n+1} over Q;
  2) All mu_b >= 0;
  3) Every primal coefficient c_a >= 0 for a = 0..n;
  4) The constant term rhs = alpha/(n+1) + beta/K < 0;
yielding the contradiction 0 <= sum_a c_a A_a = rhs < 0.
"""
import json
import math
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


@lru_cache(maxsize=None)
def racah_macwilliams_exact(n: int) -> tuple[tuple[Fraction, ...], ...]:
    """Compute Teixeira's exact rational intrinsic SU(2) MacWilliams matrix M_{b,a}."""
    M = [[Fraction(0) for _ in range(n + 1)] for _ in range(n + 1)]
    for b in range(n + 1):
        for a in range(n + 1):
            s = Fraction(0)
            term = Fraction(1)
            kmax = min(a, b)
            for k in range(kmax + 1):
                s += term
                if k < kmax:
                    num = (-b + k) * (b + 1 + k) * (-a + k) * (a + 1 + k)
                    den = (k + 1) * (1 + k) * (-n + k) * (n + 2 + k)
                    term = term * Fraction(num, den)
            M[b][a] = s * Fraction(2 * b + 1, n + 1)
    return tuple(tuple(row) for row in M)


@lru_cache(maxsize=None)
def verify_racah_involution(n: int) -> bool:
    """Verify exact rational involutivity M^2 == I_{n+1} over Q.

    Clears denominators per row and per column using math.lcm so the matrix
    product is checked in exact arbitrary-precision integer arithmetic without
    any loss of exactness over Q.
    """
    M = racah_macwilliams_exact(n)
    size = n + 1
    row_dens = [math.lcm(*(M[i][k].denominator for k in range(size))) for i in range(size)]
    col_dens = [math.lcm(*(M[k][j].denominator for k in range(size))) for j in range(size)]
    row_ints = [
        [M[i][k].numerator * (row_dens[i] // M[i][k].denominator) for k in range(size)]
        for i in range(size)
    ]
    col_ints = [
        [M[k][j].numerator * (col_dens[j] // M[k][j].denominator) for k in range(size)]
        for j in range(size)
    ]
    for i in range(size):
        ri = row_ints[i]
        di = row_dens[i]
        for j in range(size):
            cj = col_ints[j]
            num = sum(ri[k] * cj[k] for k in range(size))
            expected = di * col_dens[j] if i == j else 0
            if num != expected:
                return False
    return True


def verify_certificate(cert: dict) -> tuple[bool, str]:
    n = int(cert["n"])
    K = int(cert["K"])
    d = int(cert["d"])
    alpha = Fraction(cert["alpha"])
    beta = Fraction(cert["beta"])
    gamma = [Fraction(x) for x in cert["gamma"]]
    mu = [Fraction(x) for x in cert["mu"]]

    if n < d:
        return False, f"n={n} < d={d} should be handled by trivial trace-sum proof"
    if len(gamma) != d - 1:
        return False, f"expected {d-1} gamma entries, got {len(gamma)}"
    if len(mu) != n + 1 - d:
        return False, f"expected {n+1-d} mu entries, got {len(mu)}"
    if any(m < 0 for m in mu):
        return False, "negative dual multiplier mu_b found"

    if not verify_racah_involution(n):
        return False, f"exact involutivity M^2 == I_{n+1} failed for n={n}"

    M = racah_macwilliams_exact(n)
    for a in range(n + 1):
        c_a = (alpha if a == 0 else Fraction(0)) + beta
        for idx_b, b in enumerate(range(1, d)):
            c_a += gamma[idx_b] * (K * M[b][a] - (1 if b == a else 0))
        for idx_b, b in enumerate(range(d, n + 1)):
            c_a += mu[idx_b] * (-K * M[b][a] + (1 if b == a else 0))
        if c_a < 0:
            return False, f"primal coefficient c_{a} = {c_a} < 0"

    rhs = alpha / (n + 1) + beta / K
    if rhs >= 0:
        return False, f"rhs = {rhs} >= 0 (contradiction fails)"
    return True, f"n={n}, K={K}, d={d}: OK (M^2=I exact, rhs={rhs})"


def main() -> int:
    here = Path(__file__).resolve().parent
    cert_files = sorted(here.glob("farkas_*.json"))
    if not cert_files:
        print("No farkas_*.json certificate files found.", file=sys.stderr)
        return 1
    total = 0
    checked_ns: set[int] = set()
    for cf in cert_files:
        data = json.loads(cf.read_text(encoding="utf-8"))
        certs = data["certificates"] if isinstance(data, dict) else data
        for cert in certs:
            ok, msg = verify_certificate(cert)
            if not ok:
                print(f"FAIL [{cf.name}]: {msg}", file=sys.stderr)
                return 1
            checked_ns.add(int(cert["n"]))
            total += 1
        print(f"PASS [{cf.name}]: {len(certs)} certificates verified (exact M^2 == I checked)")
    print(
        f"ALL PASSED: {total} exact rational certificates verified across "
        f"{len(checked_ns)} block lengths (exact M^2 == I over Q confirmed)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
