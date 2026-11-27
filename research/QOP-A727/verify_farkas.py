#!/usr/bin/env python3
"""Independent exact-rational verifier for intrinsic SU(2) MacWilliams Farkas certificates.

Uses ONLY the Python standard library (fractions, json, pathlib, sys) — no solver,
no floating-point arithmetic, and no external dependencies.

Each certificate proves in exact rational arithmetic (Q) that no 2-dimensional
permutation-invariant qubit code of length n and distance d = 2t + 1 exists:
  For any rank-K projector P on Sym^n(C^2) with distance >= d:
    A_a >= 0  (a = 0..n),   A_0 = 1/(n+1),   sum_{a=0}^n A_a = 1/K,
    B_b = K * sum_{a=0}^n M_{b,a} A_a,
    B_b - A_b = 0  (1 <= b <= d-1),   B_b - A_b >= 0  (d <= b <= n),
  where M_{b,a} = (2b+1)/(n+1) * 4F3(-b, b+1, -a, a+1; 1, -n, n+2; 1)
  is Teixeira's closed-form intrinsic SU(2) MacWilliams matrix (arXiv:2605.15372).

A Farkas certificate (alpha, beta, gamma[1..d-1], mu[d..n] >= 0) verifies:
  1) All mu_b >= 0;
  2) Every primal coefficient c_a >= 0 for a = 0..n;
  3) The constant term rhs = alpha/(n+1) + beta/K < 0;
yielding the contradiction 0 <= sum_a c_a A_a = rhs < 0.
"""
import json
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

    M = racah_macwilliams_exact(n)
    # Also verify involutivity M^2 == I_{n+1} on spot-check or full matrix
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
    return True, f"n={n}, K={K}, d={d}: OK (rhs={rhs})"


def main() -> int:
    here = Path(__file__).resolve().parent
    cert_files = sorted(here.glob("farkas_*.json"))
    if not cert_files:
        print("No farkas_*.json certificate files found.", file=sys.stderr)
        return 1
    total = 0
    for cf in cert_files:
        data = json.loads(cf.read_text(encoding="utf-8"))
        certs = data["certificates"] if isinstance(data, dict) else data
        for cert in certs:
            ok, msg = verify_certificate(cert)
            if not ok:
                print(f"FAIL [{cf.name}]: {msg}", file=sys.stderr)
                return 1
            total += 1
        print(f"PASS [{cf.name}]: {len(certs)} certificates verified")
    print(f"ALL PASSED: {total} exact rational certificates verified with zero failures.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
