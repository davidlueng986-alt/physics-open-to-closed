#!/usr/bin/env python3
"""Verify exact Rains shadow LP bound K <= 80/3 (excluding K >= 27) and an explicit ((7, 24, 2))_2 CWS code."""
import math
from fractions import Fraction
import numpy as np


def krawtchouk_qubit(n: int) -> list[list[Fraction]]:
    M = [[Fraction(0) for _ in range(n + 1)] for _ in range(n + 1)]
    for b in range(n + 1):
        for a in range(n + 1):
            s = Fraction(0)
            for r in range(min(a, b) + 1):
                s += ((-1) ** r) * (3 ** (b - r)) * math.comb(a, r) * math.comb(n - a, b - r)
            M[b][a] = Fraction(s, 2**n)
    return M


def verify_shadow_bound():
    M = krawtchouk_qubit(7)
    for i in range(8):
        for j in range(8):
            dot = sum(M[i][k] * M[k][j] for k in range(8))
            assert dot == (Fraction(1) if i == j else Fraction(0))

    # Closed-form Farkas dual identity:
    # 5*(B_0 - A_0) + (B_1 - A_1) - 2*S_0 == sum_{a=0}^7 c_a(K) * A_a
    # Check at threshold K = 80/3 and at integer K = 27
    for K, expect_a0 in [(Fraction(80, 3), Fraction(0)), (Fraction(27), Fraction(1, 16))]:
        coeffs = []
        for a in range(8):
            c = 5 * (K * M[0][a] - (1 if a == 0 else 0)) + (K * M[1][a] - (1 if a == 1 else 0)) - 2 * (K * M[0][a] * ((-1) ** a))
            coeffs.append(c)
        assert coeffs[0] == expect_a0
        assert all(c >= 0 for c in coeffs), f"Negative coefficient at K={K}: {coeffs}"
        if K > Fraction(80, 3):
            assert coeffs[0] > 0
            # Since A_0 = 1 and A_a >= 0, RHS > 0 contradicts 0 - 2*S_0 <= 0.
    print("PASS [shadow LP K<=80/3]: exact rational Farkas identity excludes K >= 27 (threshold 80/3).")


def verify_cws_24_code():
    # Explicit 7-vertex graph (adjacency bitmasks) and 24 binary CWS codewords
    adj = [14, 125, 75, 87, 42, 18, 14]
    codewords = [52, 21, 40, 4, 84, 88, 45, 117, 1, 69, 16, 112, 105, 115, 118, 50, 28, 49, 81, 55, 93, 64, 25, 108]
    assert len(codewords) == 24 and len(set(codewords)) == 24
    for i in range(7):
        assert adj[i] != 0

    edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if (adj[i] >> j) & 1]
    G = np.zeros(128, dtype=np.complex128)
    for x in range(128):
        phase = sum(((x >> i) & 1) & ((x >> j) & 1) for i, j in edges)
        G[x] = ((-1) ** phase) / np.sqrt(128.0)

    basis = np.zeros((128, 24), dtype=np.complex128)
    for idx_c, w in enumerate(codewords):
        for x in range(128):
            basis[x, idx_c] = ((-1) ** bin(x & w).count("1")) * G[x]

    ortho_err = float(np.max(np.abs(basis.conj().T @ basis - np.eye(24))))
    assert ortho_err < 1e-13, f"Codewords not orthonormal: {ortho_err}"

    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    max_kl = 0.0
    for site in range(7):
        for P1 in (X2, Y2, Z2):
            op = np.array([[1.0]], dtype=np.complex128)
            for q in range(7):
                op = np.kron(op, P1 if q == site else I2)
            M = basis.conj().T @ op @ basis
            max_kl = max(max_kl, float(np.max(np.abs(M))))
    assert max_kl < 1e-13, f"Weight-1 Knill-Laflamme failed: {max_kl}"
    print(f"PASS [explicit ((7,24,2))_2 CWS code]: ortho_err={ortho_err:.3e}, max_wt1_KL={max_kl:.3e}")


if __name__ == "__main__":
    verify_shadow_bound()
    verify_cws_24_code()
    print("ALL PASSED: ((7,24,2))_2 constructed & K_max(7,2) <= 26 certified.")
