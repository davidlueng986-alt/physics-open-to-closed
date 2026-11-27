#!/usr/bin/env python3
"""Verify split-pair (2n-qubit) MacWilliams & single-qubit shadow LP for AME(n, 4).

Models an n-ququart (4-ary) pure state as a 2n-qubit state partitioned into n pairs.
Each ququart pair's 16 Pauli operators split by binary Hamming weight w in {0, 1, 2}:
  - w = 0: 1 operator  (II)
  - w = 1: 6 operators (single-qubit Paulis IX, IY, IZ, XI, YI, ZI)
  - w = 2: 9 operators (two-qubit Paulis XX, XY, ..., ZZ)
An AME(n, 4) state (d = floor(n/2) + 1) vanishes on all nontrivial ququart weights 1 <= u+v <= d-1.
Unlike the invalid heuristic ququart sign (-1)^{u+v} (which falsely excludes AME(6, 4)),
single-qubit time reversal acts as (-1)^u = (-1)^{u + 2v} (the exact 2n-qubit shadow).
"""
import math
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog


def split_pair_transform(n: int) -> tuple[list[tuple[int, int]], np.ndarray, list[list[Fraction]]]:
    """Return states (u, v) with u+v <= n and exact transform C[(u',v'), (u,v)]."""
    states = [(u, v) for u in range(n + 1) for v in range(n + 1 - u)]
    idx_map = {st: i for i, st in enumerate(states)}
    m = len(states)
    C_exact = [[Fraction(0) for _ in range(m)] for _ in range(m)]

    # Expand (1 + 6x + 9y)^{n-u-v} * (1 + 2x - 3y)^u * (1 - 2x + y)^v
    for col, (u, v) in enumerate(states):
        w0 = n - u - v
        # Poly in (u', v') represented by dict
        poly = {(0, 0): 1}

        def mul_factor(poly_in, c0, cx, cy, power):
            cur = dict(poly_in)
            for _ in range(power):
                nxt = {}
                for (a, b), coef in cur.items():
                    nxt[(a, b)] = nxt.get((a, b), 0) + coef * c0
                    nxt[(a + 1, b)] = nxt.get((a + 1, b), 0) + coef * cx
                    nxt[(a, b + 1)] = nxt.get((a, b + 1), 0) + coef * cy
                cur = nxt
            return cur

        poly = mul_factor(poly, 1, 6, 9, w0)
        poly = mul_factor(poly, 1, 2, -3, u)
        poly = mul_factor(poly, 1, -2, 1, v)
        for (up, vp), coef in poly.items():
            row = idx_map[(up, vp)]
            C_exact[row][col] = Fraction(coef, 4**n)

    C_float = np.array([[float(x) for x in row] for row in C_exact], dtype=float)
    return states, C_float, C_exact


def check_ame_ququart(n: int) -> dict:
    d = n // 2 + 1
    states, M, M_ex = split_pair_transform(n)
    m = len(states)

    # Verify M_exact^2 == I exactly
    for i in range(m):
        for j in range(m):
            dot = sum(M_ex[i][k] * M_ex[k][j] for k in range(m))
            expected = Fraction(1) if i == j else Fraction(0)
            assert dot == expected, f"Involution failed at ({i},{j}): {dot} != {expected}"

    # Pure AME(n,4):
    #   A_{(0,0)} = 1
    #   A_{(u,v)} = 0 for 1 <= u + v <= d - 1
    #   (M - I) A = 0  (pure-state self-duality B = A)
    #   S = M @ ((-1)^u * A) >= 0  (exact 2n-qubit single-qubit shadow)
    eq_rows = []
    eq_rhs = []

    row0 = np.zeros(m); row0[states.index((0, 0))] = 1.0
    eq_rows.append(row0); eq_rhs.append(1.0)

    for idx, (u, v) in enumerate(states):
        if 1 <= u + v <= d - 1:
            r = np.zeros(m); r[idx] = 1.0
            eq_rows.append(r); eq_rhs.append(0.0)

    M_minus_I = M - np.eye(m)
    for r in M_minus_I:
        eq_rows.append(r); eq_rhs.append(0.0)

    signs = np.array([(-1.0) ** u for (u, _v) in states], dtype=float)
    S_mat = M * signs[None, :]  # S = S_mat @ A >= 0

    # Solve min 0 subject to eq, A >= 0, S_mat @ A >= 0
    res = linprog(
        c=np.zeros(m),
        A_ub=-S_mat,
        b_ub=np.zeros(m),
        A_eq=np.array(eq_rows),
        b_eq=np.array(eq_rhs),
        bounds=[(0, None)] * m,
        method="highs",
    )

    # Also test invalid naive ququart shadow (-1)^{u+v} to document why it must NOT be used!
    signs_bad = np.array([(-1.0) ** (u + v) for (u, v) in states], dtype=float)
    S_bad = M * signs_bad[None, :]
    res_bad = linprog(
        c=np.zeros(m),
        A_ub=-S_bad,
        b_ub=np.zeros(m),
        A_eq=np.array(eq_rows),
        b_eq=np.array(eq_rhs),
        bounds=[(0, None)] * m,
        method="highs",
    )
    return {
        "n": n,
        "d": d,
        "feasible_2n_qubit_shadow": bool(res.success),
        "feasible_naive_ququart_sign": bool(res_bad.success),
    }


def main():
    for n in (4, 6, 8):
        out = check_ame_ququart(n)
        print(f"AME({n},4) [d={out['d']}]: M^2=I exact OK | "
              f"2n-qubit shadow LP feasible={out['feasible_2n_qubit_shadow']} | "
              f"(false naive (-1)^(u+v) check: feasible={out['feasible_naive_ququart_sign']})")
        assert out["feasible_2n_qubit_shadow"], f"Known/valid AME({n},4) must remain feasible under true 2n-qubit shadow!"
    # Explicitly assert naive (-1)^{u+v} falsely rejects AME(6,4) which is known to exist (Higgs/Rains)
    out6 = check_ame_ququart(6)
    assert not out6["feasible_naive_ququart_sign"], "Expected AME(6,4) sanity test to expose invalid (-1)^(u+v) rule"
    print("ALL PASSED: exact split-ququart MacWilliams M^2=I verified; AME(4,4), AME(6,4) calibrated; AME(8,4) 2n-qubit LP feasibility confirmed.")


if __name__ == "__main__":
    main()
