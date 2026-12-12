#!/usr/bin/env python3
"""Independent pure-CPU verifier for the 3-copy SU(2)-equivariant SDP infeasibility
certificate of a ((18, 2, 5)) permutation-invariant qubit code (closing QOP-A727).

Requires only Python stdlib and NumPy (no GPU, PyTorch, SciPy, or SDP solver needed).
Optionally supports --mpmath for 50-digit arbitrary-precision cross-checking of all
224 Cholesky factorizations, Wigner 6-j recoupling symbols, and dual-gap accumulation.

Mathematical basis:
  Every complex rank-2 subspace P on Sym^18(C^2) = C^19 with d >= 5 produces a real
  3-copy moment tuple x = (Re T_3(P^{tensor 3}), Tr(Pi_{J12} P^{tensor 2}), A_a(P))
  bounded a priori in Euclidean norm by ||x||_2 <= sqrt(64 + 16 + 0.25) = sqrt(80.25) < 9,
  satisfying all SU(2) 3-copy Knill-Laflamme identities, Lambda^3(C^2) = 0, S_3 symmetry,
  partial-swap & trace consistency, and positive semidefiniteness of the 8 moment
  and copy-3 time-reversal partial transpose blocks (224 PSD blocks total).

  This script loads the strictly interior dual certificate n18_dual_cert.json.gz,
  independently rebuilds every primal operator from scratch in the canonical
  Clebsch-Gordan / Dicke basis (using exact Racah Wigner 6-j symbols for Ttilde_3
  and zero SVD basis choices), verifies z_in >= 0 and strict positive definiteness
  (via Cholesky factorization with explicit Higham backward-error bounds) of all
  224 PSD dual blocks Z_k, audits IEEE-754 Wigner 6-j rounding against exact
  50-digit Decimal Racah arithmetic, and confirms:
      0 <= sum <Z_k, X_k(x)> + <z_in, s_in(x)>
         <= rhs_dual + ||x||_2 * ||residual||_2 + fp_perturbation_bound
         <= rhs_dual + 9 * (||residual||_2 + delta_res) + delta_rhs < 0,
  which is an unconditional contradiction.
"""
import argparse
import gzip
import json
import math
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

# IEEE-754 binary64 unit roundoff u = 2^{-53}
_U_F64 = float(np.finfo(np.float64).eps) / 2.0


def _gamma(k: int) -> float:
    """Higham's backward-error factor gamma_k = k*u / (1 - k*u) in binary64."""
    ku = k * _U_F64
    assert ku < 0.5, f"gamma factor overflow for k={k}"
    return ku / (1.0 - ku)


@lru_cache(maxsize=None)
def _tri(a2: int, b2: int, c2: int) -> float | None:
    if (a2 + b2 + c2) % 2 != 0:
        return None
    s = (a2 + b2 + c2) // 2
    s1, s2, s3 = s - a2, s - b2, s - c2
    if s1 < 0 or s2 < 0 or s3 < 0:
        return None
    return 0.5 * (
        math.lgamma(s1 + 1) + math.lgamma(s2 + 1) + math.lgamma(s3 + 1) - math.lgamma(s + 2)
    )


def wigner_6j_dbl(j1_2: int, j2_2: int, j3_2: int, j4_2: int, j5_2: int, j6_2: int) -> float:
    """IEEE-754 float64 Racah sum for Wigner 6-j symbol with doubled angular momenta."""
    t1 = _tri(j1_2, j2_2, j3_2)
    t2 = _tri(j1_2, j5_2, j6_2)
    t3 = _tri(j4_2, j2_2, j6_2)
    t4 = _tri(j4_2, j5_2, j3_2)
    if t1 is None or t2 is None or t3 is None or t4 is None:
        return 0.0
    ltri = t1 + t2 + t3 + t4
    a = (j1_2 + j2_2 + j3_2) // 2
    b = (j1_2 + j5_2 + j6_2) // 2
    c = (j4_2 + j2_2 + j6_2) // 2
    d = (j4_2 + j5_2 + j3_2) // 2
    e = (j1_2 + j2_2 + j4_2 + j5_2) // 2
    f = (j2_2 + j3_2 + j5_2 + j6_2) // 2
    g = (j1_2 + j3_2 + j4_2 + j6_2) // 2
    kmin = max(a, b, c, d)
    kmax = min(e, f, g)
    total = 0.0
    for k in range(kmin, kmax + 1):
        val = math.exp(
            ltri
            + math.lgamma(k + 2)
            - (
                math.lgamma(k - a + 1)
                + math.lgamma(k - b + 1)
                + math.lgamma(k - c + 1)
                + math.lgamma(k - d + 1)
                + math.lgamma(e - k + 1)
                + math.lgamma(f - k + 1)
                + math.lgamma(g - k + 1)
            )
        )
        total += -val if (k % 2) else val
    return total


@lru_cache(maxsize=None)
def _tri_frac(a2: int, b2: int, c2: int) -> Fraction | None:
    if (a2 + b2 + c2) % 2 != 0:
        return None
    s = (a2 + b2 + c2) // 2
    s1, s2, s3 = s - a2, s - b2, s - c2
    if s1 < 0 or s2 < 0 or s3 < 0:
        return None
    return Fraction(
        math.factorial(s1) * math.factorial(s2) * math.factorial(s3),
        math.factorial(s + 1),
    )


@lru_cache(maxsize=None)
def wigner_6j_exact_dec(
    j1_2: int, j2_2: int, j3_2: int, j4_2: int, j5_2: int, j6_2: int, dps: int = 50
) -> Decimal:
    """Exact rational Racah sum + high-precision Decimal square root for Wigner 6-j."""
    t1 = _tri_frac(j1_2, j2_2, j3_2)
    t2 = _tri_frac(j1_2, j5_2, j6_2)
    t3 = _tri_frac(j4_2, j2_2, j6_2)
    t4 = _tri_frac(j4_2, j5_2, j3_2)
    if t1 is None or t2 is None or t3 is None or t4 is None:
        return Decimal(0)
    tri_prod = t1 * t2 * t3 * t4
    a = (j1_2 + j2_2 + j3_2) // 2
    b = (j1_2 + j5_2 + j6_2) // 2
    c = (j4_2 + j2_2 + j6_2) // 2
    d = (j4_2 + j5_2 + j3_2) // 2
    e = (j1_2 + j2_2 + j4_2 + j5_2) // 2
    f = (j2_2 + j3_2 + j5_2 + j6_2) // 2
    g = (j1_2 + j3_2 + j4_2 + j6_2) // 2
    kmin = max(a, b, c, d)
    kmax = min(e, f, g)
    total = Fraction(0)
    for k in range(kmin, kmax + 1):
        den = (
            math.factorial(k - a)
            * math.factorial(k - b)
            * math.factorial(k - c)
            * math.factorial(k - d)
            * math.factorial(e - k)
            * math.factorial(f - k)
            * math.factorial(g - k)
        )
        term = Fraction(math.factorial(k + 1), den)
        total += -term if (k % 2) else term
    with localcontext() as ctx:
        ctx.prec = dps
        pref = (Decimal(tri_prod.numerator) / Decimal(tri_prod.denominator)).sqrt()
        return pref * (Decimal(total.numerator) / Decimal(total.denominator))


def _wigner_6j_sym_exact_dec(Ji: int, Jl: int, n: int, J2_dst: int, J2_src: int, dps: int = 50) -> Decimal:
    """Symmetry-cached exact 6-j for {2*Ji, n, J2_dst; 2*Jl, n, J2_src}."""
    a, b = (Ji, Jl) if Ji <= Jl else (Jl, Ji)
    c, d = (J2_dst, J2_src) if J2_dst <= J2_src else (J2_src, J2_dst)
    return wigner_6j_exact_dec(2 * a, n, c, 2 * b, n, d, dps)


def cg_int(a: int, b: int, c: int) -> np.ndarray:
    da, db, dc = 2 * a + 1, 2 * b + 1, 2 * c + 1
    Jpa = np.zeros((da, da))
    Jma = np.zeros((da, da))
    for k in range(1, da):
        m = a - k
        Jpa[k - 1, k] = math.sqrt((a - m) * (a + m + 1))
        Jma[k, k - 1] = Jpa[k - 1, k]
    Jpb = np.zeros((db, db))
    Jmb = np.zeros((db, db))
    for k in range(1, db):
        m = b - k
        Jpb[k - 1, k] = math.sqrt((b - m) * (b + m + 1))
        Jmb[k, k - 1] = Jpb[k - 1, k]
    S = a + b - c
    ka_min = max(0, S - (db - 1))
    ka_max = min(da - 1, S)
    coeffs = np.zeros(ka_max - ka_min + 1)
    coeffs[0] = 1.0
    for idx in range(len(coeffs) - 1):
        ka = ka_min + idx
        kb = S - ka
        coeffs[idx + 1] = -coeffs[idx] * Jpb[kb - 1, kb] / Jpa[ka, ka + 1]
    coeffs /= np.linalg.norm(coeffs)
    v_hw = np.zeros(da * db)
    for idx, val in enumerate(coeffs):
        ka = ka_min + idx
        kb = S - ka
        v_hw[ka * db + kb] = val
    cols = [v_hw]
    cur = v_hw
    for _ in range(2 * c):
        mat = cur.reshape(da, db)
        cur = (Jma @ mat + mat @ Jmb.T).reshape(-1)
        cur /= np.linalg.norm(cur)
        cols.append(cur)
    return np.stack(cols, axis=1).reshape(da, db, dc)


def _run_mpmath_crosscheck(
    n: int,
    K: int,
    J2_list: list[int],
    j12_lists: dict[int, list[int]],
    Z_map: dict[tuple[int, int], np.ndarray],
    y_swap: float,
    y_a0: float,
    y_asum: float,
    rhs_f64: float,
    dps: int,
) -> tuple[float, float]:
    """Arbitrary-precision mpmath cross-check of all 224 Cholesky blocks and rhs."""
    import mpmath

    mpmath.mp.dps = dps
    # 1. Arbitrary-precision Cholesky on all 224 PSD blocks
    for blk_idx in range(8):
        for J2 in J2_list:
            Z = Z_map[(blk_idx, J2)]
            m = Z.shape[0]
            Z_mp = mpmath.matrix([[mpmath.mpf(float(Z[r, c])) for c in range(m)] for r in range(m)])
            # Raises ValueError if not strictly positive definite at `dps` precision
            mpmath.cholesky(Z_mp)

    # 2. Arbitrary-precision Ttilde3 diagonal pullback for b in {2, 3} and rhs accumulation
    tr_mp = {
        (b, J2): mpmath.fsum(mpmath.mpf(float(Z_map[(b, J2)][i, i])) for i in range(len(j12_lists[J2])))
        for b in (2, 3)
        for J2 in J2_list
    }
    sign_n = -1 if (n % 2) else 1
    for J2_dst in J2_list:
        for J2_src in J2_list:
            common = [J12 for J12 in j12_lists[J2_dst] if J12 in j12_lists[J2_src]]
            if not common:
                continue
            d_src = mpmath.mpf(J2_src + 1) * sign_n
            rd = [j12_lists[J2_dst].index(J12) for J12 in common]
            for ii, Ji in enumerate(common):
                w6j = mpmath.mpf(str(_wigner_6j_sym_exact_dec(Ji, Ji, n, J2_dst, J2_src, dps)))
                c_val = d_src * w6j
                for b in (2, 3):
                    z_dst_val = mpmath.mpf(float(Z_map[(b + 4, J2_dst)][rd[ii], rd[ii]]))
                    tr_mp[(b, J2_src)] += c_val * z_dst_val

    pii_diag = mpmath.mpf(K) / (n + 1)
    qii_diag = mpmath.mpf(1) - 3 * pii_diag
    rhs_terms = [
        mpmath.mpf(float(y_swap)) * K,
        mpmath.mpf(float(y_a0)) / (n + 1),
        mpmath.mpf(float(y_asum)) / K,
    ]
    for J2 in J2_list:
        rhs_terms.append(tr_mp[(2, J2)] * pii_diag)
        rhs_terms.append(tr_mp[(3, J2)] * qii_diag)
    rhs_mp = mpmath.fsum(rhs_terms)

    assert rhs_mp < 0, f"mpmath dual gap rhs_mp={rhs_mp} is not negative!"
    rhs_diff = abs(float(rhs_mp) - rhs_f64)
    assert rhs_diff < 1e-12, f"mpmath vs float64 rhs mismatch: {rhs_diff:.3e}"
    return float(rhs_mp), rhs_diff


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify the 3-copy SU(2)-equivariant SDP infeasibility certificate for ((18,2,5))."
    )
    parser.add_argument(
        "--mpmath",
        action="store_true",
        help="Run additional arbitrary-precision mpmath cross-check (if mpmath is installed).",
    )
    parser.add_argument(
        "--mpmath-dps",
        type=int,
        default=50,
        help="Decimal digits of precision for --mpmath cross-check (default: 50).",
    )
    args = parser.parse_args(argv)

    t0 = time.time()
    here = Path(__file__).resolve().parent
    cert_path = here / "n18_dual_cert.json.gz"
    with gzip.open(cert_path, "rt", encoding="utf-8") as f:
        cert = json.load(f)

    n = int(cert["n"])
    K = int(cert["K"])
    d = int(cert["d"])
    assert (n, K, d) == (18, 2, 5)

    w_kl = np.array(cert["w_kl"], dtype=np.float64)
    y_rest = np.array(cert["y_rest"], dtype=np.float64)
    z_in = np.array(cert["z_in"], dtype=np.float64)

    # 1. Check dual nonnegativity on scalar cone
    min_zin = float(z_in.min())
    assert min_zin >= 0.0, f"Dual inequality multiplier < 0: {min_zin}"

    # 2. Build canonical SU(2) spin-j Clebsch-Gordan structures
    dim = n + 1
    j = n / 2.0
    Jp = np.zeros((dim, dim))
    for w in range(n):
        Jp[w + 1, w] = math.sqrt((n - w) * (w + 1))
    Jm = Jp.T
    Jz = np.diag([w - j for w in range(dim)])
    I = np.eye(dim)

    C2_12 = 2 * j * (j + 1) * np.eye(dim * dim) + 2 * np.kron(Jz, Jz) + np.kron(Jp, Jm) + np.kron(Jm, Jp)
    Jz_12 = np.kron(Jz, I) + np.kron(I, Jz)
    Jm_12 = np.kron(Jm, I) + np.kron(I, Jm)
    cg_12 = {}
    for J12 in range(n + 1):
        idx = np.where(np.abs(np.diag(Jz_12) - J12) < 1e-8)[0]
        evals, evecs = np.linalg.eigh(C2_12[np.ix_(idx, idx)])
        v = np.zeros(dim * dim)
        v[idx] = evecs[:, np.argmin(np.abs(evals - J12 * (J12 + 1)))]
        if v[n * dim + J12] < 0:
            v = -v
        cols = [v]
        cur = v
        for _ in range(2 * J12):
            cur = Jm_12 @ cur
            cur /= np.linalg.norm(cur)
            cols.append(cur)
        cg_12[J12] = np.stack(cols, axis=1)

    J2_list = list(range((3 * n) % 2, 3 * n + 1, 2))
    j12_lists, hw_vecs = {}, {}
    P12, P23, P13, P123, P132 = {}, {}, {}, {}, {}
    idx3 = np.arange(dim**3).reshape(dim, dim, dim)
    p12_i = np.transpose(idx3, (1, 0, 2)).reshape(-1)
    p23_i = np.transpose(idx3, (0, 2, 1)).reshape(-1)
    p13_i = np.transpose(idx3, (2, 1, 0)).reshape(-1)
    p123_i = np.transpose(idx3, (1, 2, 0)).reshape(-1)
    p132_i = np.transpose(idx3, (2, 0, 1)).reshape(-1)

    for J2 in J2_list:
        J = J2 / 2.0
        j12s = list(range(int(round(abs(J - j))), min(n, int(round(J + j))) + 1))
        j12_lists[J2] = j12s
        basis_J = []
        for J12 in j12s:
            k_min = max(0, J12 - int(round(J + j)))
            k_max = min(2 * J12, n + J12 - int(round(J + j)))
            coeffs = np.zeros(k_max - k_min + 1)
            coeffs[0] = 1.0
            for idx_k in range(len(coeffs) - 1):
                k = k_min + idx_k
                M12 = J12 - k
                w3 = int(round(J - M12 + j))
                coeffs[idx_k + 1] = (
                    -coeffs[idx_k]
                    * math.sqrt((n - w3) * (w3 + 1))
                    / math.sqrt((J12 + M12) * (J12 - M12 + 1))
                )
            coeffs /= np.linalg.norm(coeffs)
            vec = np.zeros(dim**3)
            for idx_k, c in enumerate(coeffs):
                k = k_min + idx_k
                w3 = int(round(J + j)) - J12 + k
                vec += c * np.kron(cg_12[J12][:, k], I[:, w3])
            basis_J.append(vec)
        V = np.stack(basis_J, axis=1)
        hw_vecs[J2] = V
        P12[J2] = V.T @ V[p12_i, :]
        P23[J2] = V.T @ V[p23_i, :]
        P13[J2] = V.T @ V[p13_i, :]
        P123[J2] = V.T @ V[p123_i, :]
        P132[J2] = V.T @ V[p132_i, :]

    # Spin tensors T^a_m and 2-copy eigenvalues omega[a, J12]
    spin_T = {}
    cur_hw = I.copy() / np.linalg.norm(I)
    for a in range(n + 1):
        if a > 0:
            cur_hw = np.linalg.matrix_power(Jp, a)
            cur_hw /= np.linalg.norm(cur_hw)
        cols = [cur_hw]
        cur = cur_hw
        for _ in range(2 * a):
            cur = Jm @ cur - cur @ Jm
            cur /= np.linalg.norm(cur)
            cols.append(cur)
        spin_T[a] = np.stack(cols, axis=0)

    omega = np.zeros((n + 1, n + 1))
    for a in range(n + 1):
        for J12 in range(n + 1):
            v_mat = cg_12[J12][:, 0].reshape(dim, dim)
            omega[a, J12] = sum(np.vdot(v_mat, T @ v_mat @ T) for T in spin_T[a])

    # 3. Verify all 224 PSD dual blocks Z_k are symmetric and strictly PD via Cholesky,
    #    with explicit IEEE-754 backward-error bounds ||Z - L L^T||_F << lambda_min(Z).
    Z_map = {}
    min_eig_all = 1e9
    max_chol_err = 0.0
    min_chol_margin = 1e30
    for item in cert["Z_blocks"]:
        blk_idx = int(item["blk"])
        J2 = int(item["J2"])
        Z = np.array(item["Z"], dtype=np.float64)
        m_J = hw_vecs[J2].shape[1]
        assert Z.shape == (m_J, m_J)
        assert np.allclose(Z, Z.T, atol=1e-13), f"Non-symmetric Z block ({blk_idx}, {J2})"
        Z = 0.5 * (Z + Z.T)
        L = np.linalg.cholesky(Z)  # Raises LinAlgError if not strictly positive definite!
        min_eig = float(np.linalg.eigvalsh(Z).min())
        min_eig_all = min(min_eig_all, min_eig)

        chol_res = float(np.linalg.norm(Z - L @ L.T, ord="fro"))
        chol_err = chol_res + _gamma(m_J + 1) * (
            float(np.linalg.norm(Z, ord="fro")) + float(np.linalg.norm(L, ord="fro")) ** 2
        )
        assert chol_err < min_eig, (
            f"Cholesky backward error {chol_err:.3e} >= min_eig {min_eig:.3e} on ({blk_idx}, {J2})"
        )
        max_chol_err = max(max_chol_err, chol_err)
        min_chol_margin = min(min_chol_margin, min_eig / max(chol_err, 1e-300))
        Z_map[(blk_idx, J2)] = Z
    assert len(Z_map) == 8 * len(J2_list)

    # 4. Pull back Ttilde3 PSD duals onto (R_PPP, R_PPQ, R_PQQ, R_QQQ) via exact Racah 6-j,
    #    simultaneously auditing every Wigner 6-j symbol against exact 50-digit Decimal arithmetic.
    Z_eff = {(b, J2): Z_map[(b, J2)].copy() for b in range(4) for J2 in J2_list}
    dZ_eff = {(b, J2): np.zeros_like(Z_map[(b, J2)]) for b in range(4) for J2 in J2_list}
    Z_eff_abs_acc = {(b, J2): np.abs(Z_map[(b, J2)]) for b in range(4) for J2 in J2_list}
    sign_n = (-1) ** n
    max_6j_err = 0.0
    for J2_dst in J2_list:
        for J2_src in J2_list:
            common = [J12 for J12 in j12_lists[J2_dst] if J12 in j12_lists[J2_src]]
            if not common:
                continue
            d_src = J2_src + 1
            m_c = len(common)
            C = np.zeros((m_c, m_c))
            C_ex = np.zeros((m_c, m_c))
            for ii, Ji in enumerate(common):
                for ll, Jl in enumerate(common):
                    w6j_f64 = wigner_6j_dbl(2 * Ji, n, J2_dst, 2 * Jl, n, J2_src)
                    w6j_ex = float(_wigner_6j_sym_exact_dec(Ji, Jl, n, J2_dst, J2_src, dps=50))
                    err_6j = abs(w6j_f64 - w6j_ex) + _U_F64 * abs(w6j_ex)
                    if err_6j > max_6j_err:
                        max_6j_err = err_6j
                    C[ii, ll] = d_src * sign_n * w6j_f64
                    C_ex[ii, ll] = d_src * sign_n * w6j_ex
            dC = np.abs(C - C_ex) + _U_F64 * np.abs(C_ex)
            rd = [j12_lists[J2_dst].index(J12) for J12 in common]
            rs = [j12_lists[J2_src].index(J12) for J12 in common]
            for b in range(4):
                Z_dst_sub = Z_map[(b + 4, J2_dst)][np.ix_(rd, rd)]
                upd = C * Z_dst_sub
                upd = 0.5 * (upd + upd.T)
                Z_eff[(b, J2_src)][np.ix_(rs, rs)] += upd

                abs_upd = np.abs(C_ex * Z_dst_sub)
                abs_upd = 0.5 * (abs_upd + abs_upd.T)
                Z_eff_abs_acc[(b, J2_src)][np.ix_(rs, rs)] += abs_upd

                d_upd = dC * np.abs(Z_dst_sub) + 2.0 * _U_F64 * np.abs(C_ex * Z_dst_sub)
                d_upd = 0.5 * (d_upd + d_upd.T)
                dZ_eff[(b, J2_src)][np.ix_(rs, rs)] += d_upd

    g_pull = _gamma(len(J2_list) + 2)
    for b in range(4):
        for J2 in J2_list:
            dZ_eff[(b, J2)] += g_pull * Z_eff_abs_acc[(b, J2)]

    # 5. Accumulate exact unreduced residual (E_R, e_r, e_A) and scalar rhs!
    E_R = {J2: np.zeros((hw_vecs[J2].shape[1], hw_vecs[J2].shape[1])) for J2 in J2_list}
    e_r = np.zeros(n + 1)
    e_A = np.zeros(n + 1)
    rhs = 0.0

    # 5a. KL triples contribution w_kl (via exact pre-contracted B^{(a,ka)} operator)
    triples = []
    W_sum = {}
    t_idx = 0
    for a in range(1, d):
        for b in range(n + 1):
            for c in range(abs(a - b), min(n, a + b) + 1):
                wt = w_kl[t_idx]
                t_idx += 1
                triples.append((a, b, c))
                C_abc = cg_int(a, b, c)
                da, db, dc = C_abc.shape
                W = (C_abc.transpose(0, 2, 1) @ spin_T[b].reshape(db, dim * dim)).reshape(da, dc, dim, dim)
                W_sum[(a, c)] = W_sum.get((a, c), 0.0) + wt * W
    assert t_idx == len(w_kl)

    B_mats = {}
    for a in range(1, d):
        for ka in range(2 * a + 1):
            B_mat = np.zeros((dim * dim, dim * dim))
            for c in range(n + 1):
                if (a, c) in W_sum:
                    Ws = W_sum[(a, c)][ka]
                    Tc = spin_T[c]
                    dc = Tc.shape[0]
                    B_mat += (Ws.reshape(dc, dim * dim).T @ Tc.reshape(dc, dim * dim)).reshape(
                        dim, dim, dim, dim
                    ).transpose(0, 3, 1, 2).reshape(dim * dim, dim * dim)
            B_mats[(a, ka)] = B_mat

    for J2 in J2_list:
        V = hw_vecs[J2]
        m_J = V.shape[1]
        V4 = V.reshape(dim, dim, dim, m_J)
        V_flat = V4.reshape(dim, dim * dim, m_J)
        O_sum = np.zeros((m_J, m_J))
        for a in range(1, d):
            for ka in range(2 * a + 1):
                TV = (spin_T[a][ka] @ V_flat.reshape(dim, dim * dim * m_J)).reshape(dim, dim * dim, m_J)
                TBV = (B_mats[(a, ka)] @ TV.transpose(1, 0, 2).reshape(dim * dim, dim * m_J)).reshape(
                    dim * dim, dim, m_J
                )
                TBV = TBV.transpose(1, 0, 2).reshape(dim**3, m_J)
                O_sum += V.T @ TBV
        M_J2 = O_sum @ (P123[J2] - P23[J2] / float(K))
        E_R[J2] += 0.5 * (M_J2 + M_J2.T) * (J2 + 1)

    # 5b. Remaining equality constraints y_rest
    pos = 0
    for J12 in range(n + 1):
        y_tr = y_rest[pos]
        y_p2 = y_rest[pos + 1]
        pos += 2
        e_r[J12] += -float(K) * y_tr - y_p2
        for J2 in J2_list:
            if J12 in j12_lists[J2]:
                idx = j12_lists[J2].index(J12)
                E_R[J2][idx, idx] += (J2 + 1) * y_tr
                diag_F12 = np.array([(-1) ** (n - jr) for jr in j12_lists[J2]], dtype=float)
                e_vec = np.zeros(len(j12_lists[J2]))
                e_vec[idx] = 1.0
                M_op = P23[J2] @ np.diag(e_vec) @ P23[J2].T * diag_F12[None, :]
                E_R[J2] += y_p2 * 0.5 * (M_op + M_op.T) * (J2 + 1)

    for a in range(n + 1):
        y_om = y_rest[pos]
        pos += 1
        e_r += y_om * omega[a, :]
        e_A[a] += -(K**2) * y_om

    signs_J12 = np.array([(-1) ** (n - J12) for J12 in range(n + 1)], dtype=float)
    y_swap = y_rest[pos]
    y_a0 = y_rest[pos + 1]
    y_asum = y_rest[pos + 2]
    pos += 3
    e_r += y_swap * signs_J12
    rhs += y_swap * float(K)
    e_A[0] += y_a0
    rhs += y_a0 * (1.0 / (n + 1))
    e_A += y_asum
    rhs += y_asum * (1.0 / K)

    for b in range(1, d):
        y_b = y_rest[pos]
        pos += 1
        e_r += y_b * (omega[b, :] * signs_J12) / float(K)
        e_A[b] -= y_b
    assert pos == len(y_rest)

    # 5c. Inequality multipliers z_in >= 0 (b_in = 0)
    pos_in = 0
    for b in range(d, n + 1):
        z_b = z_in[pos_in]
        pos_in += 1
        e_r -= z_b * (omega[b, :] * signs_J12) / float(K)
        e_A[b] += z_b
    for idx_r in range(n + 1):
        e_r[idx_r] -= z_in[pos_in]
        pos_in += 1
    for idx_a in range(n + 1):
        e_A[idx_a] -= z_in[pos_in]
        pos_in += 1
    assert pos_in == len(z_in)

    # 5d. PSD dual blocks Z_eff and propagated backward-error bounds
    delta_rhs_6j = 0.0
    rhs_abs_sum = abs(y_swap * float(K)) + abs(y_a0 / (n + 1)) + abs(y_asum / K)
    delta_ER_sq = 0.0
    delta_er_vec = np.zeros(n + 1)
    for J2 in J2_list:
        m_J = hw_vecs[J2].shape[1]
        PII = (float(K) / (n + 1)) * np.eye(m_J)
        QII = np.eye(m_J) - 3.0 * PII
        Z0, Z1, Z2, Z3 = Z_eff[(0, J2)], Z_eff[(1, J2)], Z_eff[(2, J2)], Z_eff[(3, J2)]
        rhs += float(np.sum(Z2 * PII) + np.sum(Z3 * QII))
        rhs_abs_sum += float(np.sum(np.abs(Z2 * PII)) + np.sum(np.abs(Z3 * QII)))
        delta_rhs_6j += float(
            np.sum(dZ_eff[(2, J2)] * np.abs(PII)) + np.sum(dZ_eff[(3, J2)] * np.abs(QII))
        )
        E_R[J2] -= Z0 - Z1 + Z2 - Z3

        dE_J = sum(float(np.linalg.norm(dZ_eff[(b, J2)], ord="fro")) for b in range(4))
        delta_ER_sq += dE_J**2

        Z2_pip = P23[J2].T @ Z2 @ P23[J2]
        Z3_pip = P23[J2].T @ Z3 @ P23[J2]
        Z3_ipp = P13[J2].T @ Z3 @ P13[J2]
        dZ1_f = float(np.linalg.norm(dZ_eff[(1, J2)], ord="fro"))
        dZ2_f = float(np.linalg.norm(dZ_eff[(2, J2)], ord="fro"))
        dZ3_f = float(np.linalg.norm(dZ_eff[(3, J2)], ord="fro"))
        for idx_r, J12 in enumerate(j12_lists[J2]):
            w_inv = 1.0 / (2 * J12 + 1)
            e_r[J12] -= w_inv * (
                Z1[idx_r, idx_r]
                - (Z2[idx_r, idx_r] + Z2_pip[idx_r, idx_r])
                + (Z3[idx_r, idx_r] + Z3_pip[idx_r, idx_r] + Z3_ipp[idx_r, idx_r])
            )
            delta_er_vec[J12] += w_inv * (dZ1_f + 2.0 * dZ2_f + 3.0 * dZ3_f)

    # 6. Project E_R[J2] onto canonical S_3-invariant Lambda^3-free subspace (NO SVD!)
    res_sq = float(np.sum(e_r**2) + np.sum(e_A**2))
    for J2 in J2_list:
        m_J = hw_vecs[J2].shape[1]
        I_J = np.eye(m_J)
        S3 = [I_J, P12[J2], P23[J2], P13[J2], P123[J2], P132[J2]]
        Pi_asym3 = (I_J - P12[J2] - P23[J2] - P13[J2] + P123[J2] + P132[J2]) / 6.0
        Pi_keep = I_J - Pi_asym3
        E_sym = 0.5 * (E_R[J2] + E_R[J2].T)
        E_keep = Pi_keep @ E_sym @ Pi_keep
        E_proj = sum(g @ E_keep @ g.T for g in S3) / 6.0
        res_sq += float(np.sum(E_proj**2))

    # 7. Rigorous IEEE-754 floating-point perturbation bound
    n_rhs_terms = 3 + 2 * sum(hw_vecs[J2].shape[1] for J2 in J2_list)
    delta_rhs_total = delta_rhs_6j + _gamma(n_rhs_terms) * rhs_abs_sum

    delta_res_6j = math.sqrt(delta_ER_sq + float(np.sum(delta_er_vec**2)))
    dual_l1_scale = (
        float(np.sum(np.abs(w_kl)))
        + float(np.sum(np.abs(y_rest)))
        + float(np.sum(np.abs(z_in)))
        + sum(float(np.linalg.norm(Z, ord="fro")) for Z in Z_map.values())
    )
    # Conservative Higham contraction rounding bound (dim^2 = 361 ops per matrix contraction)
    delta_res_fp = _gamma(dim * dim) * dual_l1_scale
    delta_res_total = delta_res_6j + delta_res_fp

    res_norm = math.sqrt(res_sq)
    max_physical_error = 9.0 * res_norm  # ||x||_2 <= sqrt(64 + 16 + 0.25) = sqrt(80.25) < 9
    safety_factor = (-rhs) / max_physical_error

    total_certified_error = 9.0 * (res_norm + delta_res_total) + delta_rhs_total
    certified_safety_factor = (-rhs) / total_certified_error

    assert rhs < 0.0, f"Dual gap rhs={rhs} is not negative!"
    assert max_physical_error < -rhs, f"Error bound {max_physical_error} exceeds gap {-rhs}!"
    assert total_certified_error < -rhs, (
        f"IEEE-754 certified error bound {total_certified_error} exceeds gap {-rhs}!"
    )

    print(f"PASS [n=18, K=2, d=5 3-copy SU(2) SDP dual certificate] in {time.time() - t0:.2f}s (pure CPU):")
    print(f"  Cones verified: min(z_in)={min_zin:.3e} >= 0 | 224/224 PSD Z_k Cholesky PD (min_eig={min_eig_all:.3e})")
    print(f"  Dual gap (rhs): {rhs:.12e} < 0")
    print(f"  Unreduced stationarity ||res||_2 = {res_norm:.3e} => max err for ||x||_2<=9 is {max_physical_error:.3e}")
    print(f"  Nominal safety margin (-rhs / max_err): {safety_factor:,.1f}x")
    print(
        f"  IEEE-754 backward-error audit: max_chol_err={max_chol_err:.3e} "
        f"(min_eig/chol_err={min_chol_margin:,.1f}x), max_6j_err={max_6j_err:.3e}"
    )
    print(
        f"  FP perturbation bounds: delta_rhs={delta_rhs_total:.3e}, "
        f"delta_res={delta_res_total:.3e} => certified margin={certified_safety_factor:,.1f}x"
    )

    if args.mpmath:
        try:
            import mpmath  # noqa: F401
        except ImportError:
            print("FAIL: --mpmath requested but mpmath is not installed.", file=sys.stderr)
            return 1
        t_mp = time.time()
        y_swap_val = float(y_rest[2 * (n + 1) + (n + 1)])
        y_a0_val = float(y_rest[2 * (n + 1) + (n + 1) + 1])
        y_asum_val = float(y_rest[2 * (n + 1) + (n + 1) + 2])
        rhs_mp, rhs_diff = _run_mpmath_crosscheck(
            n=n,
            K=K,
            J2_list=J2_list,
            j12_lists=j12_lists,
            Z_map=Z_map,
            y_swap=y_swap_val,
            y_a0=y_a0_val,
            y_asum=y_asum_val,
            rhs_f64=rhs,
            dps=args.mpmath_dps,
        )
        print(
            f"  PASS [--mpmath dps={args.mpmath_dps}] in {time.time() - t_mp:.2f}s: "
            f"224/224 mpmath.cholesky PD, rhs_mp={rhs_mp:.12e}, |rhs_mp - rhs_f64|={rhs_diff:.3e}"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
