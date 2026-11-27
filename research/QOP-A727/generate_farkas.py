#!/usr/bin/env python3
"""Generate exact rational Farkas infeasibility certificates for Kubischta-Teixeira
intrinsic SU(2) MacWilliams linear programs across (t, n).
"""
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

from verify_farkas import racah_macwilliams_exact, verify_certificate


def generate_certificate(n: int, K: int, d: int) -> dict | None:
    M_ex = racah_macwilliams_exact(n)
    M = np.array([[float(M_ex[b][a]) for a in range(n + 1)] for b in range(n + 1)])
    m_eq = d - 1
    m_ub = max(0, n + 1 - d)
    n_vars = 2 + m_eq + m_ub + 1
    c = np.zeros(n_vars)
    c[-1] = -1.0  # maximize dual slack eps

    A_ub, b_ub = [], []
    r_rhs = np.zeros(n_vars)
    r_rhs[0] = 1.0 / (n + 1)
    r_rhs[1] = 1.0 / K
    A_ub.append(r_rhs)
    b_ub.append(-1.0)

    for a in range(n + 1):
        row = np.zeros(n_vars)
        if a == 0:
            row[0] = -1.0
        row[1] = -1.0
        for idx_b, b in enumerate(range(1, min(d, n + 1))):
            row[2 + idx_b] = -(K * M[b, a] - (1.0 if b == a else 0.0))
        for idx_b, b in enumerate(range(d, n + 1)):
            row[2 + m_eq + idx_b] = -(-K * M[b, a] + (1.0 if b == a else 0.0))
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)

    bounds = [(None, None)] * (2 + m_eq) + [(0, None)] * m_ub + [(0, 10.0)]
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    if not res.success or res.x[-1] <= 1e-12:
        return None

    x = res.x
    alpha_f = Fraction(float(x[0])).limit_denominator(10**6)
    beta_f = Fraction(float(x[1])).limit_denominator(10**6)
    gamma_f = [Fraction(float(v)).limit_denominator(10**6) for v in x[2 : 2 + m_eq]]
    mu_f = [max(Fraction(0), Fraction(float(v)).limit_denominator(10**6)) for v in x[2 + m_eq : 2 + m_eq + m_ub]]

    def eval_lhs(a: int) -> Fraction:
        val = (alpha_f if a == 0 else Fraction(0)) + beta_f
        for idx_b, b in enumerate(range(1, min(d, n + 1))):
            val += gamma_f[idx_b] * (K * M_ex[b][a] - (1 if b == a else 0))
        for idx_b, b in enumerate(range(d, n + 1)):
            val += mu_f[idx_b] * (-K * M_ex[b][a] + (1 if b == a else 0))
        return val

    min_rest = min(eval_lhs(a) for a in range(1, n + 1))
    if min_rest < 0:
        beta_f -= min_rest
    lhs0 = eval_lhs(0)
    if lhs0 < 0:
        alpha_f -= lhs0

    cert = {
        "n": n,
        "K": K,
        "d": d,
        "alpha": str(alpha_f),
        "beta": str(beta_f),
        "gamma": [str(v) for v in gamma_f],
        "mu": [str(v) for v in mu_f],
        "rhs": str(alpha_f / (n + 1) + beta_f / K),
    }
    ok, msg = verify_certificate(cert)
    if not ok:
        raise RuntimeError(f"Certificate verification failed: {msg}")
    return cert


def main() -> None:
    here = Path(__file__).resolve().parent
    # t=2 (QOP-A727) exact certificates
    t2_certs = []
    for n in range(5, 19):
        cert = generate_certificate(n, 2, 5)
        if cert is None:
            print(f"t=2: LP first feasible at n={n}")
            break
        t2_certs.append(cert)
    (here / "farkas_t2_n5_to_17.json").write_text(
        json.dumps({"problem": "QOP-A727", "t": 2, "K": 2, "d": 5, "certificates": t2_certs}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote {len(t2_certs)} t=2 certificates.")

    # Multi-t (QOP-2FBA) summary & certificates for t=1..5
    qop2fba_dir = here.parent / "QOP-2FBA"
    qop2fba_dir.mkdir(parents=True, exist_ok=True)
    all_certs = []
    summary = []
    for t in range(1, 6):
        d = 2 * t + 1
        ruled = []
        for n in range(d, 3 * t * t + 3 * t + 1):
            cert = generate_certificate(n, 2, d)
            if cert is None:
                summary.append({"t": t, "d": d, "lp_lower_bound": n, "conjectured": 3 * t * t + 3 * t + 1})
                break
            all_certs.append(cert)
            ruled.append(n)
        print(f"t={t} (d={d}): ruled out n={d}..{ruled[-1]}, LP lower bound = {ruled[-1]+1} (conj {3*t*t+3*t+1})")

    (qop2fba_dir / "farkas_t1_to_t5.json").write_text(
        json.dumps({"problem": "QOP-2FBA", "summary": summary, "certificates": all_certs}, indent=2) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
