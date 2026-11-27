#!/usr/bin/env python3
"""Independent CPU verifier for the explicit ((19, 2, 5)) permutation-invariant qubit code."""
import json
import math
from pathlib import Path
import numpy as np


def verify_n19_witness() -> int:
    here = Path(__file__).resolve().parent
    data = json.loads((here / "n19_witness.json").read_text(encoding="utf-8"))
    n, K, d = int(data["n"]), int(data["K"]), int(data["d"])
    assert (n, K, d) == (19, 2, 5)

    Q = np.array(data["Q_real"], dtype=np.complex128) + 1j * np.array(data["Q_imag"], dtype=np.complex128)
    dim = n + 1
    assert Q.shape == (dim, K)

    ortho_err = float(np.max(np.abs(Q.conj().T @ Q - np.eye(K))))
    assert ortho_err < 1e-13, f"Codeword basis not orthonormal: {ortho_err}"

    # Build spin-j spherical tensor operators T^a_m on Sym^n(C^2) for 1 <= a <= d-1
    # These form an orthonormal basis for the restriction of all Pauli errors of weight 1 <= wt <= 4.
    Jp = np.zeros((dim, dim))
    for w in range(n):
        Jp[w + 1, w] = math.sqrt((n - w) * (w + 1))
    Jm = Jp.T
    I2 = np.eye(K, dtype=np.complex128)

    max_kl_err = 0.0
    n_ops = 0
    for a in range(1, d):
        cur_hw = np.linalg.matrix_power(Jp, a)
        cur_hw /= np.linalg.norm(cur_hw)
        ops_a = [cur_hw]
        cur = cur_hw
        for _ in range(2 * a):
            cur = Jm @ cur - cur @ Jm
            cur /= np.linalg.norm(cur)
            ops_a.append(cur)
        for T in ops_a:
            n_ops += 1
            M = Q.conj().T @ T.astype(np.complex128) @ Q
            c_e = np.trace(M) / float(K)
            err = float(np.linalg.norm(M - c_e * I2))
            max_kl_err = max(max_kl_err, err)

    assert max_kl_err < 1e-11, f"((19,2,5)) Knill-Laflamme error too large: {max_kl_err}"
    print(f"PASS [((19,2,5)) PI code witness]: ortho_err={ortho_err:.3e}, {n_ops} SU(2) spin-tensor KL conditions (a=1..4) max_err={max_kl_err:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(verify_n19_witness())
