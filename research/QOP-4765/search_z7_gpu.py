#!/usr/bin/env python3
"""GPU search across all 13 Z_7-inequivalent cyclic eigenspace sectors of ((7,3,3))_2."""
import itertools
import numpy as np
import torch


def main():
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    perm = np.array([((x << 1) & 127) | (x >> 6) for x in range(128)], dtype=int)
    S_mat = np.eye(128)[perm]
    omega = np.exp(2j * np.pi / 7.0)
    S_pow = [np.eye(128)]
    for _ in range(1, 7):
        S_pow.append(S_pow[-1] @ S_mat)
    H_basis = {}
    for k in range(7):
        Pk = sum((omega ** (-k * r)) * S_pow[r] for r in range(7)) / 7.0
        evals, evecs = np.linalg.eigh(Pk)
        H_basis[k] = evecs[:, evals > 0.5]

    I2 = np.eye(2, dtype=np.complex64)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex64)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex64)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex64)
    P1 = [X2, Y2, Z2]
    mats = []
    for w in (1, 2):
        for sites in itertools.combinations(range(7), w):
            for ps in itertools.product(range(3), repeat=w):
                op = np.array([[1.0]], dtype=np.complex64)
                for q in range(7):
                    op = np.kron(op, P1[ps[sites.index(q)]] if q in sites else I2)
                mats.append(op)
    ops = torch.tensor(np.stack(mats), dtype=torch.complex64, device=device)
    I3 = torch.eye(3, dtype=torch.complex64, device=device)

    triples = [
        (0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 2), (0, 1, 3), (0, 1, 6),
        (1, 1, 1), (1, 1, 2), (1, 1, 6), (1, 2, 3), (1, 2, 4), (1, 2, 5), (1, 2, 6),
    ]
    B = 64
    for k1, k2, k3 in triples:
        U_list = [torch.tensor(H_basis[k], dtype=torch.complex64, device=device) for k in (k1, k2, k3)]
        c1 = torch.randn(B, H_basis[k1].shape[1], dtype=torch.complex64, device=device, requires_grad=True)
        c2 = torch.randn(B, H_basis[k2].shape[1], dtype=torch.complex64, device=device, requires_grad=True)
        c3 = torch.randn(B, H_basis[k3].shape[1], dtype=torch.complex64, device=device, requires_grad=True)
        opt = torch.optim.Adam([c1, c2, c3], lr=0.05)
        for step in range(800):
            opt.zero_grad()
            Z = torch.stack([c1 @ U_list[0].T, c2 @ U_list[1].T, c3 @ U_list[2].T], dim=-1)
            Q, _ = torch.linalg.qr(Z)
            OQ = torch.einsum("mij,bjk->bmik", ops, Q)
            M = torch.einsum("bji,bmjk->bmik", Q.conj(), OQ)
            tr = torch.diagonal(M, dim1=-2, dim2=-1).mean(dim=-1, keepdim=True)
            loss = ((M - tr.unsqueeze(-1) * I3).abs() ** 2).sum(dim=(1, 2, 3))
            loss.sum().backward()
            opt.step()
            if step == 400:
                for pg in opt.param_groups:
                    pg["lr"] = 0.01
        print(f"Z7 sector ({k1},{k2},{k3}): min_loss = {loss.min().item():.6e}", flush=True)


if __name__ == "__main__":
    main()
