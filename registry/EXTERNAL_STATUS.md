# External status review

Reviewed `2026-11-28` (Asia/Taipei). Literature screening across upstream problem banks (`frontier-science-open-problems`, `quantum-open-problems`, `open-physics-problems`, `open-problems-pde-physics`, `formal-conjectures/OpenQuantumProblems`) to avoid redundant claims on externally settled cases and verify the exact open frontier of each tracked problem.

## Externally settled or superseded targets (excluded from "open" claims)

| Upstream ID | Problem | External resolution summary | Evidence |
| --- | --- | --- | --- |
| `OQP-35 / ame_11_3_open` | Existence of `AME(11, 3)` | Exists (settled; upstream `35.lean` tag still `research open`) | Shi–Zhang–Zhao–Li / QIQCOP literature |
| `QG-01` (mystery rays 110, 145, 168) | $N=6$ holographic entropy cone mystery rays | Independent integer-weighted graph realizations published on Zenodo (`2026-08-20`); general $N=6$ facet enumeration remains open | [arXiv:2601.19979](https://arxiv.org/abs/2601.19979) · Zenodo (Aug 2026) |
| `CH-08` | DeLaViña–Waller Wiener index conjecture | Preprint claiming full resolution posted mid-2026 (`Pandey & Ravi`) | [arXiv / 2026 preprint] |
| `op_ddfbbe7ca0ead0c8` | Non-additive `((6,2,3))_2` code with transversal $T$ | Proof candidate excluding $n=6$ posted (`GitHub #yuxuanzhang1995`, QIQCOP) | QIQCOP tracker |
| `op_5a17b19b8adeb191` | Smallest qubit count for non-semi-Clifford $\mathcal{C}_3(n)$ gate | Proof candidate claiming $n_{\min} = 7$ posted (`GitHub`, QIQCOP) | QIQCOP tracker |
| `op_458e9e86ccbddccb` | Weight-four generators for `[[11, 3, 3]]` stabilizer code | Candidate exclusion reported (`QIQCOP Issue #110 / PR #111`, Sep 2026) | [Issue #110](https://github.com/Naixu-Guo/quantum-open-problems/issues/110) |

## Verified-open targets tracked in this repository

| Local ID | Upstream Ref | Exact open gap at intake |
| --- | --- | --- |
| `QOP-A727` | `quantum-open-problems` (`op_a72722e455d85d55`) | **Closed in this project (`2026-11-28`)**: proved $n_{\min}^{\mathrm{PI}}(2) = 19$ (`1 <= n <= 4` trace sum, `5 <= n <= 17` Farkas LP, `n = 18` 3-copy $\mathrm{SU}(2)$ SDP dual, `n = 19` witness) |
| `QOP-2FBA` | `quantum-open-problems` (`op_2fba72464e1b4de4`) | Whether $n_{\min}^{\mathrm{PI}}(t) = 3t^2+3t+1$ holds for every $t \ge 1$ ($t=1, 2$ closed at $7, 19$; $t \ge 3$ open, exact LP lower bounds $32, 51, 74$ for $t=3,4,5$) |
| `QOP-4765` | `quantum-open-problems` (`op_4765bc6f2ac91d46`) | Determine $K_{\max}(7,3) \in \{2, 3\}$ (existence of non-CWS `((7,3,3))_2` qubit code) |
| `QOP-5EA7` | `quantum-open-problems` (`op_5ea7cb9abb281829`) | Determine $K_{\max}(7,2) \in \{24, 25, 26\}$ (existence of non-CWS `((7,25,2))_2` qubit code) |
| `Q-04-AME84` | `frontier-science` `Q-04` / `OQP #35` / `op_b08ad9d4371ed0cb` | Existence of non-stabilizer `AME(8, 4)` state (equivalently `((7,4,4))_4` MDS code) |
| `QOP-F60B` | `quantum-open-problems` (`op_f60b9a99d7945e3b`) | Existence of real `AME(4, 6)` state (orthogonal 2-unitary matrix of order 36) |
