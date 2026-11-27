# Physics Open-to-Closed

AI-assisted research on genuinely open problems in theoretical and computational physics, quantum information, and mathematical physics, aiming to move each from open to closed by rigorous proof, explicit construction, or exact computational certificate.

Modeled on [`math-open-to-closed`](https://github.com/davidlueng986-alt/math-open-to-closed) and sourcing open targets from our curated problem banks ([`frontier-science-open-problems`](https://github.com/davidlueng986-alt/frontier-science-open-problems), [`quantum-open-problems`](https://github.com/davidlueng986-alt/quantum-open-problems), [`open-physics-problems`](https://github.com/davidlueng986-alt/open-physics-problems), [`open-problems-pde-physics`](https://github.com/davidlueng986-alt/open-problems-pde-physics), and [`formal-conjectures`](https://github.com/davidlueng986-alt/formal-conjectures)).

- [`START_HERE.md`](START_HERE.md): how this repository works, where things go, how to update the registry
- [`AGENTS.md`](AGENTS.md): the research philosophy every session follows
- [`docs/CLOSURE_DAG_PHILOSOPHY.md`](docs/CLOSURE_DAG_PHILOSOPHY.md): closure-first DAG blueprint philosophy
- [`registry/PROBLEM_INDEX.md`](registry/PROBLEM_INDEX.md): all tracked physics problems and their current status
- [`registry/EXTERNAL_STATUS.md`](registry/EXTERNAL_STATUS.md): evidence and exact scope of external literature checks

## Current highlights

- **[`QOP-A727`](registry/problems/QOP-A727.yaml) (`op_a72722e455d85d55`) — Closed ($n_{\min}^{\mathrm{PI}}(2) = 19$):** Proved across all complex subspaces of $\operatorname{Sym}^n(\mathbb{C}^2)$ and both parities via trace-sum exclusion ($n \le 4$), 13 exact `Fraction` Farkas certificates ($5 \le n \le 17$), a strictly interior 3-copy $\mathrm{SU}(2)$-equivariant SDP dual certificate ($n = 18$, all 224 PSD blocks Cholesky PD, 163,734.8x safety margin), and verified `((19,2,5))` witness (`research/QOP-A727/`).
- **[`QOP-2FBA`](registry/problems/QOP-2FBA.yaml) (`op_2fba72464e1b4de4`) — Open ($t \ge 3$):** 147 exact `Fraction` Farkas certificates across $t=1..5$ closing $t=1,2$ at $7,19$ and certifying $n_{\min}^{\mathrm{PI}}(3) \ge 32$, $n_{\min}^{\mathrm{PI}}(4) \ge 51$, $n_{\min}^{\mathrm{PI}}(5) \ge 74$.
- **Additional active tracks:** Exact rational Rains shadow LP bounds & explicit non-additive `((7,24,2))_2` CWS / `((7,2,3))_2` Steane checks + exhaustive 13-sector $\mathbb{Z}_7$ GPU search (`QOP-4765`, `QOP-5EA7`), corrected 16-qubit split-pair MacWilliams LP (`Q-04-AME84`), and real orthogonal 2-unitary $O(36)$ / $\operatorname{AME}(4,4)$ checks (`QOP-F60B`).

## Verification

```bash
python scripts/build_registry.py --check
for f in research/*/verify_*.py; do python "$f"; done
```
