# Start here

This repository is the home of **Physics Open-to-Closed**: the research philosophy, the physics problem registry, closure DAG blueprints, exact certificates, and reproducible verification code.

## Read in this order

1. `AGENTS.md` — the research philosophy. It rarely changes.
2. [`docs/CLOSURE_DAG_PHILOSOPHY.md`](docs/CLOSURE_DAG_PHILOSOPHY.md) — closure-first blueprint design, claimable research, and at-a-glance progress. DAGs serve the original physical/mathematical question, never the reverse.
3. [`registry/PROBLEM_INDEX.md`](registry/PROBLEM_INDEX.md) — every registered problem, its status, and where its current state lives.
4. Your problem's file in `registry/problems/`, and the links in it (including `research/<PROBLEM-ID>/closure-dag/README.md`, where one exists).

There is **no global default solver target**. An unassigned session chooses an available closure-critical task from the curated physics portfolio (`frontier-science-open-problems`, `quantum-open-problems`, `open-physics-problems`, `open-problems-pde-physics`, `formal-conjectures/OpenQuantumProblems`), after checking the exact original scope, external literature status, and current claims. The YAML registry is authoritative; `registry/problem_registry.json` and `registry/PROBLEM_INDEX.md` are generated views.

## Keeping the registry true

- There is one YAML file per problem in `registry/problems/<ID>.yaml`. When your work changes what is known about a problem — its status, a proved bound, an exact certificate, a new obstruction, or its external status — update that file before you finish, with links to the evidence.
- Then run `python scripts/build_registry.py` (needs `pyyaml`) and commit the YAML file together with the regenerated `registry/problem_registry.json` and `registry/PROBLEM_INDEX.md`. Never edit the generated files by hand. `python scripts/build_registry.py --check` tells you whether they are current.
- Field meanings are in `registry/SCHEMA.md`.

## Where things go

- New code, certificates, proofs, and notes: `research/<PROBLEM-ID>/`.
- Every closure or quantitative claim must come with deterministic verification scripts (`verify_*.py`) that re-check certificates, bounds, or constructions independently from scratch without heuristic optimizers at check time.
