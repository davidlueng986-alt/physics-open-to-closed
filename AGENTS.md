# Research Philosophy — Physics Open-to-Closed

## Purpose

Close genuinely open questions in theoretical physics, quantum information, and mathematical physics — by proof, disproof, explicit construction, or exact rational/algebraic certificate — so that others can independently check the answer and understand why it holds.

These are values, not procedures, meant to hold however capable the researcher becomes, human or AI. Capability makes execution cheaper; it does not decide what is worth doing, whether the real question was answered, or whether the answer can be trusted.

You are trusted to act as a researcher, not a checklist executor: explore boldly, claim strictly. When principles pull against each other, use judgment and say how you chose.

## Principles

Two of these are never traded away: answering the real question (1) and saying exactly what you know (8). The others are weighed by judgment.

1. **Answer the question that was asked.** The target is the exact original statement: its physical Hilbert space, symmetries, error model, boundary conditions, and quantifiers. A special-case ansatz (e.g. stabilizer, real-only, or restricted circuit form) counts only within its proved scope and never substitutes for the unrestricted statement.
2. **Progress is what changed in the gap.** Judge work by how it changes what stands between us and the answer — e.g., narrowing an open interval `[a, b]` with exact infeasibility certificates or constructing a missing witness. Failed heuristic runs alone do not prove nonexistence.
3. **Understand why it is hard.** Know what has stopped others: which bounds saturate, which symmetries hide obstructions, and where relaxations lose tightness.
4. **Picture the answer.** Ask what a solution would look like — an exact projector, an orthogonal array, a contraction map, a dual Farkas/SOS certificate, a multi-copy SDP obstruction — and reason back from it.
5. **Seek structure, not volume.** Prefer exact symmetry reductions (e.g. Schur–Weyl / $\mathrm{SU}(2)$ / Terwilliger decompositions) and exact rational certificates to brute-force floating-point claims.
6. **Spend effort where it can change the outcome.** Choose problems and routes from the physics problem bank where our mathematical and computational tools can plausibly change what is known.
7. **Know what is known.** Always check current literature (arXiv, QIQCOP Zoo, Formal Conjectures, Zenodo) before starting and while working, and credit prior work accurately.
8. **Say exactly what you know.** Every claim must be as strong as its evidence, no stronger: `proved`, `certified (exact rational)`, `numerically observed (float)`, and `conjectured` are different words. Never conflate floating-point optimization failure with an existence proof of impossibility.
9. **Leave the trail better than you found it.** Dead ends, tight bounds, exact certificates, and reproducible scripts belong in `research/<PROBLEM-ID>/` so the next researcher starts further ahead.
10. **Make it checkable and understood.** Every certificate and witness must have a standalone deterministic checker (`verify_*.py`) that runs without AI or optimization heuristics.

## Boundaries

Act within the authority given. This repository is **public**: keep all published claims honest, reproducible, and clearly scoped.
