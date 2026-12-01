# Finite-task empirical Bayes recalibration with an explicit stability bound

Research note v0.1 — 2026-12-01. Jingkun Zhang (Independent Researcher, ORCID 0009-0002-5055-2527).

We establish a finite-task empirical-Bayes risk bound for monotone recalibration under the random-effects model of Li and Yang (2026), addressing their Section 6.2 open problem 2. For m independent tasks and fixed n labels per task, an explicit minimum-distance estimator achieves oracle risk plus 2^{-n} plus O_n(m^{-1/(n+2)}), uniformly over monotone priors and arbitrary common design laws, including atomic laws. For known finite design support the remainder is O_{n,K}(m^{-1/2}). The proof uses total-variation stability without lower bounds on fitted pattern probabilities. These are upper bounds, not claims of optimal rates.

Primary problem: X. Li and C. Yang, *Recalibrating Many Questions with Few Labels: Minimax Rates and Identification Limits*, [arXiv:2610.18488](https://arxiv.org/abs/2610.18488), Section 6.2, problem 2. The source's diagonal domination and exact-law result are credited. The contribution is quantitative inexact-law stability and an explicit finite-m construction.

- main.pdf: research note; main.tex: source.
- verify.py: reproducible finite checks (Python 3, NumPy, SciPy). Run `python verify.py`.
- CHECKS.txt: check results and limitations; PRIOR_ART.md: novelty boundary.
- SHA256SUMS: hashes of the release payload (excluding itself and the ZIP).

The analytical proof, not the finite checks, establishes the stated bound. No claim of an optimal rate, real-world forecast validation, global priority, or external peer review. ChatGPT assisted with research, proof development, verification and manuscript preparation. AI systems are not scholarly authors. Original text CC BY 4.0; original code MIT; rights only to the extent held.
