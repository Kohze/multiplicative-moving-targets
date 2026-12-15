# Multiplicative approximation with moving targets and arbitrary error functions

Robin Gounder and Samuel Schmidt · 15 December 2026

[Paper](Gounder-Schmidt-Multiplicative-Moving-Targets.pdf) · [LaTeX source](multiplicative.tex) · [Version 1.0.0](https://github.com/Kohze/multiplicative-moving-targets/releases/tag/v1.0.0)

For each coefficient vector, prescribe a centre and bound the product of the distances to the nearest admissible numerators. The centres, error allowances and ordering are deterministic. They can otherwise vary arbitrarily. Each successful vector counts once.

* **Theorem 1** gives the zero-one criterion for two or more forms, including the reduced and unrestricted cases. It gives the almost sure asymptotic for three or more forms. For two forms the ratio of count to expectation tends to one in mean and has almost sure lower limit one. The general almost sure upper bound in this case remains open here.
* **Theorem 2** controls counts in decreasing regions with just two narrow coordinates. Lemma 4 gives a uniform covariance estimate for higher factorial moments and an example attaining its exponent.
* **Corollary 9** narrows the possible exceptional range for the two-form asymptotic. **Theorem 10** treats nonincreasing volumes in one variable, including a two-form application in Corollary 11.

The background and precise distinctions from earlier results are in Section 1. Two inputs used for the thin intersections and the natural-order theorem are available in the versioned preprints on [systems of forms](https://github.com/Kohze/moving-target-duffin-schaeffer/releases/tag/v1.0.0) and [one variable](https://github.com/Kohze/khintchine-moving-target/releases/tag/v1.0.0).

## Checks

Use Python 3.10 or later, standard library only, with assertions enabled.

```text
python -B verify_files.py
python -B verify.py
```

[Expected output](checks.txt) · [SHA-256 manifest](SHA256SUMS)

The program integrates on the unit interval using rational endpoints and independently sums displacement classes and local lifts. It compares all nine mixed factorial moments of orders one through three in each test. It also integrates joint counts over every pair of decreasing staircases on a four-by-four grid for four choices of the two dilations. These finite checks test identities and inequalities. The proof of the limiting assertions is in the paper.

Run XeLaTeX twice on `multiplicative.tex` with Times New Roman and newtxmath installed. PDF hashes can vary across builds.

This is a research preprint. The paper describes the use of AI. It has not undergone independent peer review.
