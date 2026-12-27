# An Explicit Uniform Degree Bound for Post-Critically Finite Cyclotomic Cubics

[Paper (PDF)](main.pdf)

Yitzchak Shmalo

The edition of 22 December 2026 is at https://doi.org/10.5281/zenodo.25544713, with its source on the branch
[`editions/2026-12-22`](https://github.com/yspennstate/effective-degree-bound-cyclotomic-pcf-cubics/tree/editions/2026-12-22).
This branch holds the first edition.

Ingram and Mello proved that for every degree d ≥ 2 and every number field K, there are only finitely many monic
centered post-critically finite (PCF) polynomials of degree d with coefficients in the cyclotomic closure K^cyc, by
contradiction in a way that does not appear to give effective bounds. We establish a completely explicit uniform upper
bound on the field degree [Q(a,b):Q] for every monic centered PCF cubic z^3 + az + b with a, b in Q^cyc, namely
[Q(a,b):Q] ≤ r! A_r^r ((A_r+1)^r + L)! for explicit integer constants B, M, L, r, A_r. The proof combines a
self-contained effective version of Loxton's short cyclotomic sum theorem, archimedean and dyadic integrality bounds
for critical orbit observables, an ultrametric boundary-contraction bound producing a bounded prime-period critical
specialization in any nonconstant Laurent family, Laurent sparsity via Vandermonde derivatives, and iterative
character-lattice reduction via Mann's vanishing-sum theorem.

## Files

- `main.pdf`: the paper (15 pages), ending with a linked table of notation.
- `main.tex`, `glyphtounicode.tex`: LaTeX source.
- `main.notation.json`: the notation table in machine-readable form.
- `code/verify_pcf_cubics.py`: checks the finite identities and examples used in the paper (Python 3, standard library
  only, under a second).
- `code/verify_output.txt`: its output.
- `SHA256SUMS`: checksums of the files above.

## Reproduction

    python code/verify_pcf_cubics.py

The last line of the output begins with `ALL_VERIFICATIONS_PASS`, followed by the running time.
