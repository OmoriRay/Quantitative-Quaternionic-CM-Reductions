# Quantitative Prescribed CM Reductions for Quaternionic Abelian Surfaces

Local draft, version 1.0.0, December 29, 2026.

**Sole responsible author** omoriray

Theorem A counts rational primes and places where a prescribed imaginary
quadratic field acts on the geometric reduction of a quaternionic abelian
surface and commutes with its quaternionic action. Theorem B gives local
separation and batch estimates. Theorem C gives independent spectral
bounds for individual truncated means.

## Manuscripts

- [Preprint](paper/main.pdf) ([source](paper/main.tex))
- [TLMS edition](paper/tlms-submission.pdf) ([source](paper/tlms-submission.tex))

Both editions currently have identical sources, including the disclosure.
OpenAI Codex assisted with the mathematics, literature search, writing
and computational checks. The Stage C audit identified five P1 and
five P2 findings, addressed in this draft.

## Verification

Use Python 3.11+, Node.js 20+ and Tectonic 0.17.0 with its TeX bundle.
Run from the repository root.

~~~sh
python scripts/verify_certificates.py
node .github/check.mjs
~~~

The second command rebuilds both PDFs, converts their streams to ASCII,
checks diagnostics, references, metadata and edition equality, and runs
the finite certificates. Add --compare-head to compare the rebuilt page
contents with the committed PDFs.

The certificates compose exact series through degree p at p = 2, 3, 5
for six lifting steps. They check the ramified quotient, obstruction
coefficients, propagation and perturbations starting in degree one.
The dyadic cases use pi^2 = 2 and pi^2 = 2*pi - 2 over the unramified
quadratic extension with omega^2 + omega + 1 = 0.

Alongside the matrix tests, common-field pairs in definite maximal orders
with d = 30, 70, 42, 105 test strict positivity and the prime bound.
The sieve compares the 12/11 cutoff with an independent prime-factor
product in each batch. These finite checks include deliberate mutations
and do not verify the general proofs.
