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
and computational checks. Independent Stage C review is pending.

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
contents with the committed PDFs. The certificates test finite instances
and deliberate mutations. They do not verify the general proofs.
