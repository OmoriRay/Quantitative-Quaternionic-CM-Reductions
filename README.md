# Quantitative Prescribed CM Reductions for Quaternionic Abelian Surfaces

Local draft, version 2.0.0, December 29, 2026.

**Sole responsible author** omoriray

**Review status** Theorem A' and its proof are pending independent review.
This working draft retains the version and date of the public release.

Theorem A matches all but o(Y) conductors in [Y, 2Y] prime to the
quaternion discriminant to distinct good places with optimal embeddings
of the corresponding CM orders in the geometric centralizers. The
prime and place counts follow as a corollary. Theorem B gives local
separation and batch estimates. Theorem C bounds individual truncated
means for admissible conductors at every rational prime.

## Simultaneous matching

Theorem A' fixes a finite set of pairwise nonisomorphic imaginary
quadratic fields K embedding into B. Across all pairs (K, f) with
Y <= f <= 2Y and gcd(f, D) = 1, all but o(Y) pairs receive jointly
distinct good places w of the original field F. The intersection of
the embedded field with the geometric centralizer R_w is exactly the
image of Z + f O_K. This includes repeated prime factors of f.

The prime below w satisfies Z < p <= exp(C h_{K,f} log(2f)), with
the ring class number of that row and one family-dependent C independent
of the approximation cutoff L. As in Theorem A, Z = Y sqrt(log Y)
works, as does any Z with Z/Y tending to infinity and Z = o(Y log Y).
Rational primes can repeat up to [F:Q] times. The result combines
ordinary and supersingular places and gives no separate lower bound
for either type or effective rate for a growing family.

## Manuscripts

- [Preprint](paper/main.pdf) ([source](paper/main.tex))
- [TLMS edition](paper/tlms-submission.pdf) ([source](paper/tlms-submission.tex))

Both editions currently have identical sources, including the disclosure.
OpenAI Codex assisted with the mathematics, literature search, writing
and computational checks.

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
Three cross-field pairs at p = 37 in the order of discriminant 222
test exact conductors, commutator norms and inert depths 1, 2 and 3.
Joint Hall tests cover shared neighbors, multiple extensions of one
place, distinct places over one prime, and weighted capped sums.
The sieve compares the 12/11 cutoff with an independent prime-factor
product in each batch. Additional tests cover ring class numbers,
conductor tails, ramified unit indices, complex lattice counts and
Hall deficiency. These finite checks include deliberate mutations
and do not verify the general proofs.
