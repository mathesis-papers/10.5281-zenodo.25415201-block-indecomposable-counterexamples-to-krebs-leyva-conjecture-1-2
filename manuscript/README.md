# Block-indecomposable counterexamples to Krebs–Leyva Conjecture 1.2

Build `note.tex` with Tectonic 0.17.0 (`tectonic note.tex`) or run `pdflatex note.tex` twice. The bibliography is embedded in the TeX.

Theorem 1 constructs the quotient Z/(2r−1)Z ⊕ Z^(m−r) with chromatic number 2r−1, and Theorem 2 constructs the free quotient Z^(m−r) with each chromatic number 2 through r+1. The proof of matrix block-indecomposability uses a modular row relation in Theorem 1 and a minimal rational dependence in Theorem 2. Both are written proofs. [KrebsC12Settlement.result](https://github.com/the-omega-institute/trureturing/blob/63b025c1ec4b0af76a3f9fa50ef642af16f8d1bf/D5/S3/Combinatorics/Graph/Coloring/KrebsC12Settlement.lean#L198) proves the negation of Conjecture 1.2 using the looplessness and four-clique of the family in Proposition 3. Its four-color upper bound, column independence and block-indecomposability are written proofs.

Run `python3 verify.py` to check 112 instances of Theorem 1 (2 ≤ r ≤ 8, 2 ≤ n ≤ 17), 576 instances of Theorem 2 (1 ≤ r ≤ 8, 1 ≤ n ≤ 16, 2 ≤ k ≤ r+1) and 32 instances of Proposition 3 (1 ≤ t ≤ 32).

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
