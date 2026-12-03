# Fuglede-Kadison stochastic domination on the Klein four-group and for bi-invariant kernels on S3 and A4

Yitzchak Shmalo

## Abstract

Lyons conjectured two Fuglede-Kadison stochastic domination inequalities for invariant determinantal measures on groups, and S. Chen has proved them on every countable group by logarithmic rounding in a submodular base polytope ([hexagon:2611.01173](https://hexagonmath.org/2611.01173v1)). We give direct finite proofs of a different kind for every invariant kernel on the Klein four-group and every bi-invariant kernel on the symmetric group of order six and the alternating group of order twelve. On the Klein four-group we compare the law with three cyclic order-four laws of the same spectrum, which settles 166 of the 168 upsets at once; the remaining upset orbit reduces to a three-term polynomial identity verified in Lean 4.33.1. On the symmetric and alternating groups we use diagonal-unitary character balancing and coset decoupling, and we identify the obstruction to single-step balancing on the dihedral and quaternion groups of order eight.

## Contents

- `main.tex`, `main.pdf`: the paper (22 pages).
- `fig1_klein_four_ustar_descent.pdf`, `fig2_nonabelian_s3_a4.pdf`: the two figures.
- `v4_s3_a4_fk_domination.lean`: the Lean 4 proof of the polynomial identity for the remaining upset orbit (Lean 4.33.1, Mathlib).
- `scripts/verify_v4_168_upsets.py`: symbolic check of the Klein four-group probabilities, the comparison with the cyclic laws, and all 168 upsets of {0,1}^4.
- `scripts/verify_s3_exact.py`, `scripts/verify_a4_and_q8_exact.py`: symbolic checks of the balancing and coset decoupling on S3 and A4, and the layer-two orbit laws on Q8.
- `scripts/verify_z5_s3_lp.py`: linear programs, in double precision, for the worst upset deficit on Z5 and on non-central S3.
- `scripts/make_figures.py`: regenerates both figures.
- `SHA256SUMS`: checksums of the files above.

The scripts need Python 3 with numpy, scipy, sympy and matplotlib. Run each one from the repository root, for example `python scripts/verify_v4_168_upsets.py`. The S3 linear program runs over all 7,828,354 upsets of {0,1}^6 and takes a while.

## License

The text and figures are licensed under CC BY 4.0. The scripts are licensed under MIT.
