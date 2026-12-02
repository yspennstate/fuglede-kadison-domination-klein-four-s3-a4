# Fuglede-Kadison stochastic domination on the Klein four-group and for bi-invariant kernels on S3 and A4

Yitzchak Shmalo

## Abstract

We prove Lyons's Fuglede-Kadison stochastic domination conjecture for every invariant determinantal probability measure on the Klein four-group. This completes the conjecture for all finite groups of order at most four, and for every countable group extension with a Klein four-group torsion kernel and an invariant quotient order. The proof compares the Klein four-group law with three cyclic order-four laws that have the same spectrum. This disposes of 166 of the 168 upsets in one step. The one remaining upset orbit is resolved by a three-term polynomial identity, verified in Lean 4.33.1 over the real numbers. We also prove both domination inequalities for every bi-invariant determinantal kernel on the symmetric group of order six and on the alternating group of order twelve, using diagonal-unitary character balancing and coset decoupling. Finally, we identify the obstruction that prevents single-step balancing on the dihedral and quaternion groups of order eight.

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
