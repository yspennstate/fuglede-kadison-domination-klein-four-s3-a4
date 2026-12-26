# Fuglede-Kadison stochastic domination on the Klein four-group and for bi-invariant kernels on S3 and A4

Zenodo: [doi:10.5281/zenodo.24738468](https://doi.org/10.5281/zenodo.24738468) (all versions).

Yitzchak Shmalo

## Abstract

Lyons conjectured that every invariant determinantal measure on a countable group lies, in stochastic order, between two product measures whose parameters are Fuglede-Kadison determinants, and S. Chen has proved this on every countable group ([hexagon:2611.01173](https://hexagonmath.org/2611.01173v1)). We compare determinantal measures on the same group with each other. On the cyclic group of order four, and on S3 and A4 for kernels invariant under left and right translations, the measure dominates the determinantal measure obtained by replacing the eigenvalues of the kernel on a pair or an orbit of characters by their geometric mean, which splits into exchangeable blocks on cosets. On the Klein four-group we compare the measure with three cyclic determinantal measures of the same spectrum through exact identities; these settle 166 of the 168 upsets of {0,1}^4, and the other two reduce to a polynomial inequality in the four eigenvalues. On the dihedral and quaternion groups of order eight the mixture components indexed by pairs of characters are not all equal, so the argument for A4 does not apply.

## Contents

- `main.tex`, [`main.pdf`](main.pdf): the paper (21 pages).
- `fig1_klein_four_ustar_descent.pdf`, `fig2_nonabelian_s3_a4.pdf`: the two figures.
- `v4_s3_a4_fk_domination.lean`: Lean 4.33.1 (Mathlib) checks of fourteen algebraic identities and inequalities, thirteen of them used in the proofs.
- `scripts/verify_v4_168_upsets.py`: symbolic check of the Klein four-group probabilities, the comparison with the cyclic laws, and all 168 upsets of {0,1}^4.
- `scripts/verify_s3_exact.py`, `scripts/verify_a4_and_q8_exact.py`: symbolic checks of the balancing and coset decoupling on S3 and A4, and the layer-two orbit laws on Q8.
- `scripts/verify_z5_s3_lp.py`: linear programs, in double precision, for the worst upset deficit on Z5 and on S3 for kernels that are not bi-invariant.
- `scripts/make_figures.py`: regenerates both figures.
- `SHA256SUMS`: checksums of the files above.

The scripts need Python 3 with numpy, scipy, sympy and matplotlib. Run each one from the repository root, for example `python scripts/verify_v4_168_upsets.py`. The S3 linear program runs over all 7,828,354 upsets of {0,1}^6 and takes a while.

## License

The text and figures are licensed under CC BY 4.0. The scripts are licensed under MIT.
