# Indecomposable polytopes whose decomposable faces are exactly the three-faces

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25088366.svg)](https://doi.org/10.5281/zenodo.25088366)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25088366

Current version on Zenodo: https://doi.org/10.5281/zenodo.25158596

For a d-polytope P, let D_d(P) be the set of k in {2, ..., d-1} such that every k-face of P is Minkowski
decomposable. Pineda-Villavicencio (arXiv:2612.14887) asked which sets occur as D_d(P) for an indecomposable
P, and settled every set in dimension five except {3}. For every d >= 5 the polytope

    P_d = { (x, t) in R^d x R : x_i >= 0, x_1 + ... + x_d = 3, x_i + x_j <= 2 (i < j),
            0 <= t <= x_4 + ... + x_d }

is indecomposable with D_d(P_d) = {3}. So {3} is admissible in every dimension d >= 4, and the admissible
sets in dimension five are exactly {}, {3}, {4}, {2,3}, {3,4} and {2,3,4}.

P_d lifts Pineda-Villavicencio's polytope R_{d-1} over one of its vertices. The paper works out D_d for any
lift of an indecomposable polytope over a vertex. Applied to his polytopes M_{d-1} and A_{d-1}, it gives the
admissible sets {3, ..., d-2} for d >= 5 and {4, ..., d-2} for d >= 6.

## Files

- `admissible-three.tex`, `admissible-three.pdf`: the paper.
- `verify_lift.py`: exact rational check for a given d. It lists the vertices and faces of R_{d-1} and P_d.
  For every face of dimension at least two it computes the dimension of the type cone modulo translations,
  which is 1 exactly when the face is indecomposable. It also checks that the height x_4 + ... + x_d vanishes
  on R_{d-1} only at (1,1,1,0,...,0), and that the lift by the positive height h + 1 is decomposable.
  Usage: `python verify_lift.py 5`. It needs only the standard library and prints `RESULT PASS` when every
  check holds. The case d = 6 takes about 20 seconds.
- `run5.txt`, `run6.txt`: the output for d = 5 and d = 6 (the last line is the exit status).
