# Computer-assisted exclusion of a light scalar in a three-dimensional crossing problem

Yitzchak Shmalo, December 2026.

The paper studies one crossing-symmetric four-point function of identical scalars of dimension delta in three
dimensions, expanded in conformal blocks with a single identity term, non-negative coefficients, even spins with
Delta >= l+1 for l >= 2, and at most one scalar of dimension x below 3, where x >= 2 delta. For 1/2 < delta <= 0.5295
the paper proves that x does not lie in [x_c(delta), 1.23], where x_c is a step function rising from 1.0262 to
1.0975. For delta <= 0.510125 the interval [1.23, 3) is excluded as well. An additional upper bound on the four-point
function at the symmetric point gives further exclusions. No gap in the spin-two channel is assumed. The precise
statements are Theorem 1.2 and Corollaries 1.3 and 1.4.

That a scalar of dimension below 3/2 exists, and below 6/5 if delta <= 0.505, under weaker hypotheses, was proved in
an earlier paper of the author, [doi:10.5281/zenodo.25496546](https://doi.org/10.5281/zenodo.25496546).

DOI: [10.5281/zenodo.25572019](https://doi.org/10.5281/zenodo.25572019)

## Contents

- [`light_scalar_exclusion.pdf`](light_scalar_exclusion.pdf), `light_scalar_exclusion.tex` and the figure files `fig_*.pdf`: the paper
- `certificate/`: the 182 linear functionals with rational coefficients, the programs that check them in ball
  arithmetic, and their output

## Checking the certificate

The computation needs Python 3.9.6, python-flint 0.6.0 and a Unix shell. In `certificate/`:

    EMAX=100 python rrun.py all100 4 all > all100.out
    python rfinal.py all100.json > final.out

The first command must end with `passed 182 of 182`. It took under three minutes with 4 processes on an Apple M4.
Both commands overwrite the output files stored here, so work on a copy to compare. `certificate/README.md`
describes every file, and `SHA256SUMS` lists their hashes.
