# Certificate and verification programs

These are the files for the computer-assisted part of the paper "Computer-assisted exclusion of a light scalar in a
three-dimensional crossing problem" (Theorem 1.2 and Proposition 5.1). The section and item numbers below are those of the paper.

## What is verified

The certificate is a list of 182 linear functionals with rational coefficients. The programs verify, in ball arithmetic
(Arb, 320 bits), the inequalities of Section 5.2 for each functional, and in exact rational arithmetic that the cells and
intervals join.

## Requirements

- Python 3.9.6
- python-flint 0.6.0 (`pip install python-flint==0.6.0`)
- a Unix shell (the commands set an environment variable, and the driver calls `os.nice`)

No other package is used.

## The two commands

Run them in this folder.

    EMAX=100 python rrun.py all100 4 all > all100.out
    python rfinal.py all100.json > final.out

The first command verifies items 1 to 3 of Section 5.2 for all 182 functionals on 4 processes, checks that the boxes
cover the finite range, and writes `all100.out`, `all100.json` and `all100.pid`. It took 138 seconds and, in a second
run, 142 seconds on an Apple M4 with 4 processes. Its last line must be

    passed 182 of 182

followed by the running time. The second command reads `all100.json`, checks the joins of item 5 and item 4, and prints
the rows of Tables 1 and 2 of the paper. It takes a few seconds. Its fourth line must be

    smallest margin over the cap 0.004658942798115184 rows 71 passes 71

`EMAX=100` has to be given. It is the number 100 in item 3 of Section 5.2. Without it the driver keeps the levels up to
72 only, and the functional (A) on the cell [0.524625, 0.525] is then not verified (see `sample.out`).

To see the level bound in the output, use the driver `rrun_print.py` in place of `rrun.py`:

    EMAX=100 python rrun_print.py rerun100 4 all > rerun100.out
    python rfinal.py rerun100.json > rerun_final.out

The second line of `rerun100.out` is then `EMAX 100`.

## What a repeated run reproduces

The running commands overwrite the output files of the same name, so copy the folder first if you want to compare.

- `all100.json` and `final.out` are reproduced byte for byte. `rerun100.json` is identical to `all100.json`, and
  `rerun_final.out` is identical to `final.out`.
- `all100.out` and `rerun100.out` contain running times, so their SHA-256 values change from run to run.
- `all100.verdicts.txt` and `rerun100.verdicts.txt` have the timings stripped: they hold the 182 lines that begin with
  `PASS` or `FAIL` and the first four words of the last line. The two files are identical. They are made by

      grep -E '^(PASS|FAIL) ' all100.out > all100.verdicts.txt
      grep -E '^passed ' all100.out | awk '{print $1, $2, $3, $4}' >> all100.verdicts.txt

## Files

Certificate
- `cells.jsonl`  the functionals (A) and (B) of the 71 cells, as fractions
- `above.jsonl`  the functionals (C) of the first 20 cells, as fractions

Programs
- `rv.py`          the verification: blocks, moments, tail, finite range (ball arithmetic)
- `rrun.py`        the driver, as it was run for the tables of the paper
- `rrun_print.py`  the same driver with one added line that prints `EMAX`
- `rrun_print.diff` the difference between the two drivers (one line)
- `rfinal.py`      joins, the comparison of item 4, and the rows of the tables
- `rtest.py`       tests of `rv.py` on known answers (Section 6)
- `rzoom.py`       values of a truncated mean on a fine grid for one functional and one spin
- `rlist.py`       lists the functionals with their index
- `rtime.py`       timing of one box

Output
- `all100.out`, `all100.json`  output of the first command (the run used for the paper)
- `final.out`                  output of the second command; Tables 1 and 2 are taken from it
- `rerun100.out`, `rerun100.json`, `rerun_final.out`  the same from a second run, with the driver `rrun_print.py`
- `all100.verdicts.txt`, `rerun100.verdicts.txt`  the verdict lines of the two runs, timings stripped
- `sample.out`    16 of the 182 functionals with levels up to 72 only (15 pass, one is not verified)
- `controls.out`  21 altered statements in three cells, all refused, and the three unaltered ones (Section 6);
                  made with `EMAX=100 python rrun.py controls 3 controls > controls.out`
- `rtest.out`     output of `python rtest.py`

- `SHA256SUMS`    SHA-256 of every file above and of this README; check with `shasum -a 256 -c SHA256SUMS`

## The lines of all100.out

Each `PASS` line gives the kind of functional (A, B or C), the cell `a b`, the interval of the light scalar, the proved
bound (`worst`) with the box where it is attained, the largest sampled value, the identity term, the lower bound for G
(for B), the result of the tail argument, and whether the boxes cover the finite range. `bad 0` means that no box was
left undecided.
