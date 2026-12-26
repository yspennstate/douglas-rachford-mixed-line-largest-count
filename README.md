# The largest number of Douglas-Rachford steps for a line with entries of both signs

Zenodo: [doi:10.5281/zenodo.24708211](https://doi.org/10.5281/zenodo.24708211) (all versions).

Yitzchak Shmalo

For a line through the origin spanned by a vector with entries of both signs, the Douglas-Rachford algorithm for the
line and the nonnegative orthant stops from every strictly positive start, and the largest number of steps lies
between ceil(pi/(2 theta_*)) - 1 and ceil(pi/theta_*) - 1, where theta_* is the angle between the line and the orthant.
We prove that in dimension at least three the upper value is the exact maximum over all lines with a given angle,
attained on an open set of starts, while in the plane the lower value is exact. For a single line the largest count
can lie strictly between the two values and does not depend continuously on the line. We prove that it is the largest
m for which one of finitely many systems of linear inequalities has a solution, so it can be computed exactly for a
rational direction. The same holds for the orthogonal complement of the line.

## Contents

- `main.tex`, [`main.pdf`](main.pdf): the paper. The source is self-contained (amsart, bibliography inline).
- `code/check_attainment.py`: follows the starts of Section 3 in exact rational arithmetic for eleven angles, two
  lines with pi/theta = 6, the example of the earlier paper and random lines and starts in dimensions 3 to 5.
- `code/exact_count.py`: computes the largest count of each line of Table 1 by an exact search over reset patterns
  with Fourier-Motzkin elimination, and compares it with random starts.
- `code/table_columns.py`: the other columns of Table 1, in exact arithmetic.

The scripts use the Python standard library only. Their outputs are the `.out` files beside them. They are checks
and are not used in the proofs.

`SHA256SUMS` lists the digests of these files.
