"""The columns mu_*, lower value and upper value of the table, in exact arithmetic.

For a rational vector v, mu_*^2 = min(|v_+|^2, |v_-|^2) / |v|^2 is rational. With theta_* = arcsin mu_*:
  upper value ceil(pi/theta_*) - 1 = first k with b_k <= 0, where b_{-1} = 0, b_0 = 1,
      b_{k+1} = (1 - mu_*^2)(2 b_k - b_{k-1}), so that b_k = cos(theta_*)^k sin((k+1) theta_*) / sin(theta_*);
  lower value ceil(pi/(2 theta_*)) - 1 = first k with d_k <= 0, where d_{-1} = 0, d_0 = 1,
      d_{k+1} = 2 (1 - 2 mu_*^2) d_k - d_{k-1}, so that d_k = sin(2 (k+1) theta_*) / sin(2 theta_*).
Both are exact also when pi/theta_* is an integer.
"""
from fractions import Fraction as F
import math

LINES = [(1, 1, -1), (1, 2, -2), (2, 3, -3), (3, 4, -5), (1, 3, -2), (1, 2, -1), (-9, 2, 11),
         (1, 1, -3), (5, 1, -2), (1, -1, 4), (1, 2, -1, -1), (3, 1, -1, -2), (1, 1, 1, -1)]


def first_nonpositive(a, b):
    """First k >= 0 with x_k <= 0 for x_{-1} = 0, x_0 = 1, x_{k+1} = a x_k - b x_{k-1}."""
    prev, now, k = F(0), F(1), 0
    while now > 0:
        prev, now = now, a * now - b * prev
        k += 1
    return k


for v in LINES:
    pos = sum(x * x for x in v if x > 0)
    neg = sum(x * x for x in v if x < 0)
    m2 = F(min(pos, neg), pos + neg)
    A = 1 - m2
    upper = first_nonpositive(2 * A, A)
    lower = first_nonpositive(2 * (1 - 2 * m2), F(1))
    print(f"{v}: mu*^2={m2} mu*={math.sqrt(m2):.4f} lower={lower} upper={upper}")
