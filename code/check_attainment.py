"""Exact checks for the attainment theorem (all arithmetic in Fractions).

Update: w+ = max(t v, w - t v) coordinatewise with t = (v.w)/(v.v), for a rational vector v
with entries of both signs. N(w0) is the first k with t_k = 0. The class bound
K = ceil(pi/arcsin mu) - 1, mu = min(|v_+|, |v_-|)/|v|, is computed as the first k with
b_k <= 0 for b_{-1} = 0, b_0 = 1, b_{k+1} = A (2 b_k - b_{k-1}), A = 1 - mu^2, which is exact
for rational mu^2 and handles the integer cases pi/arcsin(mu) in N exactly.
"""
from fractions import Fraction as F
import math
import random


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def count_exact(v, w, cap=2000):
    vv = dot(v, v)
    for k in range(cap):
        t = dot(v, w) / vv
        if t == 0:
            return k
        w = [max(t * a, b - t * a) for a, b in zip(v, w)]
    raise ArithmeticError("no fixed iterate within cap")


def class_bound(v):
    vv = dot(v, v)
    pos = sum(x * x for x in v if x > 0)
    neg = sum(x * x for x in v if x < 0)
    A = 1 - F(min(pos, neg), vv)
    prev, now, k = F(0), F(1), 0
    while now > 0:
        prev, now = now, A * (2 * now - prev)
        k += 1
    return k


def float_bound(v):
    vv = dot(v, v)
    mu = math.sqrt(min(sum(x * x for x in v if x > 0), sum(x * x for x in v if x < 0)) / vv)
    return math.ceil(math.pi / math.asin(mu)) - 1, mu


def witness_3d(rho, h=F(1, 1000), delta=F(1, 10**12)):
    """v = (eps, s, -rho) with eps^2 + s^2 = 1, eps small; start (1/eps, delta, delta)."""
    eps = 2 * h / (1 + h * h)
    s = (1 - h * h) / (1 + h * h)
    return [eps, s, -rho], [1 / eps, delta, delta]


def sphere_point(N):
    """Rational (1/N, x/N, y/N) on x1^2 + x2^2 + x3^2 = 3, found by search."""
    target = 3 * N * N - 1
    for x in range(1, math.isqrt(target) + 1):
        y2 = target - x * x
        y = math.isqrt(y2)
        if y >= 1 and y * y == y2:
            return F(1, N), F(x, N), F(y, N)
    return None


if __name__ == "__main__":
    print("1. Attainment, three coordinates, v = (eps, s, -rho), eps^2 + s^2 = 1")
    for rho in map(F, ["1", "4/5", "3/4", "2/3", "1/2", "1/3", "1/4", "1/5", "1/8", "1/12", "1/20"]):
        v, w = witness_3d(rho)
        K = class_bound(v)
        Kf, mu = float_bound(v)
        n = count_exact(v, w)
        print(f"   rho={str(rho):<5} mu={mu:.6f} K={K:<3} (float formula {Kf})  N(w0)={n}  {'attained' if n == K else 'NOT attained'}")
        # the same start split over a 3-4-5 pair of equal ratios: full support in dimension four
        v4 = [v[0], v[1] * F(3, 5), v[1] * F(4, 5), v[2]]
        w4 = [w[0], w[1] * F(3, 5), w[1] * F(4, 5), w[2]]
        assert count_exact(v4, w4) == n
    print("   (each case also attained in dimension four with all four coordinates of v nonzero)")

    print("2. Integer endpoint pi/arcsin(mu) = 6: mu = 1/2 exactly, v = (a, b, c, -1), a^2 + b^2 + c^2 = 3")
    for N in (11, 41, 101, 401):
        pt = sphere_point(N)
        if pt is None:
            continue
        a, b, c = pt
        v = [a, b, c, F(-1)]
        delta = F(1, 10**12)
        w = [1 / a, delta * b, delta * c, delta]   # b and c start with the same ratio delta
        K = class_bound(v)
        n = count_exact(v, w)
        print(f"   N={N:<4} v=({a}, {b}, {c}, -1)  K={K}  N(w0)={n}  {'attained' if n == K else 'NOT attained'}")

    print("3. Integer endpoint pi/arcsin(mu) = 4: mu = 1/sqrt(2), v = (eps, s, -1)")
    v, w = witness_3d(F(1))
    print(f"   K={class_bound(v)}  N(w0)={count_exact(v, w)}")

    print("4. Example of the earlier paper: v = (-9, 2, 11), w0 = (1/2, 9/2, 1/23)")
    v = [F(-9), F(2), F(11)]
    print(f"   K={class_bound(v)}  N(w0)={count_exact(v, [F(1, 2), F(9, 2), F(1, 23)])}")

    print("5. Random mixed lines and starts: no count above the class bound")
    rng = random.Random(20261130)
    worst, trials, hit = -99, 0, 0
    for _ in range(3000):
        d = rng.choice([3, 4, 5])
        v = [F(rng.randint(-20, 20)) for _ in range(d)]
        if not any(x > 0 for x in v) or not any(x < 0 for x in v):
            continue
        w = [F(rng.randint(1, 10**6), rng.randint(1, 10**6)) for _ in range(d)]
        n = count_exact(v, w)
        K = class_bound(v)
        trials += 1
        worst = max(worst, n - K)
        hit += n == K
    print(f"   {trials} lines and starts, largest N(w0) - K = {worst}, cases with N(w0) = K: {hit}")
