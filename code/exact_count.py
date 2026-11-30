"""Exact largest Douglas-Rachford count for one rational line and the positive orthant.

Update: w+ = max(t v, w - t v) coordinatewise, t = (v.w)/(v.v). The count of a start is the
first k with t_k = 0. For each orientation of v we search all branch patterns (which positive
coordinates take the first argument of the max at each step) by depth-first search, keeping a
prefix only if the homogeneous linear system it imposes on w_0 is feasible. Feasibility is
decided exactly by Fourier-Motzkin elimination over Fractions after fixing the last coordinate
of w_0 to 1. This does not use the nesting of active sets; it reports whether every realisable
pattern is nested. The result is compared with (a) the sampled maximum over random positive
starts, replayed exactly, and (b) the bound from the exact recurrence b_{k+1} = A(2 b_k - b_{k-1}).
"""
from fractions import Fraction as F
from itertools import combinations
import random
import sys


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def count_exact(v, w, cap=500):
    vv = dot(v, v)
    for k in range(cap):
        t = dot(v, w) / vv
        if t == 0:
            return k
        w = [max(t * a, b - t * a) for a, b in zip(v, w)]
    return None


def bound_exact(v):
    """First k with b_k <= 0 for A = 1 - mu^2 (the upper bound of Theorem B of the earlier paper)."""
    vv = dot(v, v)
    pos = sum(x * x for x in v if x > 0)
    neg = sum(x * x for x in v if x < 0)
    A = 1 - F(min(pos, neg), vv)
    prev, now, k = F(0), F(1), 0
    while now > 0:
        prev, now = now, A * (2 * now - prev)
        k += 1
    return k


def normalise(c):
    m = max(abs(x) for x in c)
    return tuple(x / m for x in c) if m else tuple(c)


def feasible(cons, nvar):
    """cons: list of (coeffs over 1, x_1..x_nvar as a tuple of length nvar+1, strict).
    Constraint means coeffs[0] + sum coeffs[j] x_j  > 0 (strict) or >= 0."""
    rows = {}
    for c, s in cons:
        key = normalise(c)
        rows[key] = rows.get(key, False) or s
    for j in range(nvar, 0, -1):
        pos, neg, keep = [], [], {}
        for c, s in rows.items():
            if c[j] > 0:
                pos.append((c, s))
            elif c[j] < 0:
                neg.append((c, s))
            else:
                keep[c] = keep.get(c, False) or s
        for cp, sp in pos:
            for cn, sn in neg:
                comb = tuple(cp[i] * (-cn[j]) + cn[i] * cp[j] for i in range(len(cp)))
                key = normalise(comb)
                keep[key] = keep.get(key, False) or sp or sn
        rows = keep
        if len(rows) > 400000:
            raise RuntimeError("elimination too large")
    for c, s in rows.items():
        const = c[0]
        if const < 0 or (const == 0 and s):
            return False
    return True


def lin(n):
    """Affine form in x_1..x_{n-1} with w0_n = 1: coefficient tuple (const, x_1, ..., x_{n-1})."""
    basis = []
    for i in range(n):
        if i < n - 1:
            e = [F(0)] * n
            e[i + 1] = F(1)
        else:
            e = [F(1)] + [F(0)] * (n - 1)
        basis.append(tuple(e))
    return basis


def add(a, b, s=F(1)):
    return tuple(x + s * y for x, y in zip(a, b))


def scal(a, s):
    return tuple(s * x for x in a)


def exact_max(v, cap):
    """Largest m such that some positive start has t_0..t_{m-1} > 0. Returns (m, nested_ok, patterns)."""
    n = len(v)
    vv = dot(v, v)
    w0 = lin(n)
    base = [(w0[i], True) for i in range(n)]  # w0 > 0
    posi = [i for i in range(n) if v[i] > 0]
    best = 0
    nested_ok = True
    seen = 0

    def t_of(w):
        acc = tuple(F(0) for _ in range(n))
        for i in range(n):
            acc = add(acc, w[i], F(v[i]) / vv)
        return acc

    def dfs(w, cons, depth, history):
        nonlocal best, nested_ok, seen
        t = t_of(w)
        c2 = cons + [(t, True)]
        if not feasible(c2, n - 1):
            return
        best = max(best, depth + 1)
        seen += 1
        if depth + 1 >= cap:
            return
        for r in range(len(posi) + 1):
            for act in combinations(posi, r):
                act = set(act)
                c3 = list(c2)
                nxt = []
                for i in range(n):
                    g = add(scal(t, 2 * F(v[i])), w[i], F(-1))  # 2 t v_i - w_i
                    if i in act:
                        c3.append((g, True))
                        nxt.append(scal(t, F(v[i])))
                    else:
                        c3.append((scal(g, F(-1)), False))
                        nxt.append(add(w[i], t, -F(v[i])))
                if not feasible(c3, n - 1):
                    continue
                if history and not history[-1] <= act:
                    # realisable prefix whose active set shrank: record, then test the next t
                    if feasible(c3 + [(t_of(nxt), True)], n - 1):
                        nested_ok = False
                dfs(nxt, c3, depth + 1, history + [frozenset(act)])

    dfs(w0, base, 0, [])
    return best, nested_ok, seen


def sampled_max(v, trials, rng):
    best = 0
    for _ in range(trials):
        w = [F(rng.randint(1, 10**6), rng.randint(1, 10**6)) for _ in v]
        c = count_exact(v, w)
        best = max(best, c)
        c2 = count_exact([-x for x in v], w)
        best = max(best, c2)
    return best


if __name__ == "__main__":
    rng = random.Random(20261130)
    lines = [(1, 1, -1), (1, 2, -2), (2, 3, -3), (3, 4, -5), (1, 3, -2), (1, 2, -1), (-9, 2, 11),
             (1, 1, -3), (5, 1, -2), (1, -1, 4), (1, 2, -1, -1), (3, 1, -1, -2), (1, 1, 1, -1)]
    out = []
    for v in lines:
        v = [F(x) for x in v]
        K = bound_exact(v)
        r1 = exact_max(v, K + 2)
        r2 = exact_max([-x for x in v], K + 2)
        ex = max(r1[0], r2[0])
        ok1 = r1[1] and r2[1]
        sm = sampled_max(v, 400, rng)
        line = f"line {tuple(int(x) for x in v)}: exact max {ex}, sampled max {sm}, bound {K}, nested {ok1}"
        print(line)
        sys.stdout.flush()
        out.append((ex, sm, K))
    bad = [o for o in out if o[1] > o[0] or o[0] > o[2]]
    print("lines:", len(out), "violations (sampled > exact or exact > bound):", len(bad))
