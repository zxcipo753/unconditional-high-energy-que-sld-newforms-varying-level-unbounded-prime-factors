#!/usr/bin/env python3
"""Offline exact finite checks. No input files or packages.

The checks cover the fixed spaces, varying levels, and resonant examples
in the accompanying manuscript (main.tex).

The calculations below test identities and small models. They do not decide
any analytic limit, measure rigidity theorem, or uniform estimate.
"""
from collections import Counter, deque
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod, gcd


def check(statement, *case):
    if not statement:
        raise AssertionError(case)


def partitions(n, cap=None, length=None):
    """Decreasing partitions, with zeros appended if length is prescribed."""
    if cap is None:
        cap = n
    if n == 0:
        yield () if length is None else (0,) * length
        return
    if length == 0:
        return
    for j in range(min(n, cap), 0, -1):
        for rest in partitions(n-j, j, None if length is None else length-1):
            yield (j,) + rest


def spread_sum(a):
    return sum(abs(x-y) for x, y in combinations(a, 2))


def flag_power(a):
    return sum(i*x for i, x in enumerate(a))


@lru_cache(None)
def gauss(p, d, k):
    if not 0 <= k <= d:
        return 0
    top = prod(p**(d-i)-1 for i in range(k))
    bottom = prod(p**(k-i)-1 for i in range(k))
    value, rem = divmod(top, bottom)
    check(rem == 0)
    return value


@lru_cache(None)
def gl_order(p, d):
    return prod(p**d - p**i for i in range(d))


@lru_cache(None)
def factor(p, n):
    return prod(1-Q(1, p**j) for j in range(1, n+1))


def degree(p, a):
    """Formula (1.1), independently of the first-digit parabolic order."""
    ratio = Q(factor(p, len(a)), prod(factor(p, n) for n in Counter(a).values()))
    out = ratio * p**spread_sum(a)
    check(out.denominator == 1)
    return out.numerator


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    if len(rows) == 2:
        (a, b), (c, d) = rows
        return a*d-b*c
    if len(rows) == 3:
        (a, b, c), (d, e, f), (g, h, i) = rows
        return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)
    return sum((-1)**i * val * determinant(
        tuple(row[:i]+row[i+1:] for row in rows[1:]))
        for i, val in enumerate(rows[0]) if val)


def enumerate_stabilizers():
    # Test membership by containment of actual generator images in the
    # diagonal row lattice. A unit determinant and containment imply equality.
    cases = 0
    for p, depth, d in [(2, 1, 4), (3, 1, 3), (2, 2, 2), (2, 3, 2), (3, 2, 2)]:
        mod = p**depth
        types = [a for n in range(d*depth+1)
                 for a in partitions(n, depth, d) if min(a) == 0]
        total = special = 0
        counts = Counter()
        special_counts = Counter()
        for entries in product(range(mod), repeat=d*d):
            rows = tuple(entries[i:i+d] for i in range(0, d*d, d))
            det = determinant(rows) % mod
            if not det % p:
                continue
            total += 1
            special += det == 1
            for a in types:
                if all((p**a[i]*rows[i][j] % mod) % p**a[j] == 0
                       for i in range(d) for j in range(d) if a[j]):
                    counts[a] += 1
                    special_counts[a] += det == 1
        check(total == gl_order(p, d)*p**((depth-1)*d*d))
        check(total == special*(mod-mod//p))
        for a in types:
            check(degree(p, a)*counts[a] == total, p, depth, a, counts[a])
            check(degree(p, a)*special_counts[a] == special, p, a)
            cases += 1
    return cases


def lattice_orbit(p, a):
    # A row lattice modulo p^depth is uniquely recorded by its annihilator.
    # Generate that finite module orbit by elementary shears on columns.
    depth, d = max(a), len(a)
    mod = p**depth
    start = frozenset(product(*(range(0, mod, p**(depth-i)) for i in a)))
    check(len(start) == p**sum(a))
    todo = deque([start])
    seen = {start}

    @lru_cache(None)
    def shear(v, i, j):
        return v[:i]+((v[i]+v[j]) % mod,)+v[i+1:]

    while todo:
        obj = todo.popleft()
        for i in range(d):
            for j in range(d):
                if i == j:
                    continue
                nxt = frozenset(shear(v, i, j) for v in obj)
                if nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
    shear.cache_clear()
    return len(seen)


def audit_gl():
    full = enumerate_stabilizers()
    examples = [(2, (2, 1, 1, 0)), (2, (3, 1, 0, 0)), (2, (2, 2, 0, 0)),
                (2, (4, 0, 0, 0)), (3, (2, 1, 0, 0)), (3, (2, 0, 0, 0)),
                (2, (2, 1, 0, 0, 0)), (2, (1, 1, 1, 0, 0, 0))]
    for p, a in examples:
        check(lattice_orbit(p, a) == degree(p, a), p, a)
    digits = 0
    for p in (2, 3, 5, 11):
        for d in range(2, 10):
            for a in product(range(2), repeat=d-1):
                # Adjacent differences may be zero. Vary the positive gaps.
                exps = tuple(sum((2+j % 3)*a[j] for j in range(i, d-1))
                             for i in range(d))
                first = sum(x != y for x, y in combinations(exps, 2))
                blocks = Counter(exps)
                parabolic = p**first*prod(gl_order(p, v) for v in blocks.values())
                extra = sum(max(x-y-1, 0) for x, y in combinations(exps, 2))
                check(parabolic*degree(p, exps) == gl_order(p, d)*p**extra)
                cuts = [sum(v >= j for v in exps) for j in range(1, max(exps)+1)]
                check(sum(c*(d-c) for c in cuts) == spread_sum(exps))
                check(spread_sum(exps) == (d-1)*sum(exps)-2*flag_power(exps))
                check(degree(p, exps) == degree(p, tuple(7-v for v in exps[::-1])))
                digits += 1
    print("GL stabilizers OK | complete matrix lists", full,
          "| shear orbits", len(examples), "| digit checks", digits)


@lru_cache(None)
def flag_poly(a):
    # Coefficients of f_p(a), ascending powers. Keep equal positions separate.
    if not any(a):
        return (1,)
    result = [0]*(flag_power(a)+1)
    for j, x in enumerate(a):
        if x == 0:
            break
        child = tuple(sorted(a[:j]+(x-1,)+a[j+1:], reverse=True))
        last = max(i for i, y in enumerate(a) if y == x)
        check(flag_power(a)-flag_power(child) == last, a, j)
        for i, z in enumerate(flag_poly(child)):
            result[i+j] += z
    check(result[-1] >= 1, a, result)
    return tuple(result)


def flag_count(p, a):
    return sum(c*p**i for i, c in enumerate(flag_poly(a)))


def torsion_type(group, moduli, p):
    # Recover a partition just from cardinalities of kernels of multiplication.
    ranks = []
    order = 1
    scale = 1
    while order < len(group):
        scale *= p
        new = sum(all(scale*x % m == 0 for x, m in zip(v, moduli)) for v in group)
        r = 0
        while order < new:
            r += 1
            order *= p
        check(order == new and r > 0)
        ranks.append(r)
    return tuple(sum(k > i for k in ranks) for i in range(len(moduli)))


def lines(p, d):
    for first in range(d):
        for tail in product(range(p), repeat=d-first-1):
            yield (0,)*first+(1,)+tail


def audit_flags():
    brute = 0
    for p, stop in ((2, 7), (3, 5)):
        for n in range(1, stop+1):
            for a in partitions(n):
                moduli = [p**j for j in a]
                elements = list(product(*(range(m) for m in moduli)))
                actual = Counter()
                for row in lines(p, len(a)):
                    subgroup = [v for v in elements
                                if sum(x*y for x, y in zip(row, v)) % p == 0]
                    actual[torsion_type(subgroup, moduli, p)] += 1
                predicted = Counter()
                for i, x in enumerate(a):
                    child = tuple(sorted(a[:i]+(x-1,)+a[i+1:], reverse=True))
                    predicted[child] += p**i
                check(predicted == actual, p, a, predicted, actual)
                check(sum(m*flag_count(p, b) for b, m in actual.items())
                      == flag_count(p, a))
                brute += 1
    check(flag_poly((2, 1)) == (1, 2))
    check(flag_poly((2, 1, 1, 0)) == (1, 3, 5, 3))
    check(degree(2, (2, 1, 1, 0)) == 210)
    check(flag_poly((1, 1, 1)) == (1, 2, 2, 1))
    total = 0
    for p in (2, 3, 5):
        for d in range(2, 10):
            for n in range(1, 14):
                # Each complete chain has one terminal lattice and one flag.
                check(sum(degree(p, a)*flag_count(p, a)
                          for a in partitions(n, n, d)) == gauss(p, d, 1)**n)
                total += 1
    for d in range(4, 15):
        s = (2,)+(1,)*(d-2)+(0,)
        check(flag_power(s) == (d-1)*(d-2)//2)
        c = tuple(2*x for x in s)
        check(flag_power(c)-2*flag_power(s) == 0)
        for h in (1, d, d*d):
            reverse = (h,)*(d-1)+(0,)
            for a in range(h+1):
                end = (h+a,)+(h,)*(d-2)+(h-a,)
                check(flag_power(end)-flag_power(reverse) == (d-1)*(h-a))
                check(2*(flag_power(end)-flag_power(reverse))
                      == 2*h*(d-1)-spread_sum(end))
    print("Complete flags OK | direct kernel histograms", brute,
          "| full chain identities", total, "| refinement divisors retained")


def row_reverse():
    checks = 0
    for p, d, h in ((2, 4, 4), (3, 4, 3), (2, 5, 3), (3, 3, 4)):
        deg = degree(p, (h,)+(0,)*(d-1))
        paths = deg
        for a in range(1, h+1):
            index = p**(h-a)
            count = 1
            if index > 1:
                # Enumerate all quotient maps on the intersection. Both
                # enlarged endpoints must have cyclic quotient over the kernel.
                maps = sum(1 for v in product(range(index), repeat=d)
                           if v[0] % p and v[1] % p)
                count, rem = divmod(maps, index-index//p)
                check(rem == 0)
                check(count == (p-1)*p**((d-1)*(h-a)-1))
            terminal = (a,)+(0,)*(d-2)+(-a,)
            paths += count*degree(p, terminal)
            check(count * flag_count(p, (h,)*(d-1)+(0,))
                  <= flag_count(p, tuple(x+h for x in terminal)))
            checks += 1
        check(paths == deg**2, p, d, h, paths, deg**2)
    print("Cyclic forward/reverse multiplicities OK | noncentral tests", checks)


def planes(p, d, r):
    """All r by d reduced row echelon representatives."""
    for pivots in combinations(range(d), r):
        slots = [(i, j) for i, a in enumerate(pivots)
                 for j in range(a+1, d) if j not in pivots]
        for vals in product(range(p), repeat=len(slots)):
            rows = [[int(j == a) for j in range(d)] for a in pivots]
            for (i, j), value in zip(slots, vals):
                rows[i][j] = value
            yield tuple(map(tuple, rows))


def rank(rows, p):
    work = [list(v) for v in rows]
    if not work:
        return 0
    r = 0
    for j in range(len(work[0])):
        pivot = next((i for i in range(r, len(work)) if work[i][j] % p), None)
        if pivot is None:
            continue
        work[r], work[pivot] = work[pivot], work[r]
        inv = pow(work[r][j], -1, p)
        for i in range(r+1, len(work)):
            mult = inv*work[i][j] % p
            if mult:
                work[i] = [(x-mult*y) % p for x, y in zip(work[i], work[r])]
        r += 1
    return r


def parabolic_lists():
    samples = 0
    for p, d in [(2, 4), (3, 4), (2, 5), (3, 5), (2, 6)]:
        for s in range(d+1):
            hist = Counter()
            for rows in planes(p, d, d-s):
                for m in range(1, d):
                    i = m-rank([v[:m] for v in rows], p)
                    hist[m, i, s-i] += 1
                samples += 1
            for m in range(1, d):
                k = d-m
                for i in range(max(0, s-k), min(s, m)+1):
                    j = s-i
                    check(hist[m, i, j] == gauss(p, m, i)*gauss(p, k, j)
                          * p**((m-i)*j), p, d, m, i, j)
                    check(-i*(m-i)-j*(k-j)-(i*k-j*m)-2*(m-i)*j == -s*(d-s))
    # With level M, multiplication by M permutes all required digits.
    for M, p in ((3, 2), (4, 3), (5, 7), (6, 5)):
        for j in range(1, 4):
            mod = p**j
            check({M*i % mod for i in range(mod)} == set(range(mod)))
            check(gcd(p, M) == 1 and (p-1) % M != 0)
    print("Parabolic lists OK | actual subspaces", samples)


@lru_cache(None)
def rank_histogram(p, n, u, r):
    # Dimension of projection to r coordinates of a variable u-plane.
    hist = {}
    for z in range(max(0, u-n+r), min(u, r)+1):
        hist[z] = (gauss(p, r, z)*gauss(p, n-r, u-z)
                   * p**(z*(n-r-u+z)))
    check(sum(hist.values()) == gauss(p, n, u))
    return hist


def audit_boundary():
    for p, n in ((2, 5), (3, 4)):
        for u in range(n+1):
            for r in range(n+1):
                direct = Counter(rank([v[:r] for v in rows], p)
                                 for rows in planes(p, n, u))
                check(direct == rank_histogram(p, n, u, r), p, n, u, r)

    def lost(p, n, i, ell, r):
        return Q(gauss(p, n-2*ell, i-ell)-gauss(p, n-2*ell-r, i-ell),
                 p**(i*(n-i)))

    def reverse(p, n, j, ell, r, weights):
        if ell > j:
            return Q(0)
        size = n-2*ell
        hist = rank_histogram(p, size, size-(j-ell), r)
        return sum(count*weights.get(z, 0) for z, count in hist.items()) * Q(
            1, p**(j*(n-j)))

    cases = 0
    saw_negative = False
    for p in (2, 3, 5, 17):
        for n in range(1, 12):
            for i in range(1, n+1):
                phi = {}
                for j in reversed(range(1+min(i-1, n//2))):
                    phi[j] = {}
                    for r in range(n-2*j+1):
                        remaining = lost(p, n, i, j, r)-sum(
                            reverse(p, n, a, j, r, b)
                            for a, b in phi.items() if a > j)
                        phi[j][r] = remaining * p**(j*(n-j))
                        saw_negative |= phi[j][r] < 0
                        check(abs(phi[j][r]) <= 4 * 5**(i-1-j))
                for ell in range(n//2+1):
                    for r in range(n-2*ell+1):
                        lhs = lost(p, n, i, ell, r)
                        rhs = sum(reverse(p, n, j, ell, r, weights)
                                  for j, weights in phi.items())
                        check(lhs == rhs, p, n, i, ell, r, lhs, rhs)
                        if ell >= i:
                            check(lhs == 0)
                        cases += 1
    check(saw_negative, "signed elimination not exercised")
    print("Signed boundary identities OK | pair coefficients", cases)


def poly_mul(x, y):
    z = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i+j] += a*b
    return z


def elementary(xs):
    v = [1]
    for x in xs:
        v = poly_mul(v, [1, x])
    return v


def annihilator_dual(base, tangent, factors):
    """Evaluate at base + e*tangent, e squared zero, using exact rationals."""
    a, b = 1, 0
    for root in factors:
        a, b = a*(base-root), b*(base-root)+a*tangent
    check(a == b == 0, base, tangent, a, b)


def recurrence_tests():
    attempts = 0
    for d in range(4, 10):
        alpha = (Q(1), Q(2), Q(1, 2))+(Q(1),)*(d-3)
        lam = elementary(alpha)
        check(lam == lam[::-1])
        for m in range(1, d):
            k = d-m
            # The coincident first and last roots move oppositely.
            # Their total polynomial is stationary to first order.
            upper, lower = alpha[:m], alpha[m:]
            y = elementary(lower)
            dy = [0]+[-a for a in elementary(lower[:-1])]
            D, dD = [1], [0]
            for i in range(1, d+1):
                J = range(1, min(i, k)+1)
                D.append(lam[i]-sum(y[j]*D[i-j] for j in J))
                dD.append(-sum(dy[j]*D[i-j]+y[j]*dD[i-j] for j in J))
            check(D == elementary(upper)+[0]*k)
            check(dD == [0]+elementary(upper[1:])+[0]*k)
            check(y[k]*D[m] == 1 and dy[k]*D[m]+y[k]*dD[m] == 0)
            lists_y = [elementary(r) for r in combinations(alpha, k)]
            lists_x = [elementary([1/x for x in r]) for r in combinations(alpha, m)]
            for j in range(1, k+1):
                annihilator_dual(y[j], dy[j], [e[j] for e in lists_y])
            for i in range(1, m+1):
                a = y[k]*D[m-i]
                da = dy[k]*D[m-i]+y[k]*dD[m-i]
                annihilator_dual(a, da, [e[i] for e in lists_x])
            check(prod(prod(t) for t in combinations(alpha, k)) == 1)
            attempts += d
    for d in range(4, 100):
        h = d*2**d
        eta, b = Q(1, 13), 17
        eps = eta/(1000*d*h)
        delta = eps/(100*(b+1)*d)
        check(2*h*((d-1)*eps+delta/2) < eta/3)
        check(b*delta < eta)
        check(delta < Q(1, d))
        for k in range(1, d):
            check(2*k*(d-k)-(k-1)*(d-k+1)-(k+1)*(d-k-1) == 2)
            check(Q(2, 20*d) < Q(1, 2*k))
    print("Local polynomial tests OK | dual-number evaluations", attempts)


def adaptive_weights():
    # Coordinate 4 means infinite divisibility. It is unchanged by a shift.
    b = ((1, 2, -3, 0), (1, 0, 2, 1), (1, -2, 0, 0), (1, 3, 1, 1))
    model = list(product(range(5), repeat=len(b)))

    def weight(e):
        return sum(x*x for level, row in zip(e, b)
                   for j, x in enumerate(row) if level >= j)

    for e in model:
        W = weight(e)
        diag = 0
        for p, row in enumerate(b):
            for j, x in enumerate(row):
                if j > e[p]:
                    continue
                shifted = list(e)
                if e[p] < 4:
                    shifted[p] -= j
                check(0 <= W-weight(shifted) <= sum(z*z for z in row))
                check(weight(shifted) >= len(b))
                diag += Q(x*x, W)
        check(diag == 1)
    print("Adaptive shifts OK | labels including infinite level", len(model))


def series(numerator, denominator, n):
    check(denominator[0] == 1)
    vals = []
    for j in range(n+1):
        val = numerator[j] if j < len(numerator) else 0
        vals.append(val-sum(denominator[k]*vals[j-k]
                            for k in range(1, min(j+1, len(denominator)))))
    return vals


def cyclic_filter():
    for p in (2, 3, 5, 13):
        for r in range(1, 16):
            for q in (Q(1), Q(1, p)):
                terms = [(-q)**i*p**comb(i, 2)*gauss(p, r, i)
                         for i in range(r+1)]
                check(sum(terms) == prod(1-q*p**i for i in range(r)))
                check(sum(terms) == ((1-q) if r == 1 else 0))

    trials = 0
    for d in range(4, 12):
        for p in (2, 3, 5):
            # At the trivial character (8.1) telescopes after scaling z.
            pars = [p**i for i in range(d)]
            coeff = series(elementary([-Q(x, p) for x in pars]),
                           elementary([-x for x in pars]), 2*d)
            for j in range(1, 2*d+1):
                check(coeff[j] == (1-Q(1, p))*degree(p, (j,)+(0,)*(d-1)))
        # The limiting filter is homogeneous under common rescaling.
        # Omit zeros and clear denominators before testing repeated roots.
        for n in range(1, d+1):
            for beta in [(1,)*n, tuple((-1)**i for i in range(n)),
                         tuple((-1)**i*(i+1) for i in range(n))]:
                data = series([1], elementary([-x for x in beta]), 2*d*d)
                lacunary = data[::d]
                den = elementary([-x**d for x in beta])
                num = poly_mul(lacunary, den)
                check(all(y == 0 for y in num[n:len(lacunary)]), d, beta)
                check(any(lacunary[1:d+1]))
                trials += 1
    print("Cyclic amplifier OK | rational series cases", trials)


def slope_bounds():
    total = 0
    for d in range(4, 14):
        # It suffices numerically to check multiplicities of dimension-one
        # types. Splitting a larger simple into distinct line types only
        # increases the Hom bound and each new multiplicity is at most d/2.
        for mult in partitions(d, d//2):
            for s in product(*(range(n+1) for n in mult)):
                r = sum(s)
                hom = sum(x*(a-x) for a, x in zip(mult, s))
                check(2*hom <= r*(d-r), mult, s)
                if r in (1, d-1):
                    check(hom <= d//2-1)
                total += 1

    # A nonsplit configuration over F_2: two coordinate planes, a diagonal
    # plane and a graph of a Jordan block. Two complementary pairs give
    # semistability over any extension. Check the actual tight locus.
    U = ((1, 0, 0, 0), (0, 1, 0, 0))
    V = ((0, 0, 1, 0), (0, 0, 0, 1))
    I = ((1, 0, 1, 0), (0, 1, 0, 1))
    J = ((1, 0, 1, 1), (0, 1, 0, 1))
    fam = (U, V, I, J)
    check(rank(U+I, 2) == rank(V+J, 2) == 4)
    # Their intersection line, the plane of the paired eigenlines and
    # their span give the three nontrivial tight spaces.
    examples = ((), ((0, 1, 0, 1),), (U[1], V[1]), I+(J[0],), U+V)
    tight = []
    for r in range(5):
        z = 0
        for B in planes(2, 4, r):
            t = sum(r+2-rank(B+v, 2) for v in fam)
            check(t <= 2*r)
            if t == 2*r:
                check(rank(B+examples[r], 2) == r, r, B)
                z += 1
        tight.append(z)
    check(tight == [1, 1, 1, 1, 1], tight)
    # Strict rank-one savings and exact digit accounting.
    for d in range(4, 16):
        for h in (1, d, d*d):
            check(2*h*(d//2-1) <= h*(d-1)-h)
            for a in range(1, h+1):
                end = (2*a,)+(a,)*(d-2)+(0,)
                check(spread_sum(end) == 2*a*(d-1))
    print("Slope and digit bounds OK | multiplicity splits", total,
          "| four-plane tight counts", tight)


def jordan_digits():
    """A chain on which reductions of two planes coalesce and separate."""
    checked = 0
    for p in (2, 3):
        U = ((1, 0, 0, 0), (0, 1, 0, 0))
        V = ((0, 0, 1, 0), (0, 0, 0, 1))
        diag = ((1, 0, 1, 0), (0, 1, 0, 1))
        for a in (1, 2, 4):
            # In each of two column blocks use R = [[t,1],[0,t]].
            # For j <= 2a, L_j in that block has basis (1,t),(0,p^j).
            # Thus the nilpotent part of the graph operator has columns
            # (t,-t^2/p^j),(p^j,-t) in the moving basis.
            t = p**a
            for j in range(2*a+1):
                u = p**j
                z, rem = divmod(t*t, u)
                check(rem == 0)
                graph = ((1, 0, 1+t, -z), (0, 1, u, 1-t))
                fam = (U, V, diag, graph)
                check(rank(U+diag, p) == rank(V+graph, p) == 4)
                # At every internal step the reduced graph is the diagonal.
                check(rank(diag+graph, p) == (2 if 0 < j < 2*a else 3))
                if j < 2*a:
                    # Image of R in each block in this basis has rows
                    # (t,1) and (-z,0), reducing to the first axis.
                    check(z % p == t % p == 0)
                    B = (U[0], V[0])
                    dims = [4-rank(B+member, p) for member in fam]
                    check(dims == [1]*4, p, a, j, dims)
                    # The embedding of the next lattice multiplies coordinate
                    # two by p in each block. Check the induced lists.
                    nxt = (U, V, diag,
                           ((1, 0, 1+t, -z//p), (0, 1, p*u, 1-t)))
                    for before, after, b in zip(fam, nxt, dims):
                        image = tuple((x, 0, y, 0) for x, _, y, _ in after)
                        check(rank(image, p) == b)
                        check(rank(before+image, p) == 2)
                    checked += 1
    print("Canonical digit chains OK | Jordan steps", checked)


def sp_moments():
    count = 0
    for g in range(2, 8):
        d = 2*g
        for j in range(1, d+1):
            for n in range(j+1):
                for a in partitions(n, n, g):
                    rho_c = sum((g-i)*x for i, x in enumerate(a))
                    b = rho_c-sum(a)
                    paired = a+tuple(-x for x in a[::-1])
                    check(spread_sum(paired) == 2*(rho_c+b))
                    if a[0] != j:
                        check(b <= (g-1)*j-1)
                    count += 1
        # Positive even sum on negative x. At -t it is (1+t^(d+1))/(1+t).
        for i in range(-50, 51):
            t = Q(i, 7)
            s = sum(t**j for j in range(d+1))
            check(s >= Q(1, 2))
        for h in range(1, d+1):
            check((g-1)*h == (d-1)*h-g*h)

    # Count self-dual finite symplectic neighbors in the first two types.
    # In p^(-1)L/L an elementary rank r enlargement requires an isotropic
    # r-plane. The inward lattice is its perpendicular modulo p. Lifts of
    # basis rows in the dual quotient form a symmetric matrix after fixing
    # one isotropic lift. Count those symmetric choices directly.
    for g, p in ((2, 2), (2, 3), (3, 2)):
        for r in (1, 2):
            def isotropic(B):
                return all(sum(v[i]*w[g+i]-v[g+i]*w[i] for i in range(g)) % p == 0
                           for v, w in combinations(B, 2))

            iso = sum(isotropic(B) for B in planes(p, 2*g, r))
            sym = sum(all(X[i*r+j] == X[j*r+i] for i in range(r) for j in range(r))
                      for X in product(range(p), repeat=r*r))
            q = Q(1, p)

            def weyl_c(n):
                return prod(sum(q**i for i in range(2*j)) for j in range(1, n+1))

            def weyl_a(n):
                return prod(sum(q**i for i in range(j)) for j in range(1, n+1))

            rho_c = sum(g-i for i in range(r))
            expected = p**(2*rho_c)*weyl_c(g)/(weyl_c(g-r)*weyl_a(r))
            check(iso*sym == expected, g, p, r, iso, sym, expected)
    print("Alternating-form exponents OK | lower partition checks", count,
          "| 6 self-dual neighbor counts")


def dot(x, y):
    return sum(s*t for s, t in zip(x, y))


def matmul(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(dot(r, c) for c in cols) for r in A)


def eye(d, scale=1):
    return tuple(tuple(scale * int(i == j) for j in range(d)) for i in range(d))


def row_hnf(A):
    """Return the common terminal basis and its unimodular row change."""
    d = len(A)
    rows = [v+w for v, w in zip(A, eye(d))]
    for i in range(d):
        for j in range(i+1, d):
            while rows[j][i]:
                t = rows[i][i] // rows[j][i]
                rows[i], rows[j] = rows[j], tuple(
                    x-t*y for x, y in zip(rows[i], rows[j]))
        if rows[i][i] < 0:
            rows[i] = tuple(-x for x in rows[i])
        check(rows[i][i] > 0, "singular lattice")
        for j in range(i):
            t = rows[j][i] // rows[i][i]
            rows[j] = tuple(x-t*y for x, y in zip(rows[j], rows[i]))
    return tuple(v[:d] for v in rows), tuple(v[d:] for v in rows)


def pivot(v, p):
    return next(i for i, z in enumerate(v) if z % p)


def normalize(v, p, q):
    unit = pow(v[pivot(v, p)], -1, q)
    return tuple(unit*z % q for z in v)


@lru_cache(None)
def projective(p, e, d):
    q = p**e
    pts = tuple(a+(1,)+b for i in range(d)
                for a in product(range(0, q, p), repeat=i)
                for b in product(range(q), repeat=d-i-1))
    check(len(pts) == gauss(p, d, 1)*p**((d-1)*(e-1)))
    check(len(set(pts)) == len(pts))
    return pts


def line_basis(v, p, q):
    rows = list(eye(len(v), q))
    rows[pivot(v, p)] = v
    return tuple(rows)


def incidence_checks():
    # Use actual primitive projective points. The rows of I are bit masks.
    # Test I*I on every difference within each last fiber against every row.
    gram_pairs = shifts = 0
    for p, e, d in ((2, 1, 6), (2, 2, 4), (3, 1, 5),
                    (2, 2, 5), (3, 2, 4), (2, 3, 4)):
        pts = projective(p, e, d)
        q = p**e
        masks = [sum(1 << i for i, u in enumerate(pts) if dot(v, u) % q == 0)
                 for v in pts]
        first = {}
        for j, v in enumerate(pts):
            pre = tuple(x % (q//p) for x in v)
            k = first.setdefault(pre, j)
            if j == k:
                continue
            for i, row in enumerate(masks):
                diff = bin(row & masks[j]).count("1") - bin(row & masks[k]).count("1")
                check(diff == q**(d-2) * ((i == j)-(i == k)), p, e, d, i, j, k)
                gram_pairs += 1
        for v in pts:
            Y = line_basis(v, p, q)
            check(determinant(Y) == q**(d-1))
            hnf, change = row_hnf(Y)
            check(matmul(change, Y) == hnf)
            # W is the kernel of the coefficient of the exceptional row.
            j = pivot(v, p)
            R = list(eye(d))
            R[j] = eye(d, q)[j]
            back, _ = row_hnf(matmul(R, Y))
            check(back == eye(d, q))
            for k in range(1, d):
                m = d-k
                size = sum(all(s*t % q == 0 for t in v[:m]) for s in range(q))
                ell = next(i for i in range(e+1) if size == p**i)
                bottom_index = prod(hnf[i][i] for i in range(m, d))
                check(bottom_index*size == p**(e*k))
                # Compute the reverse index from the bottom restriction of
                # the transported column, in the same Hermite basis.
                divisor = q
                for i in range(m, d):
                    divisor = gcd(divisor, change[i][j])
                check(bottom_index*(q//divisor) == p**(e*k))
                check(Q(d*ell-e*k, k*m) ==
                      Q(e*(d-1)-(e*k-ell), m)-Q(e*k-ell, k))
                shifts += 1
    print("Projective incidence OK | Gram differences", gram_pairs,
          "| forward/reverse mark tests", shifts)


def two_step_blocks():
    paths = groups = 0
    largest = 0
    for d, p, e in ((4, 2, 1), (4, 3, 1), (5, 2, 1), (4, 2, 2)):
        q = p**e
        pts = projective(p, e, d)
        bases = [line_basis(v, p, q) for v in pts]
        entries = {}
        for i, A in enumerate(bases):
            for v, B in zip(pts, bases):
                H, U = row_hnf(matmul(B, A))
                check(prod(H[j][j] for j in range(d)) == q**(2*(d-1)))
                check(H != eye(d, H[0][0]), "scalar endpoint")
                terminal = normalize(tuple(row[pivot(v, p)] for row in U), p, q)
                src, dst = entries.setdefault(H, (set(), set()))
                check(i not in src and terminal not in dst, "not a partial permutation")
                src.add(i)
                dst.add(terminal)
        n = sum(len(s) for s, t in entries.values())
        check(n == len(pts)**2)
        largest = max(largest, max(len(s) for s, t in entries.values()))
        groups += len(entries)
        paths += n
    check(largest > 1)
    print("Ramified two-step blocks OK | paths", paths,
          "| spatial endpoints", groups, "| largest collision", largest)


def coprime_transport():
    # Test a genuinely nonidentity action at the other level and its
    # compatibility with incidence. A row uses A^-1 and a column uses A.
    p, e, d = 2, 2, 4
    q = p**e
    A = ((3, 2, 7, 1), (0, 1, 1, 0), (0, 0, 1, 2), (0, 0, 0, 1))
    check(determinant(A) == 3 and 3 % q != 1)
    pts = projective(p, e, d)
    row_map = {normalize(matmul((v,), A)[0], p, q): v for v in pts}
    cols = {w: normalize(tuple(dot(r, w) for r in A), p, q) for w in pts}
    check(len(row_map) == len(pts) == len(set(cols.values())))
    check(any(row_map[v] != v for v in pts))
    for v, w in product(pts, repeat=2):
        check((dot(v, w) % q == 0) == (dot(row_map[v], cols[w]) % q == 0))
    print("Coprime label transport OK | incident and nonincident pairs", len(pts)**2)


def resonance():
    cases = 0
    for d in range(4, 41):
        for e in range(1, 3*d+1):
            ranks = []
            for k in range(1, d):
                zeros = [j for j in range(e+1) if d*j == e*k]
                check(bool(zeros) == (k % (d//gcd(d, e)) == 0))
                if zeros:
                    ell, = zeros
                    check((e-ell)*k == ell*(d-k))
                    ranks.append(k)
                cases += 1
            check(len(ranks) == gcd(d, e)-1)
            check((1 in ranks) == (d == gcd(d, e)))
    for d in range(4, 22):
        for h in range(1, 10):
            e = d*h+1
            check(d*h-e == -1 and 2*h-e < 0)
    for n in range(2, 12):
        for p in (2, 3, 5, 7, 11, 13):
            D = [1] + [gauss(p, n, 1)*p**((n-1)*(j-1)) for j in range(1, 16)]
            new = [sum((-1)**i * comb(n, i) * D[j-i]
                       for i in range(min(n, j)+1)) for j in range(len(D))]
            for j, val in enumerate(D):
                check(sum(new[j-i]*comb(i+n-1, n-1) for i in range(j+1)) == val)
                if p**(n-1) > 2**n-1:
                    check(new[j] > 0)
            if n == 2:
                check(new[1] == p-1)
    print("Cut resonance and level inversion OK | rank tests", cases)


def product_model():
    # Exhaust the tensor product of two independent bases of zero-mean
    # projective functions. Compare the full incidence operator to the
    # block rule, including vanishing outside the opposite stratum.
    checks = 0
    for p in (2, 3):
        q = p*p
        pts = projective(p, 2, 4)
        block = projective(p, 1, 2)
        zero = (0, 0)
        kernels = {a: normalize((-a[1], a[0]), p, p) for a in block}

        def split_pt(v):
            x, w = v[:2], v[2:]
            if any(t % p for t in x) or x == zero:
                return None
            return (normalize(tuple(t//p for t in x), p, p), normalize(w, p, p))

        src = {v: split_pt(v) for v in pts if split_pt(v) is not None}
        dst = {}
        for u in pts:
            t = split_pt(u[2:]+u[:2])
            if t:
                dst[u] = (kernels[t[1]], kernels[t[0]])
        for a, b in product(block[1:], repeat=2):
            def value(pair):
                if pair is None:
                    return 0
                x, w = pair
                return ((x == a)-(x == block[0]))*((w == b)-(w == block[0]))

            sums = Counter()
            vals = {v: value(t) for v, t in src.items()}
            for v, val in vals.items():
                sums[tuple(z % p for z in v)] += val
            check(not any(sums.values()))
            norm = sum(x*x for x in vals.values())
            check(norm > 0 and sum(value(t)**2 for t in dst.values()) == norm)
            for u in pts:
                incidence = sum(c for v, c in vals.items() if dot(v, u) % q == 0)
                check(incidence == q*value(dst.get(u)), p, u, a, b)
                checks += 1
        # Independently compute the incoming column in a basis adapted to
        # the mark and identify its two kernel lines after normalization.
        for v in src:
            H, C = row_hnf(line_basis(v, p, q))
            j = pivot(v, p)
            label = normalize(tuple(z[j] for z in C), p, q)
            check(label in dst)
            for i, part in ((0, 0), (2, 1)):
                X = tuple(tuple(t//p for t in row[i:i+2]) for row in H[i:i+2])
                check(determinant(X) == p)
                # The label's kernel in this basis is p times the old lattice.
                for t in block:
                    in_kernel = dot(t, label[i:i+2]) % (p if i == 0 else q) == 0
                    check(in_kernel == (t == dst[label][part]))
                    check(in_kernel == all(z % p == 0 for z in matmul((t,), X)[0]))
    print("Dimension-four product model OK | full transform entries", checks)


def gauss_checks(p, h):
    """Exact character sums in the prime-power cyclotomic ring."""
    modulus = p**h
    units = [i for i in range(modulus) if i % p]
    if h == 1:
        # Real quadratic character at p = 1 mod 4. Store signs separately.
        squares = {i*i % p for i in units}
        chi = {i: (1 if i in squares else -1, 0) for i in units}
    else:
        # A primitive even character of order p at conductor p^2.
        check(h == 2)
        chi = {i: (1, (pow(i, p-1, modulus)-1) % modulus) for i in units}
    strides = modulus//p

    def red(a):
        return tuple(a[i]-a[(p-1)*strides+i % strides]
                     for i in range((p-1)*strides))

    for t in units:
        check(chi[modulus-t] == chi[t])
        for u in units:
            s, a = chi[t]
            b, c = chi[u]
            check(chi[t*u % modulus] == (s*b, (a+c) % modulus))
    base = [0]*modulus
    for i, (sgn, shift) in chi.items():
        base[(shift+i) % modulus] += sgn
    norm = [0]*modulus
    for i, a in enumerate(base):
        for j, b in enumerate(base):
            norm[(i-j) % modulus] += a*b
    check(red(norm) == (modulus,)+(0,)*((p-1)*strides-1))
    for t in range(modulus):
        values = [0]*modulus
        for i, (sgn, shift) in chi.items():
            values[(shift+t*i) % modulus] += sgn
        expected = [0]*modulus
        if t % p:
            sgn, shift = chi[t]
            for i, a in enumerate(base):
                expected[(i-shift) % modulus] += sgn*a
        check(red(values) == red(expected))


def full_flag_model():
    gauss_checks(13, 1)
    gauss_checks(11, 2)
    trials = 0
    for d, p, h in ((4, 13, 1), (5, 11, 2), (7, 17, 3), (6, 11, 1)):
        q, u = p**(d*h), p**h
        scale = q//u
        check(sum(2*i*h+h for i in range(d)) == d*d*h)
        for j in range(24):
            r = tuple(1+((1+j)*(3+i)) % (p-1)+p*(i+2*j) for i in range(d))
            v = tuple(u**(d-1-i)*x % q for i, x in enumerate(r))
            w = tuple(u**i*pow(x, -1, u) for i, x in enumerate(r))
            A = tuple(tuple((w[i]*v[t]) % q for t in range(d)) for i in range(d))
            check(all(A[i][i] == scale and not any(A[i][:i]) for i in range(d)))
            check(determinant(A) == q**(d-1))
            # Every row of qI is in Y. Identify the coefficient map there.
            H, _ = row_hnf(A)
            for i, line in enumerate(eye(d, q)):
                z = list(line)
                coeff = 0
                for a, row in enumerate(A):
                    c, rem = divmod(z[a], scale)
                    check(rem == 0)
                    z = [x-c*y for x, y in zip(z, row)]
                    coeff += c*w[a]
                check(not any(z) and coeff % q == 0)
            for k in range(1, d):
                check(prod(H[i][i] for i in range(d-k, d)) == scale**k)
                check(all(x % u**k == 0 for x in v[:d-k]))
                check(v[d-k-1] % u**(k+1) != 0)
            trials += 1
    print("Full flag model OK | triangular reversals", trials,
          "| exact Gauss transforms at 13 and 121")


def balanced_digit():
    # In dimension four, four distinct members in complementary pairs.
    U = ((1, 0, 0, 0), (0, 1, 0, 0))
    V = ((0, 0, 1, 0), (0, 0, 0, 1))
    D = (U[0], V[0])
    G = (U[1], V[1])
    tests = 0
    for p in (2, 3, 5):
        fam = (U, V, D, G)
        check(rank(U+V, p) == rank(D+G, p) == 4)
        distinct = {}
        for u in lines(p, 4):
            hit = tuple(i for i, member in enumerate(fam) if rank(member+(u,), p) == 2)
            check(len(hit) <= 2)
            for v in lines(p, 4):
                ann = tuple(i for i, member in enumerate(fam)
                            if all(dot(v, w) % p == 0 for w in member))
                check(len(ann) <= 2)
                if len(set(hit+ann)) == 4:
                    check(len(hit) == len(ann) == 2)
                    check(distinct.setdefault(hit, (u, v)) == (u, v))
                    tests += 1
        check(len(distinct) == 4)
    # Two simple complementary blocks allow many rank-one directions at
    # split primes. At inert primes a commuting image cannot be a line.
    for p, a in ((3, 2), (5, 2), (7, 3), (11, 2)):
        J = ((0, a, 0, 0), (1, 0, 0, 0), (0, 0, 0, a), (0, 0, 1, 0))
        check(matmul(J, J) == eye(4, a))
        for v in lines(p, 4):
            image = tuple(dot(r, v) for r in J)
            check(rank((v, image), p) == 2)
    for d in range(4, 38):
        for k in range(1, d):
            for e in range(1, 14):
                cap = e*(min(k, d-k)-1) - (2*k == d)
                check(2*cap <= e*(d-2)-1)
                for s in range(3, d+1):
                    if d % s == 0:
                        check(2*e*(d//s-1) < e*(d-2))
    print("Strict first digit OK | preserved rank-one directions", tests,
          "| four quadratic nonsplit tests")


def mixed_marginals():
    # On P^3(F_2) take a nonseparable two-prime-coordinate test array
    # with zero sums in both directions. Use two copies for this finite
    # Hilbert space identity. The common norm factor in J is 1/2.
    pts = projective(2, 1, 4)
    n = len(pts)
    I = tuple(tuple(int(dot(u, v) % 2 == 0) for v in pts) for u in pts)
    arr = [[0]*n for _ in range(n)]
    for i in range(1, n):
        for j in range(1, n):
            t = ((5*i*j+7*i+4*j) % 17)-8
            arr[i][j] += t
            arr[i][0] -= t
            arr[0][j] -= t
            arr[0][0] += t
    check(all(sum(r) == 0 for r in arr))
    check(all(sum(c) == 0 for c in zip(*arr)))
    left, right = matmul(I, arr), matmul(arr, I)
    both = matmul(left, I)
    check(both == matmul(I, right))
    for j in range(n):
        check(sum(r[j]**2 for r in both) == 4*sum(r[j]**2 for r in right))
        check(sum(x*x for x in both[j]) == 4*sum(x*x for x in left[j]))
    # Every other summand stays fixed in a p-insertion in the tilted count.
    weights = (2, 3, 4, 5, 6, 7)
    for state in product((0, 1), repeat=len(weights)):
        W = dot(weights, state)
        for j, a in enumerate(weights):
            if state[j]:
                check(W-sum(w*b for i, (w, b) in enumerate(zip(weights, state))
                            if i != j) == a)
    print("Mixed array marginals OK | two orders and all one-coordinate fibers")


def radial_metric():
    # Trace metric on symmetric projections at a(t) H, with exp(t) rational.
    checks = 0
    for n in range(2, 15):
        for j in range(1, n):
            other = n-j
            D = j*other
            direction = [Q(other, n)]*j + [Q(-j, n)]*other
            check(sum(direction) == 0)
            check(dot(direction, direction) == Q(D, n))
            weights = [direction[r]-direction[c]
                       for r in range(j) for c in range(j, n)]
            check(weights == [1]*D)
            for a in (Q(1, 2), Q(1), Q(3)):
                # The squared norm of sym(a E_rc) is a^2/2. Divide the
                # orbit Gram determinant by its value at the origin.
                pieces = [2*(a/2)**2 for _ in weights]
                check(prod(pieces)*2**D == a**(2*D))
                check(all(v*(2/a**2) == 1 for v in pieces))
                checks += 1
            # Conjugation by exp(Dt/2) removes the first derivative.
            for x in (Q(3, 7), Q(0), Q(-2)):
                check(-(x-Q(D, 2))**2 - D*(x-Q(D, 2)) == -x**2+Q(D*D, 4))
    patterns = 0
    for d in range(4, 15):
        for dims in partitions(d):
            if len(dims) < 2:
                continue
            for degrees in product(*(range(x+1) for x in dims)):
                ell = sum(degrees)
                if not 0 < ell < d:
                    continue
                # Test a basis of logarithmic block scalar directions.
                stationary = all(degrees[0]*a == b*dims[0]
                                 for a, b in zip(dims[1:], degrees[1:]))
                check(stationary == all(d*b == ell*a
                                        for a, b in zip(dims, degrees)))
                if stationary:
                    check(all(0 < b < a for a, b in zip(dims, degrees)))
                    check(all(a != 1 for a in dims))
                patterns += 1
    print("Radial weights OK | metric checks", checks,
          "| block multidegrees", patterns)



def growing_supply():
    trials = 0
    for i in range(200):
        a = Q(i, 400)
        b = Q(5, 6)-a/3
        q = Q(2, 3)
        check(q < b < 1)
        check(q*(1+a) < 1 and b-1+q*a < 0)
        check(b-2+2*q > 0 and b-1+q > 0)
        for d in range(4, 17):
            for k in range(1, d):
                check(Q(2, 20*d*d) < Q(1, 2*k*(d-k)))
                trials += 1
    for L in range(1, 15):
        for A in range(3, 30):
            check(Q(2*A*L, 4*L) == Q(A, 2) < A)
    print("Varying cap OK | shift separations", trials)


def main():
    incidence_checks()
    coprime_transport()
    mixed_marginals()
    two_step_blocks()
    resonance()
    product_model()
    full_flag_model()
    balanced_digit()
    radial_metric()
    growing_supply()
    audit_gl()
    audit_flags()
    row_reverse()
    parabolic_lists()
    audit_boundary()
    recurrence_tests()
    adaptive_weights()
    cyclic_filter()
    slope_bounds()
    jordan_digits()
    sp_moments()
    print("PASS. Finite checks only. No analytic or QUE certification.")


if __name__ == "__main__":
    main()
