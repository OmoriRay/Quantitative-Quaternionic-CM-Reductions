"""Finite arithmetic certificates. Run with Python 3.11+ (standard library)."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd, prod
from time import perf_counter


class Rejected(Exception):
    pass


checks = 0


def check(ok, name):
    global checks
    checks += 1
    if not ok:
        raise Rejected(name)


def det(rows):
    n = len(rows)
    return sum((-1)**sum(i > j for i, j in combinations(s, 2))
               * prod(rows[i][j] for i, j in enumerate(s))
               for s in permutations(range(n)))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def norm(x):
    return x[0]*x[3] - x[1]*x[2]


def matrices(fault=""):
    count = 0
    for t, u, s, v in product(range(-4, 5), repeat=4):
        a, b = (0, -u, 1, t), (0, -v, 1, s)
        ab, ba = mul(a, b), mul(b, a)
        n = norm(tuple(x-y for x, y in zip(ab, ba)))
        c = 2*(ab[0]+ab[3])-t*s + (fault == "trace")
        d1, d2 = t*t-4*u, s*s-4*v
        check(4*n == d1*d2-c*c, "trace")
        res = det(((1, -t, u, 0), (0, 1, -t, u),
                   (1, -s, v, 0), (0, 1, -s, v)))
        check(n == (res if fault == "resultant" else -res), "resultant")
        # General leading coefficients and off-diagonal entries.
        a, b = (t, u, s, v), (s+1, v, t-1, u)
        ab, ba = mul(a, b), mul(b, a)
        n = norm(tuple(x-y for x, y in zip(ab, ba)))
        first = (s, v-t, -u)
        second = (t-1, u-s-1, -v)
        res = det((first+(0,), (0,)+first, second+(0,), (0,)+second))
        check(n == (res if fault == "eigenline" else -res), "eigenline")
        # A second pair, with common discriminant -3 up to squares.
        f, g = 1+abs(t), 1+abs(s)
        x = (u, -u*u+u*f-f*f, 1, f-u)
        y = (v, -v*v+v*g-g*g, 1, g-v)
        xy, yx = mul(x, y), mul(y, x)
        m = 3*f*g
        h, rem = divmod(m+2*(xy[0]+xy[3])-f*g, 2)
        check(not rem and norm(tuple(i-j for i, j in zip(xy, yx)))
              == h*(m-h + (fault == "factor")), "factor")
        count += 1
    check(count == 6561, "matrix count")
    print("Matrices: 6561 each of companion, eigenline and common-field pairs")


def series_case(p, ramified, delta, fault):
    # Basis 1,w,pi,w*pi. w^2 = c + d*w is irreducible modulo p.
    # pi^2 = a + b*pi. In the inert case only the first two slots occur.
    c, d = {2: (-1, -1), 3: (-1, 0), 5: (2, 0)}[p]
    a, b = (-2, 2) if delta == 2 else (p, 0)
    zero = (0, 0, 0, 0)
    one = (1, 0, 0, 0)
    w = (0, 1, 0, 0)
    prime = (p, 0, 0, 0)
    pi = (0, 0, 1, 0) if ramified else prime

    def add(x, y, sign=1):
        return tuple(u+sign*v for u, v in zip(x, y))

    def times(x, y):
        u, v, s, t = x
        i, j, k, l = y
        m, n = s*k+c*t*l, s*l+t*k+d*t*l
        return (u*i+c*v*j+a*m, u*j+v*i+d*v*j+a*n,
                u*k+s*i+c*(v*l+t*j)+b*m,
                u*l+v*k+s*j+t*i+d*(v*l+t*j)+b*n)

    def divisible(x, n):
        # (pi^2) = (p) in either ramified ring.
        for i, v in enumerate(x):
            exponent = (n+int(i < 2))//2 if ramified else n
            if Q(v, p**exponent).denominator % p == 0:
                return False
        return True

    # Sparse series modulo X^(p+1), all with zero constant term.
    def compose(f, g):
        power, result = {0: one}, {}
        for k in range(1, p+1):
            nxt = {}
            for i, x in power.items():
                for j, y in g.items():
                    if i+j <= p:
                        nxt[i+j] = add(nxt.get(i+j, zero), times(x, y))
            power = nxt
            if k in f:
                for i, x in power.items():
                    result[i] = add(result.get(i, zero), times(f[k], x))
        return result

    lt = {1: pi, p if ramified else p*p: one}
    P = {1: prime}
    diff = (p-p**p, 0, 0, 0)
    if ramified:
        power = one
        for _ in range(p):
            power = times(power, pi)
        den = add(pi, power, -1)
        # Divide by pi-p^p using its quadratic conjugate and norm.
        conj = (den[0]+b*den[2], 0, -den[2], 0)
        numerator = p if fault == "quotient" else p-p**p
        denominator = times(den, conj)[0]
        P[p] = tuple(Q(numerator*x, denominator) for x in conj)
        check(compose(P, lt) == compose(lt, P) and divisible(P[p], 1)
              and not divisible(P[p], 2), "quotient")
        h = {1: w, p: one}
        wp = one
        for _ in range(p):
            wp = times(wp, w)
        expected = add(times(P[p], add(wp, w, -1)), diff)
    else:
        h, expected = {p: one}, diff

    def obstruction(g):
        left, right = compose(P, g), compose(g, P)
        return add(left.get(p, zero), right.get(p, zero), -1)

    if fault == "degree":
        h[p] = w
    check(obstruction(h) == expected, "degree")
    step = one
    for n in range(1, 7):
        step = times(step, pi)
        actual = obstruction(h)
        check(actual == expected and divisible(actual, n)
              and not divisible(actual, n+1), "propagation")
        lifted = compose({1: prime, p: one} if fault == "propagation" else lt, h)
        for k in range(1, p+1):
            changed = h.copy()
            scale = one if fault == "representative" and k == 1 else step
            changed[k] = add(changed.get(k, zero), times(scale, w))
            check(divisible(add(obstruction(changed), actual, -1), n+1),
                  "representative")
            perturbed = compose(lt, changed)
            check(all(divisible(add(perturbed.get(j, zero), lifted.get(j, zero), -1), n+1)
                      for j in range(1, p+1)), "propagation")
        h = lifted
        expected = times(pi, expected)


def coefficients(fault=""):
    for p in (2, 3, 5):
        for delta in ((3, 2) if p == 2 else (1,)):
            series_case(p, True, delta, fault)
        series_case(p, False, 0, fault)
    print("Exact series through degree p: p=2,3,5; both dyadic differents; depths 1-6")


def multiply(x, y, d):
    # i^2=-43, j^2=-d, ij=-ji
    a, b, c, h = x
    u, v, w, z = y
    return (a*u-43*b*v-d*c*w-43*d*h*z, a*v+b*u+d*(c*z-h*w),
            a*w+c*u+43*(h*v-b*z), a*z+h*u+b*w-c*v)


def gram(basis, d):
    return [[sum(2*a*b*c for a, b, c in zip(x, y, (1, 43, d, 43*d)))
             for y in basis] for x in basis]


def in_order(x, t):
    a, b, c, h = x
    coords = (a-b-42*t*h, 2*b-2*t*h, c-43*h, 86*h)
    return all(i.denominator == 1 for i in coords)


def definite_pair(basis, d, p, t, fault):
    # beta2 = (d+1 + (1-d)i - 2ij)/2, with conductor d+1.
    x = basis[1]
    y = (Q(d+1, 2), Q(1-d, 2), 0, -1)
    check(in_order(y, t), "membership")
    xy, yx = multiply(x, y, d), multiply(y, x, d)
    comm = tuple(u-v for u, v in zip(xy, yx))
    b = 4*xy[0]-4*x[0]*y[0]
    m = 43*(d+1)
    a = (m+b)/2
    n = gram([comm], d)[0][0]/2
    check(4*y[0]**2-2*gram([y], d)[0][0] == -43*(d+1)**2
          and a.denominator == 1 and 0 < a < m and n % p == 0
          and p <= m-1 and n == a*(m-a+(fault == "definite")), "definite")
    if d == 30:
        check((m, b, a, n) == (1333, 1247, 1290, 55470), "d=30")


def orders(fault=""):
    roots = {2: 16, 3: 13, 5: 9, 7: 6, 30: 20, 70: 4, 42: 1, 105: 14}
    total = 0
    for db, moving in ((6, 5), (10, 7), (14, 3), (15, 7)):
        for p in [moving] + [l for l in (2, 3, 5, 7) if db % l == 0]:
            div = int(p == moving)
            d = p*db if div else db//p
            t = roots[d] + (fault == "root")
            check((t*t+d) % 43 == 0, "root")
            # Every prime dividing d is inert in Q(sqrt(-43)).
            for l in (2, 3, 5, 7):
                if d % l == 0:
                    check(all((i*i-i+11) % l for i in range(l)), "Hilbert")
            basis = [(1, 0, 0, 0), (Q(1, 2), Q(1, 2), 0, 0),
                     (0, 0, 1, 0), (Q(t, 2), Q(t, 86), Q(1, 2), Q(1, 86))]
            for x, y in product(basis, repeat=2):
                check(in_order(multiply(x, y, d), t), "closure")
            check(det(gram(basis, d)) == d*d, "maximal order")
            if div:
                definite_pair(basis, d, p, t, fault)
            for r in range(6):
                scale = p**(r + (fault == "index"))
                lat = basis[:2]+[tuple(scale*x for x in w) for w in basis[2:]]
                g = gram(lat, d)
                check(det(g) == (d*p**(2*r))**2, "index")
                exponent = 2*r+div + (fault == "minor")
                for a, b in product(combinations(range(4), 3), repeat=2):
                    minor = det([[g[i][j] for j in b] for i in a])
                    check(minor % p**exponent == 0, "minor")
                if p != 2:
                    check(det([row[:3] for row in g[:3]]) % p**(2*r+div+1),
                          "sharpness")
                total += 1
    print(f"Definite maximal orders: {total} lattices, all mixed 3-minors and volumes")


def corrections(fault=""):
    for l, chi, n in product((2, 3, 5, 7, 11, 13), (-1, 0, 1), range(1, 13)):
        exact = Q((1-chi)*(l**n-1), (l-chi)*(l-1)*l**(n-1))
        steps = sum(Q(1-chi, (l-chi)*l**k) for k in range(n))
        check(exact == steps + (fault == "sum"), "sum")
        check(0 <= exact <= Q(2, l-1) - (fault == "bound"), "bound")
    print("Nakkajima-Taguchi: 216 exact prime-power corrections")


def squarefree_sigma(f):
    result = 1
    l = 2
    while l*l <= f:
        if f % l == 0:
            result *= l+1
            f //= l
        l += 1
    return result*(f+1) if f > 1 else result


def batch(fault=""):
    s = 2*3*5*7
    # Exact sieve and first moment, compared with a divisor-by-divisor count.
    for y in (128, 512, 2048, 8192):
        sigma = [0]*(2*y+1)
        for d in range(1, 2*y+1):
            for k in range(d, 2*y+1, d):
                sigma[k] += d
        mu = [0]*(2*y+1)
        mu[1] = 1
        for d in range(1, 2*y+1):
            for k in range(2*d, 2*y+1, d):
                mu[k] -= mu[d]
        count = sum(mu[a]*mu[b]*(2*y//(a*a*b)-(y-1)//(a*a*b))
                    for a in range(1, 2*y+1) if a*a <= 2*y and gcd(a, s) == 1
                    for b in range(1, s+1) if s % b == 0)
        pool = [f for f in range(y, 2*y+1) if gcd(f, s) == 1 and mu[f]]
        check(len(pool) == count + (fault == "sieve"), "sieve")
        check(sum(Q(sigma[f], f) for f in range(y, 2*y+1))
              == sum(Q(2*y//d-(y-1)//d, d) for d in range(1, 2*y+1)),
              "moment")
        kept = sum(sigma[f] <= 64*f for f in pool)
        check(8*kept >= y, "retention")
        selected = {f for f in pool if 11*sigma[f] <= (12+(fault == "cutoff"))*f}
        reference = {f for f in pool if 11*squarefree_sigma(f) <= 12*f}
        check(0 < len(selected) < len(pool) and selected == reference, "cutoff")
        print(f"Cutoff 12/11: {len(selected)} of {len(pool)} retained")
        print(f"Batch Y={y}: retained fraction {Q(kept, y)} of Y")


def main():
    start = perf_counter()
    tests = [(matrices, ("trace", "resultant", "eigenline", "factor")),
             (coefficients, ("quotient", "propagation", "degree", "representative")),
             (orders, ("root", "index", "minor", "definite")),
             (corrections, ("sum", "bound")), (batch, ("sieve", "cutoff"))]
    caught = assertions = 0
    for test, mutations in tests:
        before = checks
        test()
        assertions += checks - before
        for fault in mutations:
            try:
                test(fault)
            except Rejected as exc:
                if str(exc) != fault:
                    raise
                caught += 1
            else:
                raise AssertionError("Undetected mutation: " + fault)
    print(f"PASS: {assertions} baseline assertions, {caught} mutations rejected in {perf_counter()-start:.3f}s")


if __name__ == "__main__":
    main()
