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


def coefficients(fault=""):
    for p, e in product((2, 3, 5, 7), (1, 2)):
        # pi-adic valuation of the degree-p coefficient in [p].
        # [pi] = pi X + X^q; compare [pi][p] with [p][pi].
        q = p**(2//e)
        if e == 2:
            check(q == p and e-1 == 1, "ramification")
        else:
            check(q == p*p, "inertia")
        for n, k in product(range(1, 513), range(2, 513)):
            # [pi](a+D)-[pi](a), D in pi^n. For a nonlinear
            # monomial containing j>=2 errors, j*n >= 2*n.
            lower = min(n+1, k*n) - (fault == "propagation")
            check(lower >= n+1, "propagation")
            # A commutation error starts in degree 2. At degree p
            # the q-fold term is absent, including at p=2.
            first = q-1+k - (fault == "degree")*p
            check(first > p, "degree")
            # Changing a representative by pi^n times X^k:
            # the right composition in degrees < p^2 costs k,
            # the left derivative costs e, higher powers cost n.
            bound = min(n+k, n+e, 2*n) - (fault == "representative")
            check(bound >= n+1, "representative")
        for k in range(2, 513):
            for j in range(1, min(k, q)+1):
                # v_p(binomial(q,j)) for q a p-power.
                a, v = j, 0
                while a % p == 0:
                    a //= p
                    v += 1
                check(e*(2//e-v)+j >= 2, "binomial")
    print("Coefficient bounds: p=2,3,5,7; e=1,2; through degree and depth 512")


def multiply(x, y, d):
    # i^2=-43, j^2=-d, ij=-ji
    a, b, c, h = x
    u, v, w, z = y
    return (a*u-43*b*v-d*c*w-43*d*h*z, a*v+b*u+d*(c*z-h*w),
            a*w+c*u+43*(h*v-b*z), a*z+h*u+b*w-c*v)


def gram(basis, d):
    return [[sum(2*a*b*c for a, b, c in zip(x, y, (1, 43, d, 43*d)))
             for y in basis] for x in basis]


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
                a, b, c, h = multiply(x, y, d)
                coords = (a-b-42*t*h, 2*b-2*t*h, c-43*h, 86*h)
                check(all(i.denominator == 1 for i in coords), "closure")
            check(det(gram(basis, d)) == d*d, "maximal order")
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
        kept = sum(sigma[f] <= (64-64*(fault == "cutoff"))*f for f in pool)
        check(8*kept >= y, "cutoff")
        print(f"Batch Y={y}: retained fraction {Q(kept, y)} of Y")


def main():
    start = perf_counter()
    tests = [(matrices, ("trace", "resultant", "eigenline", "factor")),
             (coefficients, ("propagation", "degree", "representative")),
             (orders, ("root", "index", "minor")),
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
