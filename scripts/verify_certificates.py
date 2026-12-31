"""Finite arithmetic certificates. Run with Python 3.11+ (standard library)."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod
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
        # Divide by pi-pi^p using its quadratic conjugate and norm.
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


def order_basis(d, t):
    check((t*t+d) % 43 == 0, "root")
    basis = [(1, 0, 0, 0), (Q(1, 2), Q(1, 2), 0, 0),
             (0, 0, 1, 0), (Q(t, 2), Q(t, 86), Q(1, 2), Q(1, 86))]
    for x, y in product(basis, repeat=2):
        check(in_order(multiply(x, y, d), t), "closure")
    check(det(gram(basis, d)) == d*d, "maximal order")
    return basis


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
            # Every prime dividing d is inert in Q(sqrt(-43)).
            for l in (2, 3, 5, 7):
                if d % l == 0:
                    check(all((i*i-i+11) % l for i in range(l)), "Hilbert")
            basis = order_basis(d, t)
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


def cross_fields(fault=""):
    db, p, y = 6, 37, 7
    d = db*p
    basis = order_basis(d, 6)
    for l in (2, 3, p):
        check(all((i*i-i+11) % l for i in range(l)), "Hilbert")

    def generator(a, c, disc, f):
        # Primitive coordinates modulo Z give the full intersection order.
        x = tuple(a*u+c*v for u, v in zip(basis[1], basis[2]))
        rad = disc if disc % 4 == 1 else disc//4
        check((disc == rad or (disc == 4*rad and rad % 4 in (2, 3)))
              and all(q == l for l, q in prime_powers(-rad)), "fundamental")
        delta = 4*x[0]**2-2*gram([x], d)[0][0]
        check(gcd(a, c) == gcd(f, db) == 1 and y <= f <= 2*y < p
              and delta == disc*f*f and pow(disc, (p-1)//2, p) == p-1, "exact order")
        return x, delta

    # Both fields are inert at p. Test (length) and (general) without logs.
    pairs = [((12, -5, -168, 13), (29, -2, -235, 13)),
             ((1, -1, -19, 7), (46, -9, -964, 13)),
             ((94, -11, -2884, 13), (39, 10, -3147, 7))]
    for depth, (left, right) in enumerate(pairs, 1):
        x, delta1 = generator(*left)
        z, delta2 = generator(*right)
        xz, zx = multiply(x, z, d), multiply(z, x, d)
        comm = tuple(u-v for u, v in zip(xz, zx))
        n = gram([comm], d)[0][0]/2
        b = 4*(xz[0]-x[0]*z[0])
        product_disc = delta1*(delta1 if fault == "cross" else delta2)
        check(left[2] != right[2] and 4*n == product_disc-b*b
              and n > 0 and n % d == 0, "cross")
        # z belongs to Z_p[x] + p^k R iff the coordinate determinant vanishes mod p^k.
        minor = det((left[:2], right[:2]))
        check(minor % p**(depth-1) == 0 and minor % p**depth != 0, "filtration")
        power = dict(prime_powers(int(n)))[p]
        check(power == p**(2*depth-1+(fault == "length"))
              and p**(2*depth) <= p*n/db <= (n/db)**2, "length")
        # Model two contacts with a common center, in units of log p.
        contacts = [(7, 7*depth, left[3]), (11, 11*(depth+1), right[3])]
        common = min(Q(value, 1 if fault == "normalize" else m)
                     for m, value, f in contacts)
        check(common == depth and p**depth <= n/db
              and n <= 4*abs(left[2]*right[2])*y**4, "normalize")
        # T = 4m + 1. Compare the two exceptional inequalities exactly.
        slope = 2 if fault == "threshold" else 4
        check(sum(p**value > (2*f)**(slope*m+1) for m, value, f in contacts) <= 1,
              "threshold")
    print("Cross-field orders: p=37, exact inert depths 1,2,3 and normalized bounds")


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


def reduced_forms(discriminant):
    # Primitive positive forms, with one representative on each boundary.
    count = 0
    for a in range(1, isqrt(-discriminant//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b-discriminant, 4*a)
            if rem or c < a or gcd(a, b, c) != 1:
                continue
            if b < 0 and (abs(b) == a or a == c):
                continue
            count += 1
    return count


def prime_powers(n):
    p = 2
    while p*p <= n:
        power = 1
        while n % p == 0:
            power *= p
            n //= p
        if power > 1:
            yield p, power
        p += 1
    if n > 1:
        yield n, n


def class_numbers(fault=""):
    for d in (-3, -4, -7, -8, -15, -20, -23):
        h = reduced_forms(d)
        for f in range(1, 49):
            units = {-3: 3, -4: 2}.get(d, 1) if f > 1 else 1
            expected = Q(h, 1 if fault == "units" else units)
            for p, power in prime_powers(f):
                if d % p == 0:
                    chi = 0
                elif p == 2:
                    chi = 1 if d % 8 == 1 else -1
                else:
                    chi = 1 if pow(d, (p-1)//2, p) == 1 else -1
                expected *= (p-chi)*(1 if fault == "powers" else power//p)
            check(expected == reduced_forms(d*f*f),
                  "units" if fault == "units" else "powers")
    print("Ring class numbers: 336 primitive form counts, including repeated factors")


def tails(fault=""):
    s, limit = 6, 8192
    # Independent parametrization a = t*u^2*v^3, t | s, v squarefree outside S.
    possible = set()
    for t in (1, 2, 3, 6):
        for v in range(1, limit+1):
            if t*v**3 > limit:
                break
            if gcd(v, s) != 1 or any(v % (i*i) == 0 for i in range(2, isqrt(v)+1)):
                continue
            for u in range(1, isqrt(limit//(t*v**3))+1):
                possible.add(t*u*u*v**3)
    parts = {}
    for f in range(1, limit+1):
        a = prod(q for p, q in prime_powers(f)
                 if s % p == 0 or (q > p and fault != "split"))
        b = f//a
        check(a in possible and gcd(a*s, b) == 1 and
              all(q == p for p, q in prime_powers(b)), "split")
        parts[f] = a
    check(set(parts.values()) == possible, "coverage")
    # Sum_{u>x} 1/u^2 <= 2/x and sum_v v^(-3/2) <= 3.
    # Thus the full reciprocal tail is <= 6*tau(s)/sqrt(L).
    previous = sum(Q(1, a) for a in possible)
    for root in (1, 2, 4, 8, 16, 32, 64):
        cutoff = root*root
        tail = sum(Q(1, a) for a in possible if a > cutoff)
        check(0 < tail < previous and tail <= Q(24, root), "tail decay")
        previous = tail
        for y in (256, 1024, 4096):
            actual = sum(parts[f] > cutoff for f in range(y, 2*y+1))
            # A number divisible by a may have a larger full part.
            bound = sum(2*y//(a*a if fault == "tail" else a)
                        for a in possible if a > cutoff)
            check(actual <= bound <= 2*y*tail, "tail")
    print("Conductor tails: exact decompositions through 8192, seven cutoffs")


def ramified_indices(fault=""):
    # R = W + W*theta, theta^2=p, W unramified quadratic.
    # O = Z_p[theta]. Test invertibility by the reduced norm.
    for p, c, d, depth in ((2, -1, -1, 4), (3, -1, 0, 2), (5, 2, 0, 2)):
        for r in range(1, depth+1):
            residues = range(p**r)
            norms = [x*x+d*x*y-c*y*y for x, y in product(residues, repeat=2)]
            units = sum((a-p*b) % p != 0 for a, b in product(norms, repeat=2))
            subunits = sum((x*x-p*y*y) % p != 0
                           for x, y in product(residues, repeat=2))
            index = p**(2*r) + (0 if fault == "ramified" else p**(2*r-1))
            check(units == subunits*index, "ramified")
    print("Ramified division indices: p=2,3,5 including four dyadic levels")


def complex_boxes(fault=""):
    # w=i, center 2i. Coordinates are (d,c,b+2c,a-2d).
    # Count the dyadic layers by exact squared-distance comparisons.
    reference = {4: [120, 28, 8], 16: [1360, 304, 48, 28, 28]}
    scale = 8 if fault == "radius" else 4
    for y in (4, 16, 64, 256):
        layers = [0]*y.bit_length()
        radius = isqrt(2*y)
        for c, d in product(range(-radius, radius+1), repeat=2):
            n = c*c+d*d
            if not 0 < n <= 2*y:
                continue
            for h in range(-isqrt(n), isqrt(n)+1):
                width = isqrt(n-h*h)
                for k in range(-width, width+1):
                    if not y <= norm((2*d+h, k-2*c, c, d)) <= 2*y:
                        continue
                    dist = h*h+k*k
                    for j in range(len(layers)):
                        if dist*scale**j > n:
                            break
                        layers[j] += 1
        if y in reference:
            check(layers == reference[y], "radius")
        for j, count in enumerate(layers):
            side = 2*(radius//2**j)+1
            bound = (2*radius+1)**2*side**2
            main_term = Q(y*y, 4**j)
            check(count <= bound <= 32*y+256*main_term, "box volume")
            check(count <= (0 if fault == "box" else 32*y)+256*main_term, "box")
        # Deep layers contain exactly the matrices with u*i=2i.
        exact = sum(y <= 2*(c*c+d*d) <= 2*y
                    for c, d in product(range(-radius, radius+1), repeat=2))
        check(layers[-1] == exact > 0, "deep layer")
        total = Q(sum(layers), 1 if fault == "layers" else y)
        check(total <= 32*len(layers)+Q(1024*y, 3) <= 400*y, "layers")
    print("Complex boxes: four scales, exact dyadic layers and normalized sums")


def match_size(rows):
    # Reachable sets of occupied right vertices, allowing skipped rows.
    states = {0}
    for row in rows:
        states |= {used | bit for used in states for bit in row if not used & bit}
    return max(used.bit_count() for used in states)


def hall(fault=""):
    count = 0
    for left, right in ((3, 3), (4, 2), (2, 0)):
        for masks in product(range(1 << right), repeat=left):
            rows = [{1 << j for j in range(right) if m & (1 << j)} for m in masks]
            # Testing only the full left side can miss a deficient subset.
            sizes = (0, left) if fault == "deficiency" else range(left+1)
            deficiency = max(len(u)-len(set().union(*u))
                             for k in sizes for u in combinations(rows, k))
            check(match_size(rows)+deficiency == left, "deficiency")
            dummy = {1 << (right+j) for j in range(deficiency-(fault == "dummy"))}
            check(match_size([row | dummy for row in rows]) == left, "dummy")
            count += 1
    print(f"Hall: {count} exhaustive graphs, maximum matching and dummy vertices")


def family_hall(fault=""):
    # a_i and b_i have just w_i. Separate maximum sizes cannot be added.
    for n in range(1, 6):
        block = [{1 << i} for i in range(n)]
        separate = 2*match_size(block)
        joint = separate if fault == "union" else match_size(block+block)
        check(separate == 2*n and joint == n, "union")

    # Two F-places of degrees 1 and 2 over one prime. In Galois E of degree
    # 12 all six v have degree 2, giving two and four extensions respectively.
    # Entries model one contact per row at v, with cap 3 and height floor 1.
    fields = ("a", "b")
    rows = list(product(fields, range(1, 4)))
    a1, a2, a3, b1, b2, b3 = rows
    low = {a3}
    places = {1: ({a1: 8, b2: 3}, {b2: 7} if fault == "fiber" else {a1: 8, b2: 3}),
              2: ({b1: 9, a2: 3, b3: 3}, {a2: 3, b3: 3})*2}
    weights = {1: Q(1, 3), 2: Q(2, 3)}
    local_weight = Q(2, 6 if fault == "weights" else 12)
    edges = {row: set() for row in rows}
    exceptional, bounds = {}, {}
    combine = max if fault == "mass" else sum
    for w, extensions in places.items():
        exceptional[w] = set()
        bounds[w] = 0
        for contacts in extensions:
            for row, value in contacts.items():
                edges[row].add(1 if fault == "prime" else w)
                if value > 3:
                    exceptional[w].add(row)
            masses = [sum(min(value, 3) for (k, f), value in contacts.items() if k == field)
                      for field in fields]
            bounds[w] += weights[w]*combine(masses)/len(extensions)
        check(len(exceptional[w]) <= 1, "fiber")
    check(match_size(edges.values()) == 2, "prime")
    deficient = 0
    for size in range(1, len(rows)+1):
        for subset in combinations(rows, size):
            neighbors = set().union(*(edges[row] for row in subset))
            if len(neighbors) >= size:
                continue
            deficient += 1
            removed = set().union(*(exceptional[w] for w in neighbors))
            kept = set(subset)-low if fault == "residual" else set(subset)-low-removed
            check(len(kept) >= size-len(neighbors)-len(low), "deletion")
            # Compute the residual uncapped mass independently with local degrees.
            terms = [value for w in neighbors for contacts in places[w]
                     for row, value in contacts.items() if row in kept]
            total = local_weight*sum(terms)
            check(len(kept) <= total and all(value <= 3 for value in terms), "residual")
            check(total <= sum(bounds[w] for w in neighbors),
                  "weights" if fault == "weights" else "mass")
    print(f"Joint Hall: five shared-neighbor graphs, {deficient} deficient subsets with weights")


def main():
    start = perf_counter()
    tests = [(matrices, ("trace", "resultant", "eigenline", "factor")),
             (coefficients, ("quotient", "propagation", "degree", "representative")),
             (orders, ("root", "index", "minor", "definite")),
             (cross_fields, ("cross", "length", "normalize", "threshold")),
             (corrections, ("sum", "bound")), (batch, ("sieve", "cutoff")),
             (class_numbers, ("units", "powers")), (tails, ("split", "tail")),
             (ramified_indices, ("ramified",)), (complex_boxes, ("box", "layers", "radius")),
             (hall, ("deficiency", "dummy")),
             (family_hall, ("union", "fiber", "prime", "residual", "weights", "mass"))]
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
