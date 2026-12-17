"""Generate and verify canonical exact graphene certificates. See THEORY.md."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt
import sys


PI_LO, PI_HI = Q(333, 106), Q(355, 113)
LIMIT = 4096


def require(condition):
    if not condition:
        raise ValueError("invalid certificate or failed invariant")


def check_pi():
    # Machin's identity, with alternating partial sums bracketing each atan.
    def series(x, terms):
        return sum(Q((-1)**j, (2*j + 1) * x**(2*j + 1)) for j in range(terms))

    low = 16 * series(5, 4) - 4 * series(239, 3)
    high = 16 * series(5, 5) - 4 * series(239, 2)
    require(PI_LO < low < high < PI_HI)


def row(*values):
    return " ".join(map(str, values)) + "\n"


def tube(n, m):
    require(1 <= n <= 1000 and 0 <= m <= n)
    norm = n*n + n*m + m*m
    x, y = 2*n + m, n + 2*m
    divisor = gcd(x, y)
    u, v = y // divisor, -x // divisor
    cells = m*u - n*v
    require(x*u + y*v == 0 and gcd(u, v) == 1 and cells*divisor == 2*norm)
    cos2 = Q(x*x, 4*norm)
    cos3sq = cos2 * (4*cos2 - 3)**2
    require(cos3sq == Q(((n-m)*x*y)**2, 4*norm**3))

    # At the two simple zeros of 1 + z + w, the seam phase is a cube root.
    left, right = (n+2*m) % 3, (2*n+m) % 3
    metallic = int(left == right == 0)
    require(metallic == int((n-m) % 3 == 0))
    if metallic:
        lower = upper = 0
        curvature = cos3sq / (16 * norm**2)
        doubled = Q(((2*n-2*m)*(2*x)*(2*y))**2, 64*(4*norm)**5)
        require(16*doubled == curvature and (curvature == 0) == (n == m))
    else:
        # n-m = 3q ± 1. Bounds are for the full ideal gap in hopping units.
        q = (n-m+1) // 3
        require(abs(n-m-3*q) == 1)
        lower, upper = Q(2, 1+6*q+2*m), 4*PI_HI/(3*n)
        require(0 < lower < upper)
        curvature = doubled = "na"
    return (row("diameter2", norm, norm/PI_HI**2, norm/PI_LO**2)
            + row("geometry", cos2, divisor, u, v, cells)
            + row("valleys", left, right, metallic, int(n == m), lower, upper)
            + row("curvature", cos3sq, curvature, doubled))


def honeycomb():
    def site(x, y, s):
        return 2 * (x % 4 + 4 * (y % 4)) + s

    rotations = []
    for y in range(4):
        for x in range(4):
            rotations.append([site(x, y, 1), site(x-1, y, 1), site(x, y-1, 1)])
            rotations.append([site(x, y, 0), site(x+1, y, 0), site(x, y+1, 0)])
    return rotations


def rotate_bond(pristine):
    graph = [r.copy() for r in pristine]
    u, v = 0, 1
    a, b = graph[u][1], graph[v][1]
    for center, other, old, new in ((u, v, a, b), (v, u, b, a)):
        graph[old][graph[old].index(center)] = other
        graph[center] = [other, graph[center][2], new]
    return graph, row("switch", u, v, a, b)


def faces(graph):
    darts = {(u, v) for u, ring in enumerate(graph) for v in ring}
    require(len(darts) == 3*len(graph) and all(
        u != v and (v, u) in darts for u, v in darts))
    cycles = []
    while darts:
        start = min(darts)
        u, v = start
        face = []
        while True:
            require((u, v) in darts and u not in face)
            face.append(u)
            darts.remove((u, v))
            u, v = v, graph[v][(graph[v].index(u)+1) % 3]
            if (u, v) == start:
                break
        cycles.append(face)
    return cycles


def minors(matrix, *, pivot=False):
    """Bareiss leading minors. With row exchanges only the determinant is used."""
    a = [r.copy() for r in matrix]
    n = len(a)
    values = [1]
    sign = 1
    for k in range(n):
        if not a[k][k] and pivot:
            i = next(i for i in range(k+1, n) if a[i][k])
            a[k], a[i] = a[i], a[k]
            sign = -sign
        p = a[k][k]
        require(p != 0 or k == n-1)
        for i in range(k+1, n):
            for j in range(k+1, n):
                value, rem = divmod(p*a[i][j] - a[i][k]*a[k][j], values[-1])
                require(rem == 0)
                a[i][j] = value
        values.append(p)
    values[-1] *= sign
    return values


def inspect(name, graph):
    vertices = range(len(graph))
    reached = {0}
    while True:
        extended = reached.union(*(graph[v] for v in reached))
        if reached == extended:
            break
        reached = extended
    require(len(reached) == len(graph))
    cycles = faces(graph)
    counts = Counter(map(len, cycles))
    require(set(counts) <= {5, 6, 7})
    odd = [f for f in cycles if len(f) % 2]
    edges = sum(map(len, graph)) // 2
    chi = len(graph) - edges + len(cycles)
    # Two disjoint pentagons lower-bound the cost of any two-coloring.
    pent = [v for f in cycles if len(f) == 5 for v in f]
    cost = sum(u % 2 == v % 2 for u in vertices for v in graph[u] if u < v)
    require(len(set(pent)) == len(pent) and cost == counts[5] and chi == 0)

    adjacency = [[int(v in graph[u]) for v in vertices] for u in vertices]
    bonds = edge_list(graph)
    q = [[sum((u in e)*(v in e) for e in bonds)
          for v in vertices] for u in vertices]
    require(all(q[u][v] == adjacency[u][v] + 3*(u == v)
                for u in vertices for v in vertices))
    leading = minors(q)
    rank = len(graph) - (leading[-1] == 0)
    require(all(x > 0 for x in leading[:-1]) and leading[-1] >= 0)
    require((rank < len(graph)) == (cost == 0))
    det_a = minors(adjacency, pivot=True)[-1]
    walks = adjacency
    for _ in range(4):
        walks = [[sum(walks[w][v] for w in graph[u]) for v in vertices]
                 for u in vertices]
    trace5 = sum(walks[u][u] for u in vertices)
    require((trace5 == 0) == (cost == 0))
    result = row(name, len(graph), edges, len(cycles), chi, counts[5], counts[6],
                 counts[7], int(cost == 0), cost, 8*cost, rank, leading[-1], det_a, trace5)
    return result, sorted(odd), q


def edge_list(graph):
    return [(u, v) for u, ring in enumerate(graph) for v in ring if u < v]


def bloch():
    # Write Eisenstein integers as a + b*omega with omega² = -1-omega.
    z, w = (0, 1), (-1, -1)

    def norm(a, b):
        return a*a - a*b + b*b

    def slope(x, y):
        return norm(x*z[0] + y*w[0], x*z[1] + y*w[1])

    node = norm(1+z[0]+w[0], z[1]+w[1])
    a, c = slope(1, 0), slope(0, 1)
    b = slope(1, 1) - a - c
    det = a*c - Q(b*b, 4)
    # An anisotropic hopping control. The triangle bound is attained at (-1,-1).
    hopping = (3, 1, 1)
    gap = 2 * (2*max(hopping) - sum(hopping))
    require(node == 0 and det > 0 and gap > 0)
    return row("bloch", node, a, b, c, det, gap)


def sheet():
    pristine = honeycomb()
    rotated, switch = rotate_bond(pristine)
    require(len(set(edge_list(pristine)) ^ set(edge_list(rotated))) == 4)
    first, even, _ = inspect("pristine", pristine)
    second, odd, q = inspect("rotated", rotated)
    require(not even and sorted(map(len, odd)) == [5, 5, 7, 7])
    shifts = []
    for scale in (12, 11):
        leading = minors([[scale*t - (i == j) for j, t in enumerate(r)]
                          for i, r in enumerate(q)])
        require(leading[-1] != 0)
        shifts.extend((scale, sum(x*y < 0 for x, y in zip(leading, leading[1:]))))
    require(shifts[1::2] == [0, 1])
    return (bloch() + switch + first + second + "".join(row("ring", *f) for f in odd)
            + row("sturm", *shifts))


def onset(label, length, width, dx, dy, h, foundation, modulus):
    # At transverse half-wave 1 the reduced load is a*j² + b + c/j².
    a = Q(dx, length**2)
    b = Q(2*h, width**2)
    c = Q((dy+foundation)*length**2, width**4)
    j = 1
    while a*(j*(j+1))**2 < c:
        j += 1
    value = a*j*j + b + c/(j*j)
    tied = int(a*(j*(j+1))**2 == c)
    low, high = PI_LO**2 * value, PI_HI**2 * value
    return row(label, j, 1, tied, value, low, high, low/modulus, high/modulus), (low, high)


def cleavage(label, modulus, energy, crack, cap, retention, factor, wrinkle):
    # Mode I, with a finite pre-crack. The fracture model is independent of Q.
    ratio2 = retention / factor**2
    scaled = modulus * energy * ratio2 / crack
    s_lo = Q(isqrt(10**8 * scaled // PI_HI), 10**4)
    s_hi = Q(1 + isqrt(10**8 * scaled // PI_LO), 10**4)
    require(s_lo**2 * PI_HI <= scaled <= s_hi**2 * PI_LO)
    c_lo = scaled * crack / (PI_HI * cap**2)
    c_hi = scaled * crack / (PI_LO * cap**2)
    first = "crack" if crack >= c_hi else "cap" if crack <= c_lo else "overlap"
    # Compare separate peak tests at tension/compression amplitude ratio r.
    r_lo = min(cap, s_lo) / wrinkle[1]
    r_hi = min(cap, s_hi) / wrinkle[0]
    return row(label, retention, factor, ratio2, scaled, s_lo, s_hi,
               s_lo/modulus, s_hi/modulus, c_lo, c_hi, first, r_lo, r_hi)


def plate(length, width, da, dz, h, foundation, ea, ez, ga, gz, crack, cap):
    result = ""
    for axis, dx, dy, modulus, energy in (("armchair", da, dz, ea, ga),
                                         ("zigzag", dz, da, ez, gz)):
        result += row(axis)
        free, _ = onset("buckle", length, width, dx, dy, h, 0, modulus)
        supported, bounds = onset("wrinkle", length, width, dx, dy, h, foundation, modulus)
        result += free + supported
        for label, retention, factor in (
            ("reference", Q(1), Q(1)), ("exposed", Q(9, 16), Q(1)),
            ("neutral", Q(9, 16), Q(3, 4)), ("shielded", Q(9, 16), Q(1, 2))
        ):
            result += cleavage(label, modulus, energy, crack, cap, retention, factor, bounds)
    return result


def generate(kind, *params):
    require(kind in ("tube", "sheet", "plate"))
    require(len(params) == {"tube": 2, "sheet": 0, "plate": 12}[kind])
    require(all(type(v) is int and (kind == "tube" or 1 <= v <= 1000) for v in params))
    check_pi()
    payload = {"tube": tube, "sheet": sheet, "plate": plate}[kind](*params)
    return (row("graphene-v1", kind, *params) + payload).encode("ascii")


def from_fields(fields):
    require(1 <= len(fields) <= 13)
    require(all(1 <= len(t) <= 4 and t.isascii() and t.isdecimal()
                and str(int(t)) == t for t in fields[1:]))
    return generate(fields[0], *map(int, fields[1:]))


def verify(data):
    if type(data) is not bytes or not 0 < len(data) <= LIMIT:
        return False
    try:
        header = data.partition(b"\n")[0].decode("ascii").split(" ")
        return header[0] == "graphene-v1" and data == from_fields(header[1:])
    except ValueError:
        return False


def main(args):
    if args == ["verify"]:
        if verify(sys.stdin.buffer.read(LIMIT+1)):
            print("ACCEPT")
            return 0
    else:
        try:
            sys.stdout.buffer.write(from_fields(args))
            return 0
        except ValueError:
            pass
    print("REJECT")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
