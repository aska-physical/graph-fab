/* Standalone C11 verifier. Only the header carries free input parameters. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __int128 Int;

static void check(bool success)
{
    if (!success) {
        puts("REJECT");
        exit(1);
    }
}

static Int add(Int a, Int b)
{
    Int result;
    check(!__builtin_add_overflow(a, b, &result));
    return result;
}

static Int sub(Int a, Int b)
{
    Int result;
    check(!__builtin_sub_overflow(a, b, &result));
    return result;
}

static Int mul(Int a, Int b)
{
    Int result;
    check(!__builtin_mul_overflow(a, b, &result));
    return result;
}

static Int square(Int a) { return mul(a, a); }
static Int fourth(Int a) { return square(square(a)); }

static Int gcd(Int a, Int b)
{
    check(a >= 0 && b > 0);
    while (b) {
        Int r = a % b;
        a = b;
        b = r;
    }
    return a;
}

/* A token consumes its leading space, except at the start of a line.
   Compare computed claims as bytes, never convert a submitted large integer. */
static unsigned char input[4097];
static size_t pos, size;

static void take(unsigned char ch)
{
    check(pos < size && input[pos] == ch);
    ++pos;
}

static void separator(void)
{
    if (pos && input[pos-1] != '\n') take(' ');
}

static void label(const char *s)
{
    separator();
    while (*s) take((unsigned char)*s++);
}

static void endline(void) { take('\n'); }

static void digits(Int n)
{
    char buf[40];
    size_t len = 0;
    if (n < 0) {
        take('-');
        n = sub(0, n);
    }
    do {
        buf[len++] = (char)('0' + n % 10);
        n /= 10;
    } while (n);
    while (len) take((unsigned char)buf[--len]);
}

static void number(Int n)
{
    separator();
    digits(n);
}

static void fraction(Int n, Int d)
{
    Int g = gcd(n, d);
    number(n / g);
    if (d != g) {
        take('/');
        digits(d / g);
    }
}

static Int parameter(Int minimum)
{
    separator();
    size_t start = pos;
    Int result = 0;
    while (pos < size && input[pos] >= '0' && input[pos] <= '9') {
        result = add(mul(result, 10), input[pos++] - '0');
        check(result <= 1000);
    }
    check(pos > start && result >= minimum);
    check(pos == start+1 || input[start] != '0');
    return result;
}

/* The torus is a rotation system. At each atom the three neighbors are
   listed in cyclic order, which distinguishes faces from arbitrary cycles. */
enum { SIDE = 4, CELLS = SIDE * SIDE, ATOMS = 2 * CELLS };
typedef struct { int row[ATOMS][3]; } Honeycomb;

static int site(int x, int y, int s)
{
    return 2 * ((x + SIDE) % SIDE + SIDE * ((y + SIDE) % SIDE)) + s;
}

static int slot(const Honeycomb *g, int u, int v)
{
    for (int k = 0; k < 3; ++k)
        if (g->row[u][k] == v) return k;
    return -1;
}

typedef struct {
    Int det[2], trace5;
    int rank, negative;
} Spectrum;

/* The inversion exchanging the two sites of the central bond commutes
   with A. In each parity sector the 16 even sites represent all 32 sites.
   Compute the spectrum invariants for scale*A + shift*I by Newton sums. */
static Spectrum spectrum(const Honeycomb *g, Int scale, Int shift)
{
    Spectrum out = {0};
    int mate[CELLS];
    for (int i = 0; i < CELLS; ++i)
        mate[i] = site(-(i % SIDE), -(i / SIDE), 1);

    for (int sign = -1; sign <= 1; sign += 2) {
        Int m[CELLS][CELLS], power[CELLS][CELLS] = {{0}};
        for (int i = 0; i < CELLS; ++i) {
            power[i][i] = 1;
            for (int j = 0; j < CELLS; ++j) {
                int same = slot(g, 2*i, 2*j) >= 0;
                int cross = slot(g, 2*i, mate[j]) >= 0;
                check(same == (slot(g, mate[i], mate[j]) >= 0));
                check(cross == (slot(g, mate[i], 2*j) >= 0));
                m[i][j] = add(mul(scale, same + sign*cross), i == j ? shift : 0);
            }
        }

        /* det(tI + M) has only real roots. Ignoring zero coefficients,
           its sign changes count negative eigenvalues exactly. The last
           nonzero coefficient index is the rank, by diagonalizability. */
        Int trace[CELLS+1] = {0}, e[CELLS+1] = {1};
        int previous = 1, rank = 0;
        for (int k = 1; k <= CELLS; ++k) {
            Int next[CELLS][CELLS] = {{0}};
            for (int i = 0; i < CELLS; ++i)
                for (int j = 0; j < CELLS; ++j)
                    if (m[i][j] != 0)
                        for (int l = 0; l < CELLS; ++l)
                            next[i][l] = add(next[i][l], mul(m[i][j], power[j][l]));
            memcpy(power, next, sizeof power);
            for (int i = 0; i < CELLS; ++i)
                trace[k] = add(trace[k], power[i][i]);
            Int sum = 0;
            for (int j = 1; j <= k; ++j) {
                Int term = mul(e[k-j], trace[j]);
                sum = j % 2 ? add(sum, term) : sub(sum, term);
            }
            check(sum % k == 0);
            e[k] = sum / k;
            if (e[k] != 0) {
                int current = e[k] > 0 ? 1 : -1;
                out.negative += current != previous;
                previous = current;
                rank = k;
            }
        }
        out.rank += rank;
        /* The shifted determinant can exceed 128 bits. Keep its factors. */
        out.det[sign > 0] = e[CELLS];
        out.trace5 = add(out.trace5, trace[5]);
    }
    return out;
}

static void graph_row(const Honeycomb *g, const char *name)
{
    bool seen[ATOMS][ATOMS] = {{false}}, pentagon[ATOMS] = {false};
    int rings[4][7], sizes[4], odd = 0;
    int darts = 0, bad = 0, residual = 0, faces = 0, count[8] = {0};

    bool reached[ATOMS] = {true};
    int queue[ATOMS] = {0}, tail = 1;
    for (int i = 0; i < tail; ++i) {
        for (int k = 0; k < 3; ++k) {
            int v = g->row[queue[i]][k];
            check(v >= 0 && v < ATOMS);
            if (!reached[v]) {
                queue[tail++] = v;
                reached[v] = true;
            }
        }
    }
    check(tail == ATOMS);

    /* In sorted dart order, the first unseen dart starts its oriented
       face at its least vertex and puts the faces in lexicographic order. */
    for (int u = 0; u < ATOMS; ++u) {
        for (int v = 0; v < ATOMS; ++v) {
            if (slot(g, u, v) < 0) continue;
            check(u != v && slot(g, v, u) >= 0);
            ++darts;
            bad += u % 2 == v % 2;
            int entry = (u % 2 ? -1 : 1) + (v % 2 ? -1 : 1);
            residual += entry*entry;
            if (seen[u][v]) continue;
            int a = u, b = v, ring[7], n = 0;
            bool vertex[ATOMS] = {false};
            do {
                check(n < 7 && !seen[a][b] && !vertex[a]);
                seen[a][b] = vertex[a] = true;
                ring[n++] = a;
                int k = slot(g, b, a);
                check(k >= 0);
                a = b;
                b = g->row[a][(k+1) % 3];
            } while (a != u || b != v);
            check(n >= 5);
            ++faces;
            ++count[n];
            if (n == 5) {
                for (int j = 0; j < n; ++j) {
                    check(!pentagon[ring[j]]);
                    pentagon[ring[j]] = true;
                }
            }
            if (n % 2) {
                check(odd < 4);
                memcpy(rings[odd], ring, n * sizeof *ring);
                sizes[odd++] = n;
            }
        }
    }
    check(darts == 3*ATOMS);
    /* Every disjoint pentagon forces one uncut edge. Parity attains it. */
    check(bad == 2*count[5]);
    Spectrum q = spectrum(g, 1, 3), a = spectrum(g, 1, 0);
    check(q.negative == 0 && q.rank == ATOMS - (bad == 0));
    check((a.trace5 == 0) == (bad == 0));
    label(name);
    number(ATOMS); number(darts/2); number(faces); number(ATOMS - darts/2 + faces);
    for (int i = 5; i <= 7; ++i) number(count[i]);
    number(bad == 0); number(bad/2); number(residual);
    number(q.rank); number(mul(q.det[0], q.det[1]));
    number(mul(a.det[0], a.det[1])); number(a.trace5);
    endline();
    for (int i = 0; i < odd; ++i) {
        label("ring");
        for (int j = 0; j < sizes[i]; ++j) number(rings[i][j]);
        endline();
    }
}

static void graph(void)
{
    /* Real and imaginary parts in units 1/2 and sqrt(3)/2, respectively. */
    int x = -1, y = 1, u = -1, v = -1;
    int a = (x*x + 3*y*y)/4, b = (x*u + 3*y*v)/2, c = (u*u + 3*v*v)/4;
    label("bloch");
    fraction(add(square(2+x+u), mul(3, square(y+v))), 4);
    number(a); number(b); number(c); fraction(4*a*c-b*b, 4);
    number(2*(3-1-1)); endline();

    Honeycomb g;
    for (int i = 0; i < ATOMS; ++i) {
        int x = (i/2) % SIDE, y = (i/2) / SIDE, s = i % 2, d = 2*s - 1;
        g.row[i][0] = site(x, y, 1-s);
        g.row[i][1] = site(x+d, y, 1-s);
        g.row[i][2] = site(x, y+d, 1-s);
    }
    int left = g.row[0][1], right = g.row[1][1];
    label("switch"); number(0); number(1); number(left); number(right); endline();
    graph_row(&g, "pristine");

    /* Exchange opposite wings, reversing the two central cyclic orders. */
    int i = slot(&g, left, 0), j = slot(&g, right, 1);
    check(i >= 0 && j >= 0);
    g.row[left][i] = 1;
    g.row[right][j] = 0;
    g.row[0][1] = g.row[0][2];
    g.row[1][1] = g.row[1][2];
    g.row[0][2] = right;
    g.row[1][2] = left;
    graph_row(&g, "rotated");

    label("sturm");
    for (int d = 12; d >= 11; --d) {
        Spectrum shifted = spectrum(&g, d, 3*d - 1);
        check(shifted.rank == ATOMS && shifted.negative == 12-d);
        number(d); number(shifted.negative);
    }
    endline();
}

/* 333/106 < pi < 355/113. See the alternating-series proof in THEORY.md. */
enum { PL = 333, QL = 106, PU = 355, QU = 113 };

static void tube(void)
{
    Int n = parameter(1);
    Int m = parameter(0);
    endline();
    check(m <= n);
    Int x = add(mul(2, n), m), y = add(mul(2, m), n);
    Int s4 = add(square(x), mul(3, square(m)));
    check(s4 % 4 == 0);
    Int s = s4 / 4, d = gcd(x, y), u = y/d, v = x/d;
    Int cells = add(mul(m, u), mul(n, v));
    check(gcd(u, v) == 1 && mul(cells, d) == mul(2, s));
    label("diameter2"); number(s);
    fraction(mul(s, square(QU)), square(PU));
    fraction(mul(s, square(QL)), square(PL));
    endline();
    label("geometry"); fraction(square(x), s4);
    number(d); number(u); number(sub(0, v)); number(cells); endline();

    Int delta = sub(n, m), r = delta % 3;
    bool metal = r == 0;
    check(y % 3 == r && x % 3 == (3-r) % 3);
    label("valleys"); number(r); number((3-r) % 3);
    number(metal); number(delta == 0);
    if (metal) {
        number(0); number(0);
    } else {
        Int q = add(delta / 3, r == 2);
        fraction(2, add(add(1, mul(6, q)), mul(2, m)));
        fraction(4*PU, mul(3*QU, n));
    }
    endline();

    Int p2 = square(mul(delta, mul(x, y)));
    label("curvature");
    fraction(p2, mul(s4, square(s)));
    if (metal) {
        Int denom = mul(64, mul(fourth(s), s));
        fraction(p2, denom);
        fraction(p2, mul(16, denom));
    } else {
        label("na"); label("na");
    }
    endline();
}

typedef struct {
    Int length, width, da, dz, h, foundation, ea, ez, ga, gz, crack, cap;
} Plate;

static Int mode_test(Int j, Int a, Int c)
{
    return sub(mul(a, square(mul(j, add(j, 1)))), c);
}

typedef struct { Int num, den; } ReducedLoad;

static ReducedLoad onset(const Plate *p, Int dx, Int dy, Int modulus, Int k)
{
    Int l2 = square(p->length), w2 = square(p->width);
    Int a = mul(dx, square(w2)), b = mul(mul(2, p->h), mul(w2, l2));
    Int c = mul(add(dy, k), square(l2));
    Int lo = 0, hi = 1;
    while (mode_test(hi, a, c) < 0) hi = mul(hi, 2);
    while (sub(hi, lo) > 1) {
        Int mid = add(hi, lo) / 2;
        if (mode_test(mid, a, c) < 0) lo = mid;
        else hi = mid;
    }
    Int j2 = square(hi);
    Int num = add(mul(add(mul(a, j2), b), j2), c);
    Int den = mul(j2, mul(l2, square(w2)));
    Int ln = mul(num, square(PL)), ld = mul(den, square(QL));
    Int un = mul(num, square(PU)), ud = mul(den, square(QU));
    label(k ? "wrinkle" : "buckle");
    number(hi); number(1); number(mode_test(hi, a, c) == 0);
    fraction(num, den); fraction(ln, ld); fraction(un, ud);
    fraction(ln, mul(ld, modulus)); fraction(un, mul(ud, modulus));
    endline();
    return (ReducedLoad){num, den};
}

/* Largest integer with square <= 10^8 * n/d, by cross-products. */
static Int grid_root(Int n, Int d)
{
    Int target = mul(100000000, n);
    Int a = 0, b = 1;
    while (mul(square(b), d) <= target) b = mul(2, b);
    while (sub(b, a) > 1) {
        Int mid = add(a, b)/2;
        if (mul(square(mid), d) <= target) a = mid;
        else b = mid;
    }
    return a;
}

static void cleavage(const Plate *p, ReducedLoad load, Int modulus, Int energy, const char *name,
                     Int retained, Int shielding)
{
    /* Energy retention = retained / 16, geometry factor = shielding / 4. */
    Int g = mul(retained, mul(modulus, energy));
    Int d = mul(square(shielding), p->crack);
    Int low = grid_root(mul(g, QU), mul(d, PU));
    Int high = add(1, grid_root(mul(g, QL), mul(d, PL)));
    Int t = mul(square(shielding), square(p->cap));
    Int ln = mul(g, QU), ld = mul(t, PU), un = mul(g, QL), ud = mul(t, PL);
    label(name); fraction(retained, 16); fraction(shielding, 4);
    fraction(retained, square(shielding)); fraction(g, d);
    fraction(low, 10000); fraction(high, 10000);
    fraction(low, mul(10000, modulus)); fraction(high, mul(10000, modulus));
    fraction(ln, ld); fraction(un, ud);
    label(mul(p->crack, ud) >= un ? "crack" :
          mul(p->crack, ld) <= ln ? "cap" : "overlap");
    Int cap = mul(p->cap, 10000);
    Int base = mul(load.num, 10000);
    fraction(mul(mul(low < cap ? low : cap, load.den), square(QU)), mul(base, square(PU)));
    fraction(mul(mul(high < cap ? high : cap, load.den), square(QL)), mul(base, square(PL)));
    endline();
}

static void plate(void)
{
    Plate p;
    p.length = parameter(1);
    p.width = parameter(1);
    p.da = parameter(1);
    p.dz = parameter(1);
    p.h = parameter(1);
    p.foundation = parameter(1);
    p.ea = parameter(1);
    p.ez = parameter(1);
    p.ga = parameter(1);
    p.gz = parameter(1);
    p.crack = parameter(1);
    p.cap = parameter(1);
    endline();
    for (int z = 0; z <= 1; ++z) {
        Int dx = z ? p.dz : p.da, dy = z ? p.da : p.dz;
        Int modulus = z ? p.ez : p.ea, energy = z ? p.gz : p.ga;
        label(z ? "zigzag" : "armchair"); endline();
        onset(&p, dx, dy, modulus, 0);
        ReducedLoad load = onset(&p, dx, dy, modulus, p.foundation);
        cleavage(&p, load, modulus, energy, "reference", 16, 4);
        cleavage(&p, load, modulus, energy, "exposed", 9, 4);
        cleavage(&p, load, modulus, energy, "neutral", 9, 3);
        cleavage(&p, load, modulus, energy, "shielded", 9, 2);
    }
}

int main(int argc, char **argv)
{
    (void)argv;
    check(argc == 1);
    size = fread(input, 1, sizeof input, stdin);
    check(size && size < sizeof input && !ferror(stdin));
    label("graphene-v1");
    check(pos+1 < size);
    switch (input[pos+1]) {
    case 't': label("tube"); tube(); break;
    case 'p': label("plate"); plate(); break;
    case 's': label("sheet"); endline(); graph(); break;
    default: check(false);
    }
    check(pos == size);
    puts("ACCEPT");
    return 0;
}
