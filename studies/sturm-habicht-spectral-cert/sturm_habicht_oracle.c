/*
 * Standalone ISO C11 exact-Q Sturm-Habicht, Hermite, Descartes, and Sylvester
 * spectral interval certifier for graph-fab.
 *
 * Properties:
 *   - Strictly ISO C11 (-std=c11 -Wall -Wextra -Werror -pedantic)
 *   - Zero floating-point types or operations, zero <math.h>
 *   - Zero dynamic allocation (no malloc/calloc/realloc/free)
 *   - Cross-checks all 83 benchmark cases across 4 independent exact-Q oracles:
 *       1. Faddeev-LeVerrier + Cayley-Hamilton + Sturm-Habicht + Hankel minors
 *       2. Symmetric Bunch-Kaufman block-LDL^T Sylvester congruence + P*M*P^T check
 *       3. Shifted Descartes rule of signs on p(t + a), p(t + b), p(t)
 *       4. Hermite window localizer L_n = H_n((t - a)(b - t)) inertia check
 *   - Produces byte-identical canonical ASCII certificates and SHA-256 digests
 *     to sturm_habicht.py.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_DIM 16
#define MAX_DEG 16
#define MAX_MOMENTS (2 * MAX_DIM + 2)
#define MAX_LIMBS 160
#define MAX_CERT_BYTES 131072
#define MAX_DEC_BUF 2048

#define LCG_MULT UINT64_C(6364136223846793005)
#define LCG_INC  UINT64_C(1442695040888963407)
#define LCG_SEED UINT64_C(20261214)

static void fail_closed(const char *code, const char *detail) {
    (void)fputs("CERT_ERROR ", stderr);
    (void)fputs(code, stderr);
    (void)fputs(": ", stderr);
    (void)fputs(detail, stderr);
    (void)fputc('\n', stderr);
    exit(2);
}

static void require_cert(bool cond, const char *code, const char *detail) {
    if (!cond) {
        fail_closed(code, detail);
    }
}

/* ==========================================================================
 * Exact multi-precision signed integer (base 2^32, fixed static capacity)
 * ========================================================================== */

typedef struct {
    int sign; /* -1, 0, or +1 */
    size_t len;
    uint32_t d[MAX_LIMBS];
} BigInt;

static void bi_zero(BigInt *a) {
    a->sign = 0;
    a->len = 0;
}

static void bi_norm(BigInt *a) {
    while (a->len > 0 && a->d[a->len - 1] == 0U) {
        a->len--;
    }
    if (a->len == 0) {
        a->sign = 0;
    }
}

static void bi_copy(BigInt *dst, const BigInt *src) {
    dst->sign = src->sign;
    dst->len = src->len;
    if (src->len > 0) {
        memcpy(dst->d, src->d, src->len * sizeof(uint32_t));
    }
}

static void bi_from_u64(BigInt *a, uint64_t v) {
    if (v == 0U) {
        bi_zero(a);
        return;
    }
    a->sign = 1;
    a->d[0] = (uint32_t)(v & UINT64_C(0xFFFFFFFF));
    if (v >> 32) {
        a->d[1] = (uint32_t)(v >> 32);
        a->len = 2;
    } else {
        a->len = 1;
    }
}

static void bi_from_i64(BigInt *a, int64_t v) {
    if (v == 0) {
        bi_zero(a);
        return;
    }
    uint64_t mag;
    if (v < 0) {
        mag = (uint64_t)(-(v + 1)) + UINT64_C(1);
        bi_from_u64(a, mag);
        a->sign = -1;
    } else {
        bi_from_u64(a, (uint64_t)v);
    }
}

static void bi_neg(BigInt *a) {
    if (a->sign != 0) {
        a->sign = -a->sign;
    }
}

static bool bi_is_zero(const BigInt *a) {
    return a->sign == 0;
}

static bool bi_is_one(const BigInt *a) {
    return a->sign == 1 && a->len == 1 && a->d[0] == 1U;
}

static int bi_cmp_abs(const BigInt *a, const BigInt *b) {
    if (a->len != b->len) {
        return (a->len < b->len) ? -1 : 1;
    }
    for (size_t i = a->len; i-- > 0;) {
        if (a->d[i] != b->d[i]) {
            return (a->d[i] < b->d[i]) ? -1 : 1;
        }
    }
    return 0;
}

static int bi_cmp(const BigInt *a, const BigInt *b) {
    if (a->sign != b->sign) {
        return (a->sign < b->sign) ? -1 : 1;
    }
    if (a->sign == 0) {
        return 0;
    }
    int c = bi_cmp_abs(a, b);
    return (a->sign > 0) ? c : -c;
}

static void bi_add_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    size_t n = (a->len > b->len) ? a->len : b->len;
    uint32_t res[MAX_LIMBS + 1];
    uint64_t carry = 0U;
    for (size_t i = 0; i < n; i++) {
        uint64_t av = (i < a->len) ? (uint64_t)a->d[i] : UINT64_C(0);
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : UINT64_C(0);
        uint64_t sum = av + bv + carry;
        res[i] = (uint32_t)(sum & UINT64_C(0xFFFFFFFF));
        carry = sum >> 32;
    }
    if (carry != 0U) {
        require_cert(n < MAX_LIMBS, "BIGINT_OVERFLOW", "overflow in bi_add_abs");
        res[n++] = (uint32_t)carry;
    }
    out->len = n;
    out->sign = (n > 0) ? 1 : 0;
    if (n > 0) {
        memcpy(out->d, res, n * sizeof(uint32_t));
    }
    bi_norm(out);
}

/* Assumes |a| >= |b| */
static void bi_sub_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    uint32_t res[MAX_LIMBS];
    uint64_t borrow = 0U;
    for (size_t i = 0; i < a->len; i++) {
        uint64_t av = (uint64_t)a->d[i];
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : UINT64_C(0);
        uint64_t sub = bv + borrow;
        if (av >= sub) {
            res[i] = (uint32_t)(av - sub);
            borrow = 0U;
        } else {
            res[i] = (uint32_t)((UINT64_C(1) << 32) + av - sub);
            borrow = 1U;
        }
    }
    require_cert(borrow == 0U, "BIGINT_SUB_UNDERFLOW", "bi_sub_abs precondition violated");
    out->len = a->len;
    out->sign = (a->len > 0) ? 1 : 0;
    if (a->len > 0) {
        memcpy(out->d, res, a->len * sizeof(uint32_t));
    }
    bi_norm(out);
}

static void bi_add(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0) {
        bi_copy(out, b);
        return;
    }
    if (b->sign == 0) {
        bi_copy(out, a);
        return;
    }
    if (a->sign == b->sign) {
        int s = a->sign;
        bi_add_abs(out, a, b);
        if (out->len > 0) {
            out->sign = s;
        }
        return;
    }
    int c = bi_cmp_abs(a, b);
    if (c == 0) {
        bi_zero(out);
    } else if (c > 0) {
        int s = a->sign;
        bi_sub_abs(out, a, b);
        out->sign = s;
    } else {
        int s = b->sign;
        bi_sub_abs(out, b, a);
        out->sign = s;
    }
}

static void bi_mul(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0 || b->sign == 0) {
        bi_zero(out);
        return;
    }
    uint32_t prod[2 * MAX_LIMBS];
    size_t max_len = a->len + b->len;
    memset(prod, 0, max_len * sizeof(uint32_t));
    for (size_t i = 0; i < a->len; i++) {
        uint64_t ai = (uint64_t)a->d[i];
        uint64_t carry = 0U;
        for (size_t j = 0; j < b->len; j++) {
            uint64_t cur = (uint64_t)prod[i + j] + ai * (uint64_t)b->d[j] + carry;
            prod[i + j] = (uint32_t)(cur & UINT64_C(0xFFFFFFFF));
            carry = cur >> 32;
        }
        prod[i + b->len] = (uint32_t)carry;
    }
    while (max_len > 0 && prod[max_len - 1] == 0U) {
        max_len--;
    }
    require_cert(max_len <= MAX_LIMBS, "BIGINT_MUL_OVERFLOW", "product exceeds MAX_LIMBS");
    out->sign = (max_len == 0) ? 0 : (a->sign * b->sign);
    out->len = max_len;
    if (max_len > 0) {
        memcpy(out->d, prod, max_len * sizeof(uint32_t));
    }
}

static void bi_shr_bits(BigInt *a, size_t bits) {
    if (a->sign == 0 || bits == 0) {
        return;
    }
    size_t wshift = bits / 32U;
    size_t bshift = bits % 32U;
    if (wshift >= a->len) {
        bi_zero(a);
        return;
    }
    size_t new_len = a->len - wshift;
    if (bshift == 0U) {
        for (size_t i = 0; i < new_len; i++) {
            a->d[i] = a->d[i + wshift];
        }
    } else {
        for (size_t i = 0; i < new_len; i++) {
            uint32_t lo = a->d[i + wshift] >> bshift;
            uint32_t hi = (i + wshift + 1 < a->len) ? (a->d[i + wshift + 1] << (32U - bshift)) : 0U;
            a->d[i] = lo | hi;
        }
    }
    a->len = new_len;
    bi_norm(a);
}

static void bi_shl_bits(BigInt *a, size_t bits) {
    if (a->sign == 0 || bits == 0) {
        return;
    }
    size_t wshift = bits / 32U;
    size_t bshift = bits % 32U;
    size_t new_len = a->len + wshift + (bshift > 0U ? 1U : 0U);
    require_cert(new_len <= MAX_LIMBS + 1, "BIGINT_SHL_OVERFLOW", "shift exceeds MAX_LIMBS");
    uint32_t tmp[MAX_LIMBS + 1];
    memset(tmp, 0, new_len * sizeof(uint32_t));
    if (bshift == 0U) {
        for (size_t i = 0; i < a->len; i++) {
            tmp[i + wshift] = a->d[i];
        }
    } else {
        uint32_t carry = 0U;
        for (size_t i = 0; i < a->len; i++) {
            tmp[i + wshift] = (a->d[i] << bshift) | carry;
            carry = a->d[i] >> (32U - bshift);
        }
        tmp[a->len + wshift] = carry;
    }
    while (new_len > 0 && tmp[new_len - 1] == 0U) {
        new_len--;
    }
    require_cert(new_len <= MAX_LIMBS, "BIGINT_SHL_OVERFLOW", "shifted value exceeds MAX_LIMBS");
    a->len = new_len;
    if (new_len > 0) {
        memcpy(a->d, tmp, new_len * sizeof(uint32_t));
    } else {
        a->sign = 0;
    }
}

static size_t ctz_u32(uint32_t x) {
    size_t c = 0;
    while ((x & 1U) == 0U) {
        x >>= 1;
        c++;
    }
    return c;
}

static size_t clz_u32(uint32_t x) {
    size_t c = 0;
    while ((x & UINT32_C(0x80000000)) == 0U) {
        x <<= 1;
        c++;
    }
    return c;
}

static size_t bi_ctz(const BigInt *a) {
    size_t limbs = 0;
    while (limbs < a->len && a->d[limbs] == 0U) {
        limbs++;
    }
    require_cert(limbs < a->len, "BIGINT_CTZ_ZERO", "ctz on zero");
    return limbs * 32U + ctz_u32(a->d[limbs]);
}

/* Stein's binary GCD on |a| and |b| (zero division needed) */
static void bi_gcd_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0) {
        bi_copy(out, b);
        if (out->sign < 0) out->sign = 1;
        return;
    }
    if (b->sign == 0) {
        bi_copy(out, a);
        if (out->sign < 0) out->sign = 1;
        return;
    }
    BigInt u, v;
    bi_copy(&u, a);
    bi_copy(&v, b);
    u.sign = 1;
    v.sign = 1;

    size_t ku = bi_ctz(&u);
    size_t kv = bi_ctz(&v);
    size_t k = (ku < kv) ? ku : kv;
    bi_shr_bits(&u, ku);
    bi_shr_bits(&v, kv);

    for (;;) {
        int cmp = bi_cmp_abs(&u, &v);
        if (cmp == 0) {
            break;
        }
        if (cmp > 0) {
            bi_sub_abs(&u, &u, &v);
            bi_shr_bits(&u, bi_ctz(&u));
        } else {
            bi_sub_abs(&v, &v, &u);
            bi_shr_bits(&v, bi_ctz(&v));
        }
    }
    bi_shl_bits(&u, k);
    bi_copy(out, &u);
}

/* Single-limb division: a = q * d + r, returns r */
static uint32_t bi_divmod_u32(BigInt *q_out, const BigInt *a, uint32_t d) {
    require_cert(d != 0U, "BIGINT_DIV_ZERO", "division by zero u32");
    if (a->sign == 0) {
        if (q_out != NULL) bi_zero(q_out);
        return 0U;
    }
    uint32_t qbuf[MAX_LIMBS];
    uint64_t rem = 0U;
    for (size_t i = a->len; i-- > 0;) {
        uint64_t cur = (rem << 32) | (uint64_t)a->d[i];
        qbuf[i] = (uint32_t)(cur / (uint64_t)d);
        rem = cur % (uint64_t)d;
    }
    if (q_out != NULL) {
        q_out->sign = a->sign;
        q_out->len = a->len;
        memcpy(q_out->d, qbuf, a->len * sizeof(uint32_t));
        bi_norm(q_out);
    }
    return (uint32_t)rem;
}

/* Knuth Algorithm D unsigned division: |a| = q * |b| + r, 0 <= r < |b| */
static void bi_divmod_abs(BigInt *q_out, BigInt *r_out, const BigInt *a, const BigInt *b) {
    require_cert(b->sign != 0, "BIGINT_DIV_ZERO", "division by zero BigInt");
    int cmp = bi_cmp_abs(a, b);
    if (cmp < 0) {
        if (r_out != NULL) {
            bi_copy(r_out, a);
            if (r_out->sign < 0) r_out->sign = 1;
        }
        if (q_out != NULL) bi_zero(q_out);
        return;
    }
    if (cmp == 0) {
        if (q_out != NULL) bi_from_u64(q_out, 1U);
        if (r_out != NULL) bi_zero(r_out);
        return;
    }
    if (b->len == 1) {
        BigInt qtmp;
        uint32_t r = bi_divmod_u32(&qtmp, a, b->d[0]);
        if (q_out != NULL) {
            bi_copy(q_out, &qtmp);
            if (q_out->sign < 0) q_out->sign = 1;
        }
        if (r_out != NULL) {
            bi_from_u64(r_out, (uint64_t)r);
        }
        return;
    }

    size_t n = a->len;
    size_t m = b->len;
    size_t s = clz_u32(b->d[m - 1]);

    uint32_t u[MAX_LIMBS + 1];
    uint32_t v[MAX_LIMBS];
    uint32_t q[MAX_LIMBS];
    memset(u, 0, (n + 1) * sizeof(uint32_t));
    memset(v, 0, m * sizeof(uint32_t));
    memset(q, 0, (n - m + 1) * sizeof(uint32_t));

    if (s == 0U) {
        memcpy(u, a->d, n * sizeof(uint32_t));
        u[n] = 0U;
        memcpy(v, b->d, m * sizeof(uint32_t));
    } else {
        uint32_t carry = 0U;
        for (size_t i = 0; i < n; i++) {
            u[i] = (a->d[i] << s) | carry;
            carry = a->d[i] >> (32U - s);
        }
        u[n] = carry;
        carry = 0U;
        for (size_t i = 0; i < m; i++) {
            v[i] = (b->d[i] << s) | carry;
            carry = b->d[i] >> (32U - s);
        }
    }

    uint64_t vm1 = (uint64_t)v[m - 1];
    uint64_t vm2 = (uint64_t)v[m - 2];
    const uint64_t base = UINT64_C(1) << 32;

    for (size_t j = n - m + 1; j-- > 0;) {
        uint64_t top = ((uint64_t)u[j + m] << 32) | (uint64_t)u[j + m - 1];
        uint64_t qhat = top / vm1;
        uint64_t rhat = top % vm1;
        while (qhat >= base || (qhat * vm2 > (rhat << 32) + (uint64_t)u[j + m - 2])) {
            qhat--;
            rhat += vm1;
            if (rhat >= base) {
                break;
            }
        }

        /* Multiply and subtract: u[j..j+m] -= qhat * v[0..m-1] */
        int64_t k = 0;
        for (size_t i = 0; i < m; i++) {
            uint64_t p = qhat * (uint64_t)v[i];
            int64_t t = (int64_t)(uint64_t)u[j + i] - k - (int64_t)(p & UINT64_C(0xFFFFFFFF));
            u[j + i] = (uint32_t)((uint64_t)t & UINT64_C(0xFFFFFFFF));
            /* Arithmetic right shift by 32 safely via floor division */
            int64_t borrow = (t < 0) ? (int64_t)((((uint64_t)(-t)) + UINT64_C(0xFFFFFFFF)) >> 32) : 0;
            k = (int64_t)(p >> 32) + borrow;
        }
        int64_t t_last = (int64_t)(uint64_t)u[j + m] - k;
        u[j + m] = (uint32_t)((uint64_t)t_last & UINT64_C(0xFFFFFFFF));

        q[j] = (uint32_t)qhat;
        if (t_last < 0) {
            /* Add back v */
            q[j]--;
            uint64_t carry = 0U;
            for (size_t i = 0; i < m; i++) {
                uint64_t sum = (uint64_t)u[j + i] + (uint64_t)v[i] + carry;
                u[j + i] = (uint32_t)(sum & UINT64_C(0xFFFFFFFF));
                carry = sum >> 32;
            }
            u[j + m] = (uint32_t)((uint64_t)u[j + m] + carry);
        }
    }

    if (q_out != NULL) {
        q_out->sign = 1;
        q_out->len = n - m + 1;
        memcpy(q_out->d, q, q_out->len * sizeof(uint32_t));
        bi_norm(q_out);
    }
    if (r_out != NULL) {
        r_out->sign = 1;
        r_out->len = m;
        if (s == 0U) {
            memcpy(r_out->d, u, m * sizeof(uint32_t));
        } else {
            for (size_t i = 0; i < m; i++) {
                uint32_t lo = u[i] >> s;
                uint32_t hi = (i + 1 < m) ? (u[i + 1] << (32U - s)) : 0U;
                r_out->d[i] = lo | hi;
            }
        }
        bi_norm(r_out);
    }
}

static void bi_div_exact(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0) {
        bi_zero(out);
        return;
    }
    BigInt q, r;
    bi_divmod_abs(&q, &r, a, b);
    require_cert(bi_is_zero(&r), "BIGINT_NOT_EXACT", "remainder non-zero in bi_div_exact");
    q.sign = a->sign * b->sign;
    bi_copy(out, &q);
}

static size_t bi_to_dec(const BigInt *a, char *buf, size_t cap) {
    if (a->sign == 0) {
        require_cert(cap >= 2, "DEC_BUF_SMALL", "buffer too small for 0");
        buf[0] = '0';
        buf[1] = '\0';
        return 1;
    }
    uint32_t chunks[MAX_LIMBS * 2];
    size_t nchunks = 0;
    BigInt cur;
    bi_copy(&cur, a);
    cur.sign = 1;
    while (!bi_is_zero(&cur)) {
        require_cert(nchunks < MAX_LIMBS * 2, "DEC_CHUNKS_OVERFLOW", "too many decimal chunks");
        chunks[nchunks++] = bi_divmod_u32(&cur, &cur, UINT32_C(1000000000));
    }
    size_t pos = 0;
    if (a->sign < 0) {
        require_cert(pos + 1 < cap, "DEC_BUF_SMALL", "buffer overflow");
        buf[pos++] = '-';
    }
    int written = snprintf(buf + pos, cap - pos, "%u", chunks[nchunks - 1]);
    require_cert(written > 0 && pos + (size_t)written < cap, "DEC_BUF_SMALL", "snprintf fail");
    pos += (size_t)written;
    for (size_t i = nchunks - 1; i-- > 0;) {
        written = snprintf(buf + pos, cap - pos, "%09u", chunks[i]);
        require_cert(written == 9 && pos + (size_t)written < cap, "DEC_BUF_SMALL", "snprintf fail");
        pos += (size_t)written;
    }
    buf[pos] = '\0';
    return pos;
}

/* ==========================================================================
 * Exact reduced rational (BigFrac: den > 0, gcd(|num|, den) == 1)
 * ========================================================================== */

typedef struct {
    BigInt num;
    BigInt den;
} BigFrac;

static void bf_zero(BigFrac *f) {
    bi_zero(&f->num);
    bi_from_u64(&f->den, 1U);
}

static void bf_from_i64(BigFrac *f, int64_t v) {
    bi_from_i64(&f->num, v);
    bi_from_u64(&f->den, 1U);
}

static void bf_copy(BigFrac *dst, const BigFrac *src) {
    bi_copy(&dst->num, &src->num);
    bi_copy(&dst->den, &src->den);
}

static void bf_reduce(BigFrac *f) {
    require_cert(f->den.sign != 0, "FRAC_ZERO_DEN", "zero denominator");
    if (f->num.sign == 0) {
        bi_from_u64(&f->den, 1U);
        return;
    }
    if (f->den.sign < 0) {
        bi_neg(&f->num);
        bi_neg(&f->den);
    }
    if (!bi_is_one(&f->den)) {
        BigInt g;
        bi_gcd_abs(&g, &f->num, &f->den);
        if (!bi_is_one(&g)) {
            bi_div_exact(&f->num, &f->num, &g);
            bi_div_exact(&f->den, &f->den, &g);
        }
    }
}

static void bf_from_i64_pair(BigFrac *f, int64_t num, int64_t den) {
    bi_from_i64(&f->num, num);
    bi_from_i64(&f->den, den);
    bf_reduce(f);
}

static bool bf_is_zero(const BigFrac *f) {
    return f->num.sign == 0;
}

static int bf_sign(const BigFrac *f) {
    return f->num.sign;
}

static void bf_neg(BigFrac *f) {
    bi_neg(&f->num);
}

static void bf_abs(BigFrac *out, const BigFrac *a) {
    bf_copy(out, a);
    if (out->num.sign < 0) {
        out->num.sign = 1;
    }
}

static bool bf_eq(const BigFrac *a, const BigFrac *b) {
    return bi_cmp(&a->num, &b->num) == 0 && bi_cmp(&a->den, &b->den) == 0;
}

static int bf_cmp(const BigFrac *a, const BigFrac *b) {
    if (a->num.sign != b->num.sign) {
        return (a->num.sign < b->num.sign) ? -1 : 1;
    }
    if (a->num.sign == 0) {
        return 0;
    }
    if (bi_cmp(&a->den, &b->den) == 0) {
        return bi_cmp(&a->num, &b->num);
    }
    BigInt lhs, rhs;
    bi_mul(&lhs, &a->num, &b->den);
    bi_mul(&rhs, &b->num, &a->den);
    return bi_cmp(&lhs, &rhs);
}

static void bf_add(BigFrac *out, const BigFrac *a, const BigFrac *b) {
    if (a->num.sign == 0) {
        bf_copy(out, b);
        return;
    }
    if (b->num.sign == 0) {
        bf_copy(out, a);
        return;
    }
    if (bi_cmp(&a->den, &b->den) == 0) {
        BigFrac tmp;
        bi_add(&tmp.num, &a->num, &b->num);
        bi_copy(&tmp.den, &a->den);
        bf_reduce(&tmp);
        bf_copy(out, &tmp);
        return;
    }
    BigInt g, da, db, t1, t2, num, g2, den;
    bi_gcd_abs(&g, &a->den, &b->den);
    if (bi_is_one(&g)) {
        bi_mul(&t1, &a->num, &b->den);
        bi_mul(&t2, &b->num, &a->den);
        bi_add(&out->num, &t1, &t2);
        if (out->num.sign == 0) {
            bi_from_u64(&out->den, 1U);
        } else {
            bi_mul(&out->den, &a->den, &b->den);
        }
        return;
    }
    bi_div_exact(&da, &a->den, &g);
    bi_div_exact(&db, &b->den, &g);
    bi_mul(&t1, &a->num, &db);
    bi_mul(&t2, &b->num, &da);
    bi_add(&num, &t1, &t2);
    if (num.sign == 0) {
        bf_zero(out);
        return;
    }
    bi_gcd_abs(&g2, &num, &g);
    if (!bi_is_one(&g2)) {
        bi_div_exact(&num, &num, &g2);
        BigInt bden_red;
        bi_div_exact(&bden_red, &b->den, &g2);
        bi_mul(&den, &da, &bden_red);
    } else {
        bi_mul(&den, &da, &b->den);
    }
    bi_copy(&out->num, &num);
    bi_copy(&out->den, &den);
}

static void bf_sub(BigFrac *out, const BigFrac *a, const BigFrac *b) {
    BigFrac nb;
    bf_copy(&nb, b);
    bf_neg(&nb);
    bf_add(out, a, &nb);
}

static void bf_mul(BigFrac *out, const BigFrac *a, const BigFrac *b) {
    if (a->num.sign == 0 || b->num.sign == 0) {
        bf_zero(out);
        return;
    }
    BigInt g1, g2, an, ad, bn, bd;
    bi_gcd_abs(&g1, &a->num, &b->den);
    bi_gcd_abs(&g2, &b->num, &a->den);
    if (bi_is_one(&g1)) {
        bi_copy(&an, &a->num);
        bi_copy(&bd, &b->den);
    } else {
        bi_div_exact(&an, &a->num, &g1);
        bi_div_exact(&bd, &b->den, &g1);
    }
    if (bi_is_one(&g2)) {
        bi_copy(&bn, &b->num);
        bi_copy(&ad, &a->den);
    } else {
        bi_div_exact(&bn, &b->num, &g2);
        bi_div_exact(&ad, &a->den, &g2);
    }
    bi_mul(&out->num, &an, &bn);
    bi_mul(&out->den, &ad, &bd);
}

static void bf_div(BigFrac *out, const BigFrac *a, const BigFrac *b) {
    require_cert(b->num.sign != 0, "FRAC_DIV_ZERO", "division by zero BigFrac");
    if (a->num.sign == 0) {
        bf_zero(out);
        return;
    }
    BigFrac inv;
    bi_copy(&inv.num, &b->den);
    bi_copy(&inv.den, &b->num);
    if (inv.den.sign < 0) {
        bi_neg(&inv.num);
        bi_neg(&inv.den);
    }
    bf_mul(out, a, &inv);
}

static size_t bf_to_str(const BigFrac *f, char *buf, size_t cap) {
    size_t n1 = bi_to_dec(&f->num, buf, cap);
    if (bi_is_one(&f->den)) {
        return n1;
    }
    require_cert(n1 + 2 < cap, "FRAC_STR_SMALL", "buffer too small for /");
    buf[n1++] = '/';
    size_t n2 = bi_to_dec(&f->den, buf + n1, cap - n1);
    return n1 + n2;
}

/* ==========================================================================
 * FIPS 180-4 SHA-256 (self-contained ISO C11)
 * ========================================================================== */

typedef struct {
    uint32_t state[8];
    uint64_t bitlen;
    uint8_t data[64];
    size_t datalen;
} Sha256Ctx;

static const uint32_t SHA256_K[64] = {
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
    0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
    0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
    0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
    0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
    0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
    0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
    0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
    0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
    0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
    0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
    0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
    0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
    0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U
};

static uint32_t rotr32(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32U - n));
}

static void sha256_transform(Sha256Ctx *ctx, const uint8_t blk[64]) {
    uint32_t w[64];
    for (size_t i = 0; i < 16; i++) {
        w[i] = ((uint32_t)blk[i * 4] << 24)
             | ((uint32_t)blk[i * 4 + 1] << 16)
             | ((uint32_t)blk[i * 4 + 2] << 8)
             | ((uint32_t)blk[i * 4 + 3]);
    }
    for (size_t i = 16; i < 64; i++) {
        uint32_t s0 = rotr32(w[i - 15], 7U) ^ rotr32(w[i - 15], 18U) ^ (w[i - 15] >> 3);
        uint32_t s1 = rotr32(w[i - 2], 17U) ^ rotr32(w[i - 2], 19U) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = ctx->state[0], b = ctx->state[1], c = ctx->state[2], d = ctx->state[3];
    uint32_t e = ctx->state[4], f = ctx->state[5], g = ctx->state[6], h = ctx->state[7];
    for (size_t i = 0; i < 64; i++) {
        uint32_t S1 = rotr32(e, 6U) ^ rotr32(e, 11U) ^ rotr32(e, 25U);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + SHA256_K[i] + w[i];
        uint32_t S0 = rotr32(a, 2U) ^ rotr32(a, 13U) ^ rotr32(a, 22U);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    ctx->state[0] += a; ctx->state[1] += b; ctx->state[2] += c; ctx->state[3] += d;
    ctx->state[4] += e; ctx->state[5] += f; ctx->state[6] += g; ctx->state[7] += h;
}

static void sha256_init(Sha256Ctx *ctx) {
    ctx->datalen = 0;
    ctx->bitlen = 0;
    ctx->state[0] = 0x6a09e667U; ctx->state[1] = 0xbb67ae85U;
    ctx->state[2] = 0x3c6ef372U; ctx->state[3] = 0xa54ff53aU;
    ctx->state[4] = 0x510e527fU; ctx->state[5] = 0x9b05688cU;
    ctx->state[6] = 0x1f83d9abU; ctx->state[7] = 0x5be0cd19U;
}

static void sha256_update(Sha256Ctx *ctx, const uint8_t *data, size_t len) {
    for (size_t i = 0; i < len; i++) {
        ctx->data[ctx->datalen++] = data[i];
        if (ctx->datalen == 64U) {
            sha256_transform(ctx, ctx->data);
            ctx->bitlen += 512U;
            ctx->datalen = 0;
        }
    }
}

static void sha256_final_hex(Sha256Ctx *ctx, char hex[65]) {
    size_t i = ctx->datalen;
    ctx->bitlen += (uint64_t)ctx->datalen * 8U;
    ctx->data[i++] = 0x80U;
    if (i > 56U) {
        while (i < 64U) ctx->data[i++] = 0U;
        sha256_transform(ctx, ctx->data);
        i = 0;
    }
    while (i < 56U) ctx->data[i++] = 0U;
    for (size_t k = 0; k < 8U; k++) {
        ctx->data[56U + k] = (uint8_t)(ctx->bitlen >> (56U - 8U * k));
    }
    sha256_transform(ctx, ctx->data);
    static const char HEX[] = "0123456789abcdef";
    for (size_t w = 0; w < 8U; w++) {
        for (size_t b = 0; b < 4U; b++) {
            uint8_t byte = (uint8_t)(ctx->state[w] >> (24U - 8U * b));
            hex[(w * 4U + b) * 2U] = HEX[byte >> 4];
            hex[(w * 4U + b) * 2U + 1U] = HEX[byte & 0x0FU];
        }
    }
    hex[64] = '\0';
}

/* ==========================================================================
 * Exact Q[t] polynomials & matrix storage (static workspaces, zero malloc)
 * ========================================================================== */

typedef struct {
    size_t len; /* degree = len - 1; descending order c[0]*t^deg + ... + c[deg] */
    BigFrac c[MAX_DEG + 1];
} Poly;

typedef struct {
    size_t n;
    BigFrac a[MAX_DIM][MAX_DIM];
} Mat;

static void poly_trim(Poly *p) {
    size_t i = 0;
    while (i + 1 < p->len && bf_is_zero(&p->c[i])) {
        i++;
    }
    if (i > 0) {
        size_t nl = p->len - i;
        for (size_t k = 0; k < nl; k++) {
            bf_copy(&p->c[k], &p->c[k + i]);
        }
        p->len = nl;
    }
}

static bool poly_is_zero(const Poly *p) {
    return p->len == 1 && bf_is_zero(&p->c[0]);
}

static void poly_copy(Poly *dst, const Poly *src) {
    dst->len = src->len;
    for (size_t i = 0; i < src->len; i++) {
        bf_copy(&dst->c[i], &src->c[i]);
    }
}

static void poly_monic(Poly *out, const Poly *in) {
    poly_copy(out, in);
    poly_trim(out);
    if (bf_is_zero(&out->c[0])) {
        out->len = 1;
        bf_zero(&out->c[0]);
        return;
    }
    BigFrac lead;
    bf_copy(&lead, &out->c[0]);
    for (size_t i = 0; i < out->len; i++) {
        bf_div(&out->c[i], &out->c[i], &lead);
    }
}

static void poly_deriv(Poly *out, const Poly *in) {
    if (in->len <= 1) {
        out->len = 1;
        bf_zero(&out->c[0]);
        return;
    }
    size_t deg = in->len - 1;
    out->len = deg;
    for (size_t i = 0; i < deg; i++) {
        BigFrac fac;
        bf_from_i64(&fac, (int64_t)(deg - i));
        bf_mul(&out->c[i], &in->c[i], &fac);
    }
}

static void poly_rem(Poly *rem_out, const Poly *a, const Poly *b) {
    Poly ta, tb;
    poly_copy(&ta, a);
    poly_copy(&tb, b);
    poly_trim(&ta);
    poly_trim(&tb);
    require_cert(!poly_is_zero(&tb), "POLY_DIV_ZERO", "polynomial division by zero");
    if (ta.len < tb.len) {
        poly_copy(rem_out, &ta);
        return;
    }
    size_t deg_b = tb.len - 1;
    size_t qlen = ta.len - tb.len + 1;
    for (size_t i = 0; i < qlen; i++) {
        BigFrac coef;
        bf_div(&coef, &ta.c[i], &tb.c[0]);
        if (!bf_is_zero(&coef)) {
            for (size_t j = 0; j <= deg_b; j++) {
                BigFrac prod;
                bf_mul(&prod, &coef, &tb.c[j]);
                bf_sub(&ta.c[i + j], &ta.c[i + j], &prod);
            }
        }
    }
    poly_trim(&ta);
    poly_copy(rem_out, &ta);
}

static void poly_eval(BigFrac *out, const Poly *p, const BigFrac *x) {
    bf_zero(out);
    for (size_t i = 0; i < p->len; i++) {
        BigFrac prod;
        bf_mul(&prod, out, x);
        bf_add(out, &prod, &p->c[i]);
    }
}

static int sign_changes_nonzero(const int *signs, size_t n) {
    int prev = 0;
    int changes = 0;
    for (size_t i = 0; i < n; i++) {
        if (signs[i] != 0) {
            if (prev != 0 && prev != signs[i]) {
                changes++;
            }
            prev = signs[i];
        }
    }
    return changes;
}

static void mat_zero(Mat *M, size_t n) {
    M->n = n;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            bf_zero(&M->a[i][j]);
        }
    }
}

static void mat_copy(Mat *dst, const Mat *src) {
    dst->n = src->n;
    for (size_t i = 0; i < src->n; i++) {
        for (size_t j = 0; j < src->n; j++) {
            bf_copy(&dst->a[i][j], &src->a[i][j]);
        }
    }
}

static void mat_mul(Mat *out, const Mat *A, const Mat *B) {
    static Mat tmp;
    size_t n = A->n;
    mat_zero(&tmp, n);
    for (size_t i = 0; i < n; i++) {
        for (size_t k = 0; k < n; k++) {
            if (!bf_is_zero(&A->a[i][k])) {
                for (size_t j = 0; j < n; j++) {
                    if (!bf_is_zero(&B->a[k][j])) {
                        BigFrac prod;
                        bf_mul(&prod, &A->a[i][k], &B->a[k][j]);
                        bf_add(&tmp.a[i][j], &tmp.a[i][j], &prod);
                    }
                }
            }
        }
    }
    mat_copy(out, &tmp);
}

static void mat_shift(Mat *out, const Mat *M, const BigFrac *x) {
    mat_copy(out, M);
    for (size_t i = 0; i < M->n; i++) {
        bf_sub(&out->a[i][i], &out->a[i][i], x);
    }
}

/* ==========================================================================
 * Oracle 1: Faddeev-LeVerrier + Cayley-Hamilton + Sturm-Habicht + Hankel
 * ========================================================================== */

static void characteristic_polynomial(Poly *p, const Mat *M) {
    static Mat B, shifted;
    size_t n = M->n;
    p->len = n + 1;
    bf_from_i64(&p->c[0], 1);
    mat_copy(&B, M);

    BigFrac tr;
    bf_zero(&tr);
    for (size_t i = 0; i < n; i++) {
        bf_add(&tr, &tr, &B.a[i][i]);
    }
    bf_copy(&p->c[1], &tr);
    bf_neg(&p->c[1]);

    for (size_t k = 2; k <= n; k++) {
        mat_copy(&shifted, &B);
        for (size_t i = 0; i < n; i++) {
            bf_add(&shifted.a[i][i], &shifted.a[i][i], &p->c[k - 1]);
        }
        mat_mul(&B, M, &shifted);
        bf_zero(&tr);
        for (size_t i = 0; i < n; i++) {
            bf_add(&tr, &tr, &B.a[i][i]);
        }
        BigFrac kf;
        bf_from_i64(&kf, -(int64_t)k);
        bf_div(&p->c[k], &tr, &kf);
    }

    /* Full Cayley-Hamilton check: B_n + c_n * I == 0 */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            BigFrac res;
            bf_copy(&res, &B.a[i][j]);
            if (i == j) {
                bf_add(&res, &res, &p->c[n]);
            }
            require_cert(bf_is_zero(&res), "CAYLEY_HAMILTON_FAIL", "nonzero residual");
        }
    }
}

static void newton_moments(BigFrac m[MAX_MOMENTS], const Poly *p) {
    size_t n = p->len - 1;
    bf_from_i64(&m[0], (int64_t)n);
    for (size_t j = 1; j <= 2 * n; j++) {
        BigFrac total;
        if (j <= n) {
            BigFrac jf;
            bf_from_i64(&jf, (int64_t)j);
            bf_mul(&total, &jf, &p->c[j]);
        } else {
            bf_zero(&total);
        }
        size_t lim = (n + 1 < j) ? (n + 1) : j;
        for (size_t h = 1; h < lim; h++) {
            BigFrac prod;
            bf_mul(&prod, &p->c[h], &m[j - h]);
            bf_add(&total, &total, &prod);
        }
        bf_neg(&total);
        bf_copy(&m[j], &total);
    }
}

static size_t hankel_leading_minors(BigFrac minors[MAX_DIM + 2], const BigFrac m[MAX_MOMENTS], size_t size) {
    static BigFrac g[MAX_DIM + 1][MAX_DIM + 1];
    for (size_t i = 0; i < size; i++) {
        for (size_t j = 0; j < size; j++) {
            bf_copy(&g[i][j], &m[i + j]);
        }
    }
    bf_from_i64(&minors[0], 1);
    size_t count = 1;
    for (size_t i = 0; i < size; i++) {
        if (bf_is_zero(&g[i][i])) {
            for (size_t r = i; r < size; r++) {
                for (size_t c = i; c < size; c++) {
                    require_cert(bf_is_zero(&g[r][c]), "HANKEL_NOT_FLAT", "nonzero tail after zero pivot");
                }
            }
            break;
        }
        require_cert(bf_sign(&g[i][i]) > 0, "HANKEL_NOT_PSD", "negative Gram pivot");
        bf_mul(&minors[count], &minors[count - 1], &g[i][i]);
        count++;
        for (size_t j = i + 1; j < size; j++) {
            BigFrac fac;
            bf_div(&fac, &g[j][i], &g[i][i]);
            if (!bf_is_zero(&fac)) {
                for (size_t h = i + 1; h < size; h++) {
                    BigFrac prod;
                    bf_mul(&prod, &fac, &g[i][h]);
                    bf_sub(&g[j][h], &g[j][h], &prod);
                }
            }
        }
    }
    return count;
}

static size_t habicht_chain(Poly chain[MAX_DEG + 1], const Poly *p) {
    require_cert(p->len >= 2, "HABICHT_DEG", "deg < 1");
    BigFrac one;
    bf_from_i64(&one, 1);
    require_cert(bf_eq(&p->c[0], &one), "HABICHT_NOT_MONIC", "expected monic");
    poly_copy(&chain[0], p);
    poly_deriv(&chain[1], p);
    size_t len = 2;
    while (chain[len - 1].len > 1) {
        Poly rem;
        poly_rem(&rem, &chain[len - 2], &chain[len - 1]);
        if (poly_is_zero(&rem)) {
            break;
        }
        require_cert(rem.len == chain[len - 1].len - 1 && bf_sign(&rem.c[0]) < 0,
                     "HABICHT_NON_REGULAR", "non-regular Sturm-Habicht remainder");
        BigFrac ratio, scale;
        bf_div(&ratio, &chain[len - 1].c[0], &chain[len - 2].c[0]);
        bf_mul(&scale, &ratio, &ratio);
        bf_neg(&scale);
        chain[len].len = rem.len;
        for (size_t i = 0; i < rem.len; i++) {
            bf_mul(&chain[len].c[i], &scale, &rem.c[i]);
        }
        len++;
    }
    return len;
}

static int variation_one_sided(const Poly chain[MAX_DEG + 1], size_t ch_len, const BigFrac *x, int side) {
    int signs[MAX_DEG + 1];
    for (size_t i = 0; i < ch_len; i++) {
        int factor = 1;
        Poly cur, nxt;
        poly_copy(&cur, &chain[i]);
        BigFrac val;
        poly_eval(&val, &cur, x);
        while (bf_is_zero(&val)) {
            factor *= side;
            poly_deriv(&nxt, &cur);
            require_cert(!poly_is_zero(&nxt), "ZERO_POLY_IN_CHAIN", "identically zero polynomial");
            poly_copy(&cur, &nxt);
            poly_eval(&val, &cur, x);
        }
        int s = bf_sign(&val);
        signs[i] = (factor > 0) ? s : -s;
    }
    return sign_changes_nonzero(signs, ch_len);
}

static int variation_inf(const Poly chain[MAX_DEG + 1], size_t ch_len, int sign_inf) {
    int signs[MAX_DEG + 1];
    for (size_t i = 0; i < ch_len; i++) {
        size_t deg = chain[i].len - 1;
        int s = bf_sign(&chain[i].c[0]);
        if (sign_inf < 0 && (deg % 2U == 1U)) {
            s = -s;
        }
        signs[i] = s;
    }
    return sign_changes_nonzero(signs, ch_len);
}

/* ==========================================================================
 * Oracle 2: Exact rational Bunch-Kaufman block-LDL^T Sylvester congruence
 * ========================================================================== */

typedef struct {
    int n_pos;
    int n_neg;
    int n_zero;
} Inertia;

static void swap_rc(Mat *A, Mat *L, size_t perm[MAX_DIM], size_t i1, size_t i2, size_t k_cur) {
    if (i1 == i2) return;
    size_t tp = perm[i1]; perm[i1] = perm[i2]; perm[i2] = tp;
    size_t n = A->n;
    BigFrac tmp;
    for (size_t j = 0; j < n; j++) {
        bf_copy(&tmp, &A->a[i1][j]);
        bf_copy(&A->a[i1][j], &A->a[i2][j]);
        bf_copy(&A->a[i2][j], &tmp);
    }
    for (size_t i = 0; i < n; i++) {
        bf_copy(&tmp, &A->a[i][i1]);
        bf_copy(&A->a[i][i1], &A->a[i][i2]);
        bf_copy(&A->a[i][i2], &tmp);
    }
    for (size_t c = 0; c < k_cur; c++) {
        bf_copy(&tmp, &L->a[i1][c]);
        bf_copy(&L->a[i1][c], &L->a[i2][c]);
        bf_copy(&L->a[i2][c], &tmp);
    }
}

static Inertia sylvester_inertia_pldl(const Mat *M) {
    static Mat A, L, D, LD, LT, LDLT;
    size_t n = M->n;
    mat_copy(&A, M);
    mat_zero(&L, n);
    mat_zero(&D, n);
    size_t perm[MAX_DIM];
    for (size_t i = 0; i < n; i++) {
        perm[i] = i;
        bf_from_i64(&L.a[i][i], 1);
    }

    size_t k = 0;
    while (k < n) {
        int best_i = -1;
        BigFrac best_abs;
        bf_zero(&best_abs);
        for (size_t i = k; i < n; i++) {
            BigFrac av;
            bf_abs(&av, &A.a[i][i]);
            if (bf_cmp(&av, &best_abs) > 0) {
                bf_copy(&best_abs, &av);
                best_i = (int)i;
            }
        }
        if (best_i >= 0) {
            swap_rc(&A, &L, perm, k, (size_t)best_i, k);
            BigFrac piv;
            bf_copy(&piv, &A.a[k][k]);
            bf_copy(&D.a[k][k], &piv);
            for (size_t i = k + 1; i < n; i++) {
                bf_div(&L.a[i][k], &A.a[i][k], &piv);
            }
            for (size_t i = k + 1; i < n; i++) {
                if (!bf_is_zero(&L.a[i][k])) {
                    for (size_t j = k + 1; j < n; j++) {
                        BigFrac prod;
                        bf_mul(&prod, &L.a[i][k], &A.a[k][j]);
                        bf_sub(&A.a[i][j], &A.a[i][j], &prod);
                    }
                }
            }
            k += 1;
            continue;
        }

        int found_i = -1, found_j = -1;
        for (size_t i = k; i < n && found_i < 0; i++) {
            for (size_t j = i + 1; j < n; j++) {
                if (!bf_is_zero(&A.a[i][j])) {
                    found_i = (int)i;
                    found_j = (int)j;
                    break;
                }
            }
        }
        if (found_i < 0) {
            break;
        }
        swap_rc(&A, &L, perm, k, (size_t)found_i, k);
        swap_rc(&A, &L, perm, k + 1, (size_t)found_j, k);

        BigFrac b;
        bf_copy(&b, &A.a[k][k + 1]);
        bf_zero(&D.a[k][k]);
        bf_copy(&D.a[k][k + 1], &b);
        bf_copy(&D.a[k + 1][k], &b);
        bf_zero(&D.a[k + 1][k + 1]);

        for (size_t i = k + 2; i < n; i++) {
            bf_div(&L.a[i][k], &A.a[i][k + 1], &b);
            bf_div(&L.a[i][k + 1], &A.a[i][k], &b);
        }
        for (size_t i = k + 2; i < n; i++) {
            for (size_t j = k + 2; j < n; j++) {
                BigFrac p0, p1, sum;
                bf_mul(&p0, &L.a[i][k], &A.a[k][j]);
                bf_mul(&p1, &L.a[i][k + 1], &A.a[k + 1][j]);
                bf_add(&sum, &p0, &p1);
                bf_sub(&A.a[i][j], &A.a[i][j], &sum);
            }
        }
        k += 2;
    }

    /* Explicitly verify P*M*P^T == L*D*L^T */
    mat_mul(&LD, &L, &D);
    LT.n = n;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            bf_copy(&LT.a[i][j], &L.a[j][i]);
        }
    }
    mat_mul(&LDLT, &LD, &LT);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            require_cert(bf_eq(&M->a[perm[i]][perm[j]], &LDLT.a[i][j]),
                         "SYLVESTER_RECON_FAIL", "P*M*P^T != L*D*L^T");
        }
    }

    Inertia in = {0, 0, 0};
    size_t i = 0;
    while (i < n) {
        if (i + 1 < n && !bf_is_zero(&D.a[i][i + 1])) {
            BigFrac ac, bb, det, tr;
            bf_mul(&ac, &D.a[i][i], &D.a[i + 1][i + 1]);
            bf_mul(&bb, &D.a[i][i + 1], &D.a[i][i + 1]);
            bf_sub(&det, &ac, &bb);
            bf_add(&tr, &D.a[i][i], &D.a[i + 1][i + 1]);
            int sd = bf_sign(&det);
            int st = bf_sign(&tr);
            if (sd < 0) {
                in.n_pos += 1; in.n_neg += 1;
            } else if (sd > 0) {
                if (st > 0) in.n_pos += 2; else in.n_neg += 2;
            } else {
                if (st > 0) { in.n_pos += 1; in.n_zero += 1; }
                else { in.n_neg += 1; in.n_zero += 1; }
            }
            i += 2;
        } else {
            int s = bf_sign(&D.a[i][i]);
            if (s > 0) in.n_pos++;
            else if (s < 0) in.n_neg++;
            else in.n_zero++;
            i += 1;
        }
    }
    require_cert(in.n_pos + in.n_neg + in.n_zero == (int)n, "SYLVESTER_SUM_FAIL", "inertia sum != n");
    return in;
}

/* ==========================================================================
 * Oracle 3: Shifted Descartes rule of signs on p(t + x)
 * ========================================================================== */

static Inertia descartes_above(const Poly *p, const BigFrac *x) {
    size_t n = p->len - 1;
    BigFrac shifted[MAX_DEG + 1];
    for (size_t i = 0; i <= n; i++) bf_zero(&shifted[i]);
    bf_copy(&shifted[0], &p->c[0]);
    for (size_t i = 1; i <= n; i++) {
        for (size_t j = i; j > 0; j--) {
            BigFrac prod;
            bf_mul(&prod, x, &shifted[j]);
            bf_add(&shifted[j], &shifted[j - 1], &prod);
        }
        BigFrac prod;
        bf_mul(&prod, x, &shifted[0]);
        bf_add(&shifted[0], &p->c[i], &prod);
    }
    /* Descending order */
    BigFrac desc[MAX_DEG + 1];
    size_t dlen = n + 1;
    for (size_t i = 0; i < dlen; i++) {
        bf_copy(&desc[i], &shifted[n - i]);
    }
    int at_x = 0;
    while (dlen > 1 && bf_is_zero(&desc[dlen - 1])) {
        dlen--;
        at_x++;
    }
    int s_pos[MAX_DEG + 1];
    int s_neg[MAX_DEG + 1];
    size_t deg_rem = dlen - 1;
    for (size_t i = 0; i < dlen; i++) {
        int s = bf_sign(&desc[i]);
        s_pos[i] = s;
        s_neg[i] = (((deg_rem - i) % 2U) == 0U) ? s : -s;
    }
    int above_x = sign_changes_nonzero(s_pos, dlen);
    int below_x = sign_changes_nonzero(s_neg, dlen);
    require_cert(above_x + below_x + at_x == (int)n, "DESCARTES_NOT_REAL_ROOTED", "Descartes count mismatch");
    Inertia out = {above_x, below_x, at_x};
    return out;
}

/* ==========================================================================
 * Combined 4-Oracle Spectral Interval Certification
 * ========================================================================== */

typedef struct {
    int dim;
    BigFrac a;
    BigFrac b;
    Poly charpoly;
    int distinct_total;
    int distinct_open;
    int total_open;
    int mult_left;
    int mult_right;
    int total_half_open;
    int total_closed;
    int n_pos;
    int n_neg;
    int n_zero;
    int mult_m[MAX_DIM];
    int mult_cnt[MAX_DIM];
    size_t mult_len;
    Inertia hermite_win;
    char charpoly_sha16[17];
} SpectralCert;

static void certify_spectral_interval(SpectralCert *cert, const Mat *M, const BigFrac *a, const BigFrac *b) {
    size_t n = M->n;
    require_cert(n >= 1 && n <= MAX_DIM, "DIM_RANGE", "dim out of range");
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            require_cert(bf_eq(&M->a[i][j], &M->a[j][i]), "MATRIX_NOT_SYMMETRIC", "matrix asymmetric");
        }
    }
    require_cert(bf_cmp(a, b) < 0, "INTERVAL_ORDER", "expected a < b");

    cert->dim = (int)n;
    bf_copy(&cert->a, a);
    bf_copy(&cert->b, b);

    /* Oracle 1: Faddeev-LeVerrier + Cayley-Hamilton + Sturm-Habicht + Hankel */
    characteristic_polynomial(&cert->charpoly, M);
    static BigFrac m[MAX_MOMENTS];
    newton_moments(m, &cert->charpoly);

    static Poly chain[MAX_DEG + 1];
    static BigFrac leading[MAX_DIM + 2];
    size_t lead_len = 0;
    int layer_distinct[MAX_DIM];
    size_t n_layers = 0;

    int distinct_total = 0, distinct_open = 0, total_open = 0;
    int mult_left = 0, mult_right = 0;
    int n_pos = 0, n_neg = 0, n_zero = 0;

    BigFrac zero_f;
    bf_zero(&zero_f);

    Poly cur;
    poly_copy(&cur, &cert->charpoly);
    while (cur.len > 1) {
        size_t ch_len = habicht_chain(chain, &cur);
        int deg_cur = (int)(cur.len - 1);
        int deg_gcd = (int)(chain[ch_len - 1].len - 1);
        int d_layer = deg_cur - deg_gcd;
        layer_distinct[n_layers++] = d_layer;

        int v_a_plus = variation_one_sided(chain, ch_len, a, 1);
        int v_b_minus = variation_one_sided(chain, ch_len, b, -1);
        int inside = v_a_plus - v_b_minus;
        require_cert(inside >= 0, "NEGATIVE_INTERVAL_COUNT", "negative Sturm variation drop");

        int v_neg_inf = variation_inf(chain, ch_len, -1);
        int v_zero_minus = variation_one_sided(chain, ch_len, &zero_f, -1);
        int v_zero_plus = variation_one_sided(chain, ch_len, &zero_f, 1);
        int v_pos_inf = variation_inf(chain, ch_len, 1);
        int neg_layer = v_neg_inf - v_zero_minus;
        int pos_layer = v_zero_plus - v_pos_inf;
        BigFrac v0;
        poly_eval(&v0, &chain[0], &zero_f);
        int zero_layer = bf_is_zero(&v0) ? 1 : 0;
        require_cert(neg_layer >= 0 && pos_layer >= 0 && neg_layer + zero_layer + pos_layer == d_layer,
                     "STURM_GLOBAL_MISMATCH", "Sturm global layer mismatch");

        if (lead_len == 0) {
            distinct_total = d_layer;
            distinct_open = inside;
            lead_len = ch_len;
            for (size_t i = 0; i < ch_len; i++) {
                bf_copy(&leading[i], &chain[i].c[0]);
            }
        }
        total_open += inside;
        BigFrac va, vb;
        poly_eval(&va, &chain[0], a);
        poly_eval(&vb, &chain[0], b);
        if (bf_is_zero(&va)) mult_left++;
        if (bf_is_zero(&vb)) mult_right++;
        n_neg += neg_layer;
        n_zero += zero_layer;
        n_pos += pos_layer;

        Poly nxt;
        poly_monic(&nxt, &chain[ch_len - 1]);
        poly_copy(&cur, &nxt);
    }
    require_cert(n_neg + n_zero + n_pos == (int)n, "STURM_DEGREE_MISMATCH", "global counts != n");

    cert->mult_len = 0;
    for (size_t i = 0; i < n_layers; i++) {
        int nxt = (i + 1 < n_layers) ? layer_distinct[i + 1] : 0;
        int exact_m = layer_distinct[i] - nxt;
        if (exact_m > 0) {
            cert->mult_m[cert->mult_len] = (int)(i + 1);
            cert->mult_cnt[cert->mult_len] = exact_m;
            cert->mult_len++;
        }
    }

    static BigFrac hankel[MAX_DIM + 2];
    size_t h_len = hankel_leading_minors(hankel, m, n + 1);
    require_cert(h_len == lead_len, "HABICHT_HANKEL_LEN", "Hankel minor count != Habicht chain length");
    for (size_t i = 0; i < h_len; i++) {
        require_cert(bf_eq(&hankel[i], &leading[i]), "HABICHT_HANKEL_MISMATCH", "lc(S_j) != D_j");
    }
    require_cert((int)(h_len - 1) == distinct_total, "HANKEL_RANK_MISMATCH", "Hankel rank != distinct");

    int total_half_open = total_open + mult_right;
    int total_closed = mult_left + total_open + mult_right;

    /* Oracle 2: Independent Sylvester congruence on M, M - aI, M - bI */
    static Mat Ma, Mb;
    Inertia syl_0 = sylvester_inertia_pldl(M);
    mat_shift(&Ma, M, a);
    Inertia syl_a = sylvester_inertia_pldl(&Ma);
    mat_shift(&Mb, M, b);
    Inertia syl_b = sylvester_inertia_pldl(&Mb);

    require_cert(syl_0.n_pos == n_pos && syl_0.n_neg == n_neg && syl_0.n_zero == n_zero,
                 "SYLVESTER_GLOBAL_DISAGREE", "Sylvester global inertia disagrees");
    require_cert(syl_a.n_zero == mult_left, "SYLVESTER_LEFT_DISAGREE", "Sylvester mult_left disagrees");
    require_cert(syl_b.n_zero == mult_right, "SYLVESTER_RIGHT_DISAGREE", "Sylvester mult_right disagrees");
    require_cert(syl_a.n_pos - syl_b.n_pos == total_half_open,
                 "SYLVESTER_HALF_OPEN_DISAGREE", "Sylvester (a,b] disagrees");
    require_cert(syl_a.n_pos - syl_b.n_pos - syl_b.n_zero == total_open,
                 "SYLVESTER_OPEN_DISAGREE", "Sylvester (a,b) disagrees");

    /* Oracle 3: Shifted Descartes on p(t + a), p(t + b), p(t) */
    Inertia da = descartes_above(&cert->charpoly, a);
    Inertia db = descartes_above(&cert->charpoly, b);
    Inertia d0 = descartes_above(&cert->charpoly, &zero_f);
    require_cert(d0.n_pos == n_pos && d0.n_neg == n_neg && d0.n_zero == n_zero,
                 "DESCARTES_GLOBAL_DISAGREE", "Descartes global disagrees");
    require_cert(da.n_zero == mult_left && db.n_zero == mult_right,
                 "DESCARTES_ENDPOINT_DISAGREE", "Descartes endpoints disagree");
    require_cert(da.n_pos - db.n_pos == total_half_open,
                 "DESCARTES_HALF_OPEN_DISAGREE", "Descartes (a,b] disagrees");
    require_cert(da.n_pos - db.n_pos - db.n_zero == total_open,
                 "DESCARTES_OPEN_DISAGREE", "Descartes (a,b) disagrees");

    /* Oracle 4: Hermite window localizer L_win = H_n((t - a)(b - t)) */
    BigFrac ab_sum, ab_prod;
    bf_add(&ab_sum, a, b);
    bf_mul(&ab_prod, a, b);
    static BigFrac win_vals[MAX_MOMENTS];
    for (size_t r = 0; r < 2 * n - 1; r++) {
        BigFrac t1, t2, diff;
        bf_mul(&t1, &ab_sum, &m[r + 1]);
        bf_mul(&t2, &ab_prod, &m[r]);
        bf_sub(&diff, &t1, &t2);
        bf_sub(&win_vals[r], &diff, &m[r + 2]);
    }
    static Mat L_win;
    L_win.n = n;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            bf_copy(&L_win.a[i][j], &win_vals[i + j]);
        }
    }
    Inertia win_in = sylvester_inertia_pldl(&L_win);
    int expected_win_zero = ((int)n - distinct_total) + (mult_left > 0 ? 1 : 0) + (mult_right > 0 ? 1 : 0);
    require_cert(win_in.n_pos == distinct_open && win_in.n_zero == expected_win_zero,
                 "HERMITE_WINDOW_DISAGREE", "Hermite window inertia disagrees");

    /* Hash canonical charpoly string */
    Sha256Ctx hctx;
    sha256_init(&hctx);
    char fbuf[MAX_DEC_BUF];
    for (size_t i = 0; i < cert->charpoly.len; i++) {
        if (i > 0) {
            const uint8_t sp = (uint8_t)' ';
            sha256_update(&hctx, &sp, 1);
        }
        size_t fl = bf_to_str(&cert->charpoly.c[i], fbuf, sizeof(fbuf));
        sha256_update(&hctx, (const uint8_t *)fbuf, fl);
    }
    char hex64[65];
    sha256_final_hex(&hctx, hex64);
    memcpy(cert->charpoly_sha16, hex64, 16);
    cert->charpoly_sha16[16] = '\0';

    cert->distinct_total = distinct_total;
    cert->distinct_open = distinct_open;
    cert->total_open = total_open;
    cert->mult_left = mult_left;
    cert->mult_right = mult_right;
    cert->total_half_open = total_half_open;
    cert->total_closed = total_closed;
    cert->n_pos = n_pos;
    cert->n_neg = n_neg;
    cert->n_zero = n_zero;
    cert->hermite_win = win_in;
}

static void certify_spectral_gap(SpectralCert *c_band, const Mat *M, const BigFrac *g_lo, const BigFrac *g_hi) {
    static SpectralCert c_zero;
    BigFrac z;
    bf_zero(&z);
    require_cert(bf_cmp(&z, g_lo) < 0 && bf_cmp(g_lo, g_hi) < 0, "GAP_BOUNDS_ORDER", "expected 0 < g_lo < g_hi");
    certify_spectral_interval(&c_zero, M, &z, g_lo);
    require_cert(c_zero.n_neg == 0, "GAP_MATRIX_NOT_PSD", "matrix not PSD");
    require_cert(c_zero.total_half_open == 0, "GAP_LOWER_VIOLATED", "eigenvalue in (0, g_lo]");
    certify_spectral_interval(c_band, M, g_lo, g_hi);
    require_cert(c_band->total_half_open >= 1, "GAP_UPPER_EMPTY", "no eigenvalue in (g_lo, g_hi]");
}

/* ==========================================================================
 * Benchmark Matrix Constructors (exact mirror of sturm_habicht.py)
 * ========================================================================== */

static int torus_site(int x, int y, int s) {
    int mx = ((x % 4) + 4) % 4;
    int my = ((y % 4) + 4) % 4;
    return 2 * (mx + 4 * my) + s;
}

static void build_torus_parity_block(Mat *M, bool rotated, int scale, int shift, int sign) {
    int g[32][3];
    for (int y = 0; y < 4; y++) {
        for (int x = 0; x < 4; x++) {
            int s0 = torus_site(x, y, 0);
            int s1 = torus_site(x, y, 1);
            g[s0][0] = torus_site(x, y, 1);
            g[s0][1] = torus_site(x - 1, y, 1);
            g[s0][2] = torus_site(x, y - 1, 1);
            g[s1][0] = torus_site(x, y, 0);
            g[s1][1] = torus_site(x + 1, y, 0);
            g[s1][2] = torus_site(x, y + 1, 0);
        }
    }
    if (rotated) {
        int left = g[0][1];
        int right = g[1][1];
        int li = -1, rj = -1;
        for (int k = 0; k < 3; k++) {
            if (li < 0 && g[left][k] == 0) li = k;
            if (rj < 0 && g[right][k] == 1) rj = k;
        }
        require_cert(li >= 0 && rj >= 0, "SW_INDEX_FAIL", "Stone-Wales neighbor missing");
        g[left][li] = 1;
        g[right][rj] = 0;
        g[0][1] = g[0][2];
        g[1][1] = g[1][2];
        g[0][2] = right;
        g[1][2] = left;
    }

    int mate[16];
    for (int i = 0; i < 16; i++) {
        mate[i] = torus_site(-(i % 4), -(i / 4), 1);
    }

    mat_zero(M, 16);
    for (int i = 0; i < 16; i++) {
        for (int j = 0; j < 16; j++) {
            int same = 0, cross = 0, same_m = 0, cross_m = 0;
            for (int k = 0; k < 3; k++) {
                if (g[2 * i][k] == 2 * j) same = 1;
                if (g[2 * i][k] == mate[j]) cross = 1;
                if (g[mate[i]][k] == mate[j]) same_m = 1;
                if (g[mate[i]][k] == 2 * j) cross_m = 1;
            }
            require_cert(same == same_m && cross == cross_m, "TORUS_INV_FAIL", "inversion failed");
            int val = scale * (same + sign * cross) + ((i == j) ? shift : 0);
            bf_from_i64(&M->a[i][j], (int64_t)val);
        }
    }
}

static void lap_add_edge(Mat *L, size_t u, size_t v, const BigFrac *w) {
    bf_add(&L->a[u][u], &L->a[u][u], w);
    bf_add(&L->a[v][v], &L->a[v][v], w);
    bf_sub(&L->a[u][v], &L->a[u][v], w);
    bf_sub(&L->a[v][u], &L->a[v][u], w);
}

static void build_householder_conj(Mat *out, size_t n, const int *v, const BigFrac *diag) {
    static Mat Q, D, QD;
    int64_t denom = 0;
    for (size_t i = 0; i < n; i++) {
        denom += (int64_t)v[i] * (int64_t)v[i];
    }
    mat_zero(&Q, n);
    mat_zero(&D, n);
    for (size_t i = 0; i < n; i++) {
        bf_copy(&D.a[i][i], &diag[i]);
        for (size_t j = 0; j < n; j++) {
            BigFrac term, base;
            bf_from_i64(&base, (i == j) ? 1 : 0);
            bf_from_i64_pair(&term, 2 * (int64_t)v[i] * (int64_t)v[j], denom);
            bf_sub(&Q.a[i][j], &base, &term);
        }
    }
    mat_mul(&QD, &Q, &D);
    mat_mul(out, &QD, &Q);
}

static void build_signed_cycle(Mat *M, size_t n, bool antiperiodic) {
    mat_zero(M, n);
    for (size_t i = 0; i < n; i++) {
        bf_from_i64(&M->a[i][i], 2);
        size_t nxt = (i + 1) % n;
        int64_t val = (antiperiodic && i == n - 1) ? 1 : -1;
        bf_from_i64(&M->a[i][nxt], val);
        bf_from_i64(&M->a[nxt][i], val);
    }
}

/* ==========================================================================
 * Canonical Certificate Emitter & Verifier
 * ========================================================================== */

static char g_cert_buf[MAX_CERT_BYTES];
static size_t g_cert_len = 0;

static void buf_append(const char *s) {
    size_t sl = strlen(s);
    require_cert(g_cert_len + sl < MAX_CERT_BYTES, "CERT_BUF_OVERFLOW", "certificate buffer overflow");
    memcpy(g_cert_buf + g_cert_len, s, sl);
    g_cert_len += sl;
    g_cert_buf[g_cert_len] = '\0';
}

static void emit_case(const char *group, const char *name, const Mat *M, const BigFrac *a, const BigFrac *b,
                      SpectralCert *out_opt) {
    static SpectralCert cert;
    certify_spectral_interval(&cert, M, a, b);
    if (out_opt != NULL) {
        *out_opt = cert;
    }

    char a_str[MAX_DEC_BUF], b_str[MAX_DEC_BUF];
    (void)bf_to_str(&cert.a, a_str, sizeof(a_str));
    (void)bf_to_str(&cert.b, b_str, sizeof(b_str));

    char mspec[256];
    size_t mp = 0;
    mspec[0] = '\0';
    for (size_t i = 0; i < cert.mult_len; i++) {
        int w = snprintf(mspec + mp, sizeof(mspec) - mp, "%s%dx%d",
                         (i > 0) ? "," : "", cert.mult_m[i], cert.mult_cnt[i]);
        require_cert(w > 0 && mp + (size_t)w < sizeof(mspec), "MSPEC_OVERFLOW", "mspec overflow");
        mp += (size_t)w;
    }

    char line[4096];
    int w = snprintf(
        line, sizeof(line),
        "case %s %s %d %s %s %d %d %d %d %d %d %d %d %d %d %d %d %d 1 %s %s\n",
        group, name, cert.dim, a_str, b_str,
        cert.distinct_total, cert.distinct_open, cert.total_open,
        cert.mult_left, cert.mult_right, cert.total_half_open, cert.total_closed,
        cert.n_pos, cert.n_neg, cert.n_zero,
        cert.hermite_win.n_pos, cert.hermite_win.n_neg, cert.hermite_win.n_zero,
        mspec, cert.charpoly_sha16
    );
    require_cert(w > 0 && (size_t)w < sizeof(line), "LINE_OVERFLOW", "case line overflow");
    buf_append(line);
}

static bool mat_eq(const Mat *A, const Mat *B) {
    if (A->n != B->n) return false;
    for (size_t i = 0; i < A->n; i++) {
        for (size_t j = 0; j < A->n; j++) {
            if (!bf_eq(&A->a[i][j], &B->a[i][j])) return false;
        }
    }
    return true;
}

static uint64_t g_lcg = LCG_SEED;

static uint64_t lcg_next_u64(void) {
    g_lcg = LCG_MULT * g_lcg + LCG_INC;
    return g_lcg;
}

static int64_t lcg_next_int(int64_t lo, int64_t hi) {
    uint64_t span = (uint64_t)(hi - lo + 1);
    return lo + (int64_t)((lcg_next_u64() >> 16) % span);
}

static void build_canonical_certificate(void) {
    static Mat M, M_pqm, M_pqp, M_rqm, M_rqp, M_plm, M_plp, M_rlm, M_rlp;
    static SpectralCert c_pqm, c_rqm, c_plm, c_rlm, c_tmp;
    BigFrac a, b, w;

    g_cert_len = 0;
    g_cert_buf[0] = '\0';
    buf_append("graph-fab-sturm-v1\n");

    /* 1. Torus 4x4 parity blocks (8 cases) */
    build_torus_parity_block(&M_pqm, false, 1, 3, -1);
    bf_from_i64(&a, 0); bf_from_i64(&b, 1);
    emit_case("torus", "torus_pristine_Q_minus", &M_pqm, &a, &b, &c_pqm);

    build_torus_parity_block(&M_pqp, false, 1, 3, 1);
    emit_case("torus", "torus_pristine_Q_plus", &M_pqp, &a, &b, NULL);

    build_torus_parity_block(&M_rqm, true, 1, 3, -1);
    bf_from_i64_pair(&a, 1, 12); bf_from_i64_pair(&b, 1, 11);
    emit_case("torus", "torus_rotated_Q_minus", &M_rqm, &a, &b, &c_rqm);

    build_torus_parity_block(&M_rqp, true, 1, 3, 1);
    bf_from_i64(&a, 0); bf_from_i64(&b, 1);
    emit_case("torus", "torus_rotated_Q_plus", &M_rqp, &a, &b, NULL);

    build_torus_parity_block(&M_plm, false, -1, 3, -1);
    bf_from_i64_pair(&a, 7639, 10000); bf_from_i64_pair(&b, 764, 1000);
    emit_case("torus", "torus_pristine_L_minus", &M_plm, &a, &b, &c_plm);

    build_torus_parity_block(&M_plp, false, -1, 3, 1);
    emit_case("torus", "torus_pristine_L_plus", &M_plp, &a, &b, NULL);

    build_torus_parity_block(&M_rlm, true, -1, 3, -1);
    bf_from_i64_pair(&a, 6289, 10000); bf_from_i64_pair(&b, 629, 1000);
    emit_case("torus", "torus_rotated_L_minus", &M_rlm, &a, &b, &c_rlm);

    build_torus_parity_block(&M_rlp, true, -1, 3, 1);
    bf_from_i64_pair(&a, 7639, 10000); bf_from_i64_pair(&b, 764, 1000);
    emit_case("torus", "torus_rotated_L_plus", &M_rlp, &a, &b, NULL);

    /* 2. Fabrication Laplacians, trusses, and signed cycles (8 cases) */
    mat_zero(&M, 8);
    bf_from_i64(&w, 1);
    {
        static const size_t le[10][2] = {
            {0,1},{1,2},{2,3},{4,5},{5,6},{6,7},{0,4},{1,5},{2,6},{3,7}
        };
        for (size_t i = 0; i < 10; i++) lap_add_edge(&M, le[i][0], le[i][1], &w);
    }
    bf_from_i64_pair(&a, 585, 1000); bf_from_i64_pair(&b, 586, 1000);
    emit_case("fab", "fab_ladder_8", &M, &a, &b, NULL);

    mat_zero(&M, 6);
    {
        static const size_t de[6][2] = {{0,1},{1,2},{0,2},{3,4},{4,5},{3,5}};
        for (size_t i = 0; i < 6; i++) lap_add_edge(&M, de[i][0], de[i][1], &w);
    }
    bf_from_i64(&a, 0); bf_from_i64(&b, 3);
    emit_case("fab", "fab_disconnected_2comp_6", &M, &a, &b, NULL);

    static Mat K_braced;
    mat_zero(&K_braced, 4);
    {
        static const int bars[5][4] = {
            {0, 1, 0, 0}, {0, 0, 0, 1}, {-1, 0, 1, 0}, {0, 0, 1, 1}, {1, -1, 0, 0}
        };
        static const int kb[5] = {4, 4, 4, 1, 1};
        for (size_t bi = 0; bi < 5; bi++) {
            for (size_t i = 0; i < 4; i++) {
                for (size_t j = 0; j < 4; j++) {
                    BigFrac t;
                    bf_from_i64(&t, (int64_t)kb[bi] * bars[bi][i] * bars[bi][j]);
                    bf_add(&K_braced.a[i][j], &K_braced.a[i][j], &t);
                }
            }
        }
    }
    bf_from_i64(&a, 0); bf_from_i64(&b, 2);
    emit_case("fab", "fab_braced_truss_4", &K_braced, &a, &b, NULL);

    mat_zero(&M, 4);
    {
        static const int ubars[3][4] = {{0, 1, 0, 0}, {0, 0, 0, 1}, {-1, 0, 1, 0}};
        for (size_t bi = 0; bi < 3; bi++) {
            for (size_t i = 0; i < 4; i++) {
                for (size_t j = 0; j < 4; j++) {
                    BigFrac t;
                    bf_from_i64(&t, (int64_t)4 * ubars[bi][i] * ubars[bi][j]);
                    bf_add(&M.a[i][j], &M.a[i][j], &t);
                }
            }
        }
    }
    bf_from_i64(&a, 0); bf_from_i64(&b, 4);
    emit_case("fab", "fab_mechanism_frame_4", &M, &a, &b, NULL);

    mat_copy(&M, &K_braced);
    {
        BigFrac six;
        bf_from_i64(&six, 6);
        bf_sub(&M.a[0][0], &M.a[0][0], &six);
        bf_sub(&M.a[2][2], &M.a[2][2], &six);
    }
    bf_from_i64(&a, -10); bf_from_i64(&b, 0);
    emit_case("fab", "fab_buckled_frame_4", &M, &a, &b, NULL);

    static Mat L_c6;
    mat_zero(&L_c6, 6);
    for (size_t i = 0; i < 6; i++) lap_add_edge(&L_c6, i, (i + 1) % 6, &w);
    bf_from_i64(&a, 0); bf_from_i64(&b, 1);
    emit_case("fab", "fab_c6_ring_6", &L_c6, &a, &b, NULL);

    build_signed_cycle(&M, 5, false);
    bf_from_i64(&a, 0); bf_from_i64_pair(&b, 12, 25);
    emit_case("fab", "fab_signed_cycle_5_periodic", &M, &a, &b, NULL);

    build_signed_cycle(&M, 5, true);
    emit_case("fab", "fab_signed_cycle_5_antiperiodic", &M, &a, &b, NULL);

    /* 3. Adversarial Float64 Traps (5 cases) */
    {
        static const int v5[5] = {1, 1, 1, 1, 2};
        BigFrac d5[5];
        bf_from_i64(&d5[0], 0);
        bf_from_i64(&d5[1], 1000);
        bf_from_i64_pair(&d5[2], 2001, 2);
        bf_from_i64(&d5[3], INT64_C(1) << 47);
        bf_from_i64(&d5[4], (INT64_C(1) << 48) - (INT64_C(1) << 46));
        build_householder_conj(&M, 5, v5, d5);
        bf_from_i64_pair(&a, 999999, 1000);
        bf_from_i64_pair(&b, 1000001, 1000);
        emit_case("trap", "trap_exact64_psd_cliff", &M, &a, &b, NULL);

        bf_from_i64(&d5[0], 0);
        bf_from_i64(&d5[1], 1000);
        bf_from_i64(&d5[2], 1001);
        bf_from_i64(&d5[3], (INT64_C(1) << 48) - (INT64_C(1) << 46));
        bf_from_i64(&d5[4], INT64_C(1) << 48);
        build_householder_conj(&M, 5, v5, d5);
        bf_from_i64(&a, 999); bf_from_i64(&b, 1000);
        emit_case("trap", "trap_exact64_cluster_1000_1001", &M, &a, &b, NULL);
    }
    {
        static const int v4[4] = {1, 2, 3, 1};
        BigFrac d4[4];
        bf_from_i64_pair(&d4[0], -1, INT64_C(10000000000));
        bf_from_i64(&d4[1], 1);
        bf_from_i64(&d4[2], INT64_C(1000000000));
        bf_from_i64(&d4[3], INT64_C(2000000000));
        build_householder_conj(&M, 4, v4, d4);
        bf_from_i64(&a, -1); bf_from_i64(&b, 0);
        emit_case("trap", "trap_ghost_negative_buckling", &M, &a, &b, NULL);

        bf_from_i64(&d4[0], 1);
        bf_from_i64_pair(&d4[1], INT64_C(10000000001), INT64_C(10000000000));
        bf_from_i64(&d4[2], INT64_C(1000000000));
        bf_from_i64(&d4[3], INT64_C(1000000001));
        build_householder_conj(&M, 4, v4, d4);
        bf_from_i64_pair(&a, INT64_C(99999999999), INT64_C(100000000000));
        bf_from_i64_pair(&b, INT64_C(20000000001), INT64_C(20000000000));
        emit_case("trap", "trap_clustered_modes_1e_10", &M, &a, &b, NULL);
    }
    static Mat L_weak;
    mat_zero(&L_weak, 4);
    {
        BigFrac wstiff, whinge;
        bf_from_i64(&wstiff, INT64_C(1000000000));
        bf_from_i64_pair(&whinge, 1, INT64_C(1000000000));
        lap_add_edge(&L_weak, 0, 1, &wstiff);
        lap_add_edge(&L_weak, 2, 3, &wstiff);
        lap_add_edge(&L_weak, 0, 2, &whinge);
    }
    bf_from_i64(&a, 0); bf_from_i64_pair(&b, 1, INT64_C(100000000));
    emit_case("trap", "trap_weak_bridge_laplacian", &L_weak, &a, &b, NULL);

    /* 4. Matched Random Nulls: 25 Laplacians + 25 symmetric rational */
    g_lcg = LCG_SEED;
    for (int idx = 0; idx < 25; idx++) {
        size_t n = (size_t)(4 + (idx % 5));
        mat_zero(&M, n);
        for (size_t u = 0; u < n; u++) {
            for (size_t v = u + 1; v < n; v++) {
                int64_t r = lcg_next_int(0, 9);
                if (r < 4) {
                    int64_t w_num = lcg_next_int(1, 4);
                    int64_t w_den = (idx % 3 != 0) ? 1 : 2;
                    BigFrac ew;
                    bf_from_i64_pair(&ew, w_num, w_den);
                    lap_add_edge(&M, u, v, &ew);
                }
            }
        }
        int64_t a_num = lcg_next_int(0, 3);
        int64_t width = lcg_next_int(1, 6);
        bf_from_i64_pair(&a, a_num, 2);
        bf_from_i64_pair(&b, a_num + width, 2);
        char cname[64];
        (void)snprintf(cname, sizeof(cname), "null_lap_%02d_n%zu", idx, n);
        emit_case("null_lap", cname, &M, &a, &b, NULL);
    }

    for (int idx = 0; idx < 25; idx++) {
        size_t n = (size_t)(3 + (idx % 4));
        mat_zero(&M, n);
        int64_t den = (idx % 2 == 0) ? 1 : 2;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i; j < n; j++) {
                BigFrac val;
                bf_from_i64_pair(&val, lcg_next_int(-3, 3), den);
                bf_copy(&M.a[i][j], &val);
                bf_copy(&M.a[j][i], &val);
            }
        }
        int64_t a_num = lcg_next_int(-4, 1);
        int64_t width = lcg_next_int(1, 5);
        bf_from_i64_pair(&a, a_num, 2);
        bf_from_i64_pair(&b, a_num + width, 2);
        char cname[64];
        (void)snprintf(cname, sizeof(cname), "null_sym_%02d_n%zu", idx, n);
        emit_case("null_sym", cname, &M, &a, &b, NULL);
    }

    /* 5. 12 explicit negative / degenerate / zero-diagonal / endpoint controls */
    mat_zero(&M, 2);
    bf_from_i64(&M.a[0][1], 3); bf_from_i64(&M.a[1][0], 3);
    bf_from_i64(&a, -4); bf_from_i64(&b, 0);
    emit_case("ctrl", "ctrl_zero_diag_2x2_indef", &M, &a, &b, NULL);

    mat_zero(&M, 4);
    {
        static const int zd4[4][4] = {
            {0, 1, 2, -1}, {1, 0, 0, 2}, {2, 0, 0, 1}, {-1, 2, 1, 0}
        };
        for (size_t i = 0; i < 4; i++)
            for (size_t j = 0; j < 4; j++)
                bf_from_i64(&M.a[i][j], zd4[i][j]);
    }
    bf_from_i64(&a, -2); bf_from_i64(&b, 2);
    emit_case("ctrl", "ctrl_zero_diag_4x4_indef", &M, &a, &b, NULL);

    mat_zero(&M, 4);
    for (size_t u = 0; u < 4; u++)
        for (size_t v = u + 1; v < 4; v++)
            lap_add_edge(&M, u, v, &w);
    for (size_t i = 0; i < 4; i++) {
        for (size_t j = 0; j < 4; j++) {
            bf_neg(&M.a[i][j]);
            if (i == j) {
                BigFrac one;
                bf_from_i64(&one, 1);
                bf_sub(&M.a[i][j], &M.a[i][j], &one);
            }
        }
    }
    bf_from_i64(&a, -6); bf_from_i64(&b, 0);
    emit_case("ctrl", "ctrl_neg_definite_4", &M, &a, &b, NULL);

    mat_zero(&M, 5);
    for (size_t i = 0; i < 5; i++) bf_from_i64(&M.a[i][i], 2);
    bf_from_i64(&a, 1); bf_from_i64(&b, 2);
    emit_case("ctrl", "ctrl_scalar_mult_5", &M, &a, &b, NULL);

    mat_zero(&M, 4);
    bf_from_i64(&a, -1); bf_from_i64(&b, 1);
    emit_case("ctrl", "ctrl_zero_matrix_4", &M, &a, &b, NULL);

    mat_zero(&M, 4);
    {
        static const int vr1[4] = {1, 2, -1, 1};
        for (size_t i = 0; i < 4; i++)
            for (size_t j = 0; j < 4; j++)
                bf_from_i64(&M.a[i][j], (int64_t)vr1[i] * vr1[j]);
    }
    bf_from_i64(&a, 0); bf_from_i64(&b, 7);
    emit_case("ctrl", "ctrl_rank1_projector_4", &M, &a, &b, NULL);

    {
        static const int ones4[4] = {1, 1, 1, 1};
        BigFrac d4[4];
        bf_from_i64(&d4[0], 1); bf_from_i64(&d4[1], 2); bf_from_i64(&d4[2], 3); bf_from_i64(&d4[3], 4);
        build_householder_conj(&M, 4, ones4, d4);
        bf_from_i64(&a, 1); bf_from_i64(&b, 4);
        emit_case("ctrl", "ctrl_endpoint_both_4", &M, &a, &b, NULL);

        bf_from_i64(&d4[0], 0); bf_from_i64(&d4[1], 2); bf_from_i64(&d4[2], 3); bf_from_i64(&d4[3], 3);
        build_householder_conj(&M, 4, ones4, d4);
        bf_from_i64(&a, 1); bf_from_i64(&b, 3);
        emit_case("ctrl", "ctrl_endpoint_mult2_right", &M, &a, &b, NULL);

        bf_from_i64(&d4[0], 1); bf_from_i64(&d4[1], 1); bf_from_i64(&d4[2], 2); bf_from_i64(&d4[3], 5);
        build_householder_conj(&M, 4, ones4, d4);
        bf_from_i64(&a, 1); bf_from_i64(&b, 4);
        emit_case("ctrl", "ctrl_endpoint_mult2_left", &M, &a, &b, NULL);
    }

    mat_zero(&M, 5);
    {
        static const int wd[5] = {2, 1, 0, 1, 2};
        for (size_t i = 0; i < 5; i++) {
            bf_from_i64(&M.a[i][i], wd[i]);
            if (i + 1 < 5) {
                bf_from_i64(&M.a[i][i + 1], 1);
                bf_from_i64(&M.a[i + 1][i], 1);
            }
        }
    }
    bf_from_i64(&a, 0); bf_from_i64(&b, 3);
    emit_case("ctrl", "ctrl_wilkinson_tridiag_5", &M, &a, &b, NULL);

    {
        BigFrac sh;
        bf_from_i64_pair(&sh, 3, 2);
        mat_shift(&M, &L_c6, &sh);
        bf_from_i64(&a, -2); bf_from_i64(&b, 1);
        emit_case("ctrl", "ctrl_nonpsd_c6_shifted", &M, &a, &b, NULL);
    }

    mat_zero(&M, 6);
    for (size_t u = 0; u < 6; u++)
        for (size_t v = u + 1; v < 6; v++)
            lap_add_edge(&M, u, v, &w);
    bf_from_i64(&a, 0); bf_from_i64(&b, 6);
    emit_case("ctrl", "ctrl_complete_k6_mult5", &M, &a, &b, NULL);

    /* Torus structural invariants and spectral-gap enclosures */
    int q_plus_eq = mat_eq(&M_pqp, &M_rqp) ? 1 : 0;
    int l_plus_eq = mat_eq(&M_plp, &M_rlp) ? 1 : 0;
    require_cert(q_plus_eq == 1 && l_plus_eq == 1, "TORUS_PLUS_SECTOR_BROKEN", "+1 sector not invariant");

    int q_c0_4_eq = 1, l_c0_4_eq = 1;
    for (size_t i = 0; i < 5; i++) {
        if (!bf_eq(&c_pqm.charpoly.c[i], &c_rqm.charpoly.c[i])) q_c0_4_eq = 0;
        if (!bf_eq(&c_plm.charpoly.c[i], &c_rlm.charpoly.c[i])) l_c0_4_eq = 0;
    }
    BigFrac dc5_q, dc5_l, m4, p4;
    bf_sub(&dc5_q, &c_rqm.charpoly.c[5], &c_pqm.charpoly.c[5]);
    bf_sub(&dc5_l, &c_rlm.charpoly.c[5], &c_plm.charpoly.c[5]);
    bf_from_i64(&m4, -4); bf_from_i64(&p4, 4);
    require_cert(q_c0_4_eq == 1 && l_c0_4_eq == 1 && bf_eq(&dc5_q, &m4) && bf_eq(&dc5_l, &p4),
                 "TORUS_MOMENT_SEPARATION_FAIL", "unexpected c_0..c_5 separation");

    int g_qrot, g_lpm, g_lpp, g_lrm, g_lrp, g_weak;
    bf_from_i64_pair(&a, 17, 200); bf_from_i64_pair(&b, 851, 10000);
    certify_spectral_gap(&c_tmp, &M_rqm, &a, &b); g_qrot = c_tmp.total_half_open;

    bf_from_i64_pair(&a, 7639, 10000); bf_from_i64_pair(&b, 764, 1000);
    certify_spectral_gap(&c_tmp, &M_plm, &a, &b); g_lpm = c_tmp.total_half_open;
    certify_spectral_gap(&c_tmp, &M_plp, &a, &b); g_lpp = c_tmp.total_half_open;

    bf_from_i64_pair(&a, 6289, 10000); bf_from_i64_pair(&b, 629, 1000);
    certify_spectral_gap(&c_tmp, &M_rlm, &a, &b); g_lrm = c_tmp.total_half_open;

    bf_from_i64_pair(&a, 7639, 10000); bf_from_i64_pair(&b, 764, 1000);
    certify_spectral_gap(&c_tmp, &M_rlp, &a, &b); g_lrp = c_tmp.total_half_open;

    bf_from_i64_pair(&a, 9, INT64_C(10000000000));
    bf_from_i64_pair(&b, 11, INT64_C(10000000000));
    certify_spectral_gap(&c_tmp, &L_weak, &a, &b); g_weak = c_tmp.total_half_open;

    char dq_s[64], dl_s[64], tline[512];
    (void)bf_to_str(&dc5_q, dq_s, sizeof(dq_s));
    (void)bf_to_str(&dc5_l, dl_s, sizeof(dl_s));
    (void)snprintf(
        tline, sizeof(tline),
        "torus_invariants %d %d %d %d %s %s %d %d %d %d %d\n",
        q_plus_eq, l_plus_eq, q_c0_4_eq, l_c0_4_eq, dq_s, dl_s,
        g_qrot, g_lpm + g_lpp, g_lrm, g_lrp, g_weak
    );
    buf_append(tline);

    /* Moment-ambiguity signed-cycle 5x5 witness */
    static Poly p_per, p_anti;
    static BigFrac m_per[MAX_MOMENTS], m_anti[MAX_MOMENTS];
    build_signed_cycle(&M, 5, false);
    characteristic_polynomial(&p_per, &M);
    newton_moments(m_per, &p_per);

    build_signed_cycle(&M, 5, true);
    characteristic_polynomial(&p_anti, &M);
    newton_moments(m_anti, &p_anti);

    for (size_t i = 0; i < 5; i++) {
        require_cert(bf_eq(&m_per[i], &m_anti[i]), "SIGNED_CYCLE_MOMENT_FAIL", "m_0..m_4 differ");
    }
    BigFrac diff5, twenty;
    bf_sub(&diff5, &m_anti[5], &m_per[5]);
    bf_from_i64(&twenty, 20);
    require_cert(bf_eq(&diff5, &twenty), "SIGNED_CYCLE_MOMENT_FAIL", "m_5 diff != +20");

    buf_append("signed_cycle_5");
    for (size_t i = 1; i <= 5; i++) {
        char mb[64];
        (void)bf_to_str(&m_per[i], mb, sizeof(mb));
        buf_append(" ");
        buf_append(mb);
    }
    {
        char mb[64];
        (void)bf_to_str(&m_anti[5], mb, sizeof(mb));
        buf_append(" ");
        buf_append(mb);
        buf_append("\n");
    }

    buf_append("summary total=83 torus=8 fab=8 trap=5 null_lap=25 null_sym=25 ctrl=12\n");

    Sha256Ctx bctx;
    sha256_init(&bctx);
    sha256_update(&bctx, (const uint8_t *)g_cert_buf, g_cert_len);
    char body_hex[65];
    sha256_final_hex(&bctx, body_hex);
    buf_append("sha256 ");
    buf_append(body_hex);
    buf_append("\n");
}

static char g_in_buf[MAX_CERT_BYTES + 2];

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--emit") == 0) {
        build_canonical_certificate();
        if (fwrite(g_cert_buf, 1, g_cert_len, stdout) != g_cert_len) {
            return 2;
        }
        return 0;
    }
    if (argc == 2 && strcmp(argv[1], "--verify") == 0) {
        size_t nread = fread(g_in_buf, 1, MAX_CERT_BYTES + 1, stdin);
        if (ferror(stdin) || nread == 0 || nread > MAX_CERT_BYTES) {
            (void)fputs("REJECT\n", stdout);
            return 1;
        }
        for (size_t i = 0; i < nread; i++) {
            if (g_in_buf[i] == '\r' || g_in_buf[i] == '\0') {
                (void)fputs("REJECT\n", stdout);
                return 1;
            }
        }
        build_canonical_certificate();
        if (nread == g_cert_len && memcmp(g_in_buf, g_cert_buf, g_cert_len) == 0) {
            (void)fputs("ACCEPT\n", stdout);
            return 0;
        }
        (void)fputs("REJECT\n", stdout);
        return 1;
    }
    (void)fputs("usage: sturm_habicht_oracle [--emit | --verify]\n", stderr);
    return 2;
}
