#include "qfft.h"
#include <math.h>
#include <string.h>

FComplex fc_make(double re, double im) {
    FComplex z = {re, im};
    return z;
}

FComplex fc_add(FComplex a, FComplex b) {
    return fc_make(a.re + b.re, a.im + b.im);
}

FComplex fc_sub(FComplex a, FComplex b) {
    return fc_make(a.re - b.re, a.im - b.im);
}

FComplex fc_mul(FComplex a, FComplex b) {
    return fc_make(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

double fc_abs(FComplex a) {
    return sqrt(a.re * a.re + a.im * a.im);
}

double fc_arg(FComplex a) {
    return atan2(a.im, a.re);
}

bool qfft_is_pow2(size_t n) {
    return n > 0 && (n & (n - 1)) == 0;
}

bool qfft_transform(FComplex *buf, size_t n, bool inverse) {
    if (buf == NULL || !qfft_is_pow2(n)) {
        return false;
    }
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            FComplex tmp = buf[i];
            buf[i] = buf[j];
            buf[j] = tmp;
        }
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = (inverse ? 2.0 : -2.0) * QFFT_PI / (double)len;
        FComplex wlen = fc_make(cos(ang), sin(ang));
        for (size_t i = 0; i < n; i += len) {
            FComplex w = fc_make(1.0, 0.0);
            for (size_t j = 0; j < len / 2; j++) {
                FComplex u = buf[i + j];
                FComplex v = fc_mul(buf[i + j + len / 2], w);
                buf[i + j] = fc_add(u, v);
                buf[i + j + len / 2] = fc_sub(u, v);
                w = fc_mul(w, wlen);
            }
        }
    }
    if (inverse) {
        for (size_t i = 0; i < n; i++) {
            buf[i].re /= (double)n;
            buf[i].im /= (double)n;
        }
    }
    return true;
}

bool qfft_2d(FComplex *grid, size_t n, bool inverse) {
    if (grid == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_2D) {
        return false;
    }
    FComplex col[QFFT_MAX_2D];
    for (size_t y = 0; y < n; y++) {
        qfft_transform(&grid[y * n], n, inverse);
    }
    for (size_t x = 0; x < n; x++) {
        for (size_t y = 0; y < n; y++) col[y] = grid[y * n + x];
        qfft_transform(col, n, inverse);
        for (size_t y = 0; y < n; y++) grid[y * n + x] = col[y];
    }
    return true;
}

bool qfft_poly_mul(const double *a, size_t na, const double *b, size_t nb, double *out, size_t out_cap, size_t *out_len) {
    if (a == NULL || b == NULL || out == NULL || na == 0 || nb == 0) {
        return false;
    }
    size_t res_len = na + nb - 1;
    if (out_cap < res_len) {
        return false;
    }
    size_t n = 1;
    while (n < res_len) n <<= 1;
    if (n > QFFT_MAX_1D) {
        return false;
    }
    FComplex fa[QFFT_MAX_1D];
    FComplex fb[QFFT_MAX_1D];
    memset(fa, 0, sizeof(FComplex) * n);
    memset(fb, 0, sizeof(FComplex) * n);
    for (size_t i = 0; i < na; i++) fa[i] = fc_make(a[i], 0.0);
    for (size_t i = 0; i < nb; i++) fb[i] = fc_make(b[i], 0.0);
    qfft_transform(fa, n, false);
    qfft_transform(fb, n, false);
    for (size_t i = 0; i < n; i++) fa[i] = fc_mul(fa[i], fb[i]);
    qfft_transform(fa, n, true);
    for (size_t i = 0; i < res_len; i++) out[i] = fa[i].re;
    if (out_len != NULL) *out_len = res_len;
    return true;
}