#ifndef QFFT_H
#define QFFT_H

#include <stdbool.h>
#include <stddef.h>

#define QFFT_PI 3.14159265358979323846
#define QFFT_MAX_1D 512
#define QFFT_MAX_2D 32

typedef struct {
    double re;
    double im;
} FComplex;

FComplex fc_make(double re, double im);
FComplex fc_add(FComplex a, FComplex b);
FComplex fc_sub(FComplex a, FComplex b);
FComplex fc_mul(FComplex a, FComplex b);
double fc_abs(FComplex a);
double fc_arg(FComplex a);
bool qfft_is_pow2(size_t n);
bool qfft_transform(FComplex *buf, size_t n, bool inverse);
bool qfft_2d(FComplex *grid, size_t n, bool inverse);
bool qfft_poly_mul(const double *a, size_t na, const double *b, size_t nb, double *out, size_t out_cap, size_t *out_len);

#endif