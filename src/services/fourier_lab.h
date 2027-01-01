#ifndef FOURIER_LAB_H
#define FOURIER_LAB_H

#include "qfft.h"
#include <stdbool.h>
#include <stddef.h>

#define FLAB_EPI_N 64
#define FLAB_SIG_N 128
#define FLAB_IMG_N 32

typedef struct {
    int freq;
    double amp;
    double phase;
} Epicycle;

void flab_preset_contour(int preset_id, double *xs, double *ys, size_t n);
bool flab_build_epicycles(const double *xs, const double *ys, size_t n, Epicycle *out_epi);
void flab_eval_epicycle_point(const Epicycle *epi, size_t count, double t, double *ox, double *oy);

void flab_make_noisy_audio(double *clean_ref, double *noisy, size_t n);
bool flab_audio_denoise(const double *noisy, double *clean, double *mag_before, double *mag_after, size_t n, double threshold);

void flab_make_cocktail_mix(double *s1_ref, double *s2_ref, double *mix, size_t n);
bool flab_cocktail_separate(const double *mix, double *src1, double *src2, size_t n, size_t split_bin);

void flab_make_test_image(double *img, size_t n);
bool flab_image_compress(const double *img_in, double *img_out, size_t n, double keep_ratio, double *out_mse);
bool flab_conv2d_fft(const double *img, const double *kernel, size_t ksize, double *out, size_t n);
bool flab_conv2d_spatial(const double *img, const double *kernel, size_t ksize, double *out, size_t n);

#endif