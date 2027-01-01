#include "fourier_lab.h"
#include <math.h>
#include <string.h>

void flab_preset_contour(int preset_id, double *xs, double *ys, size_t n) {
    if (xs == NULL || ys == NULL || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        double t = (2.0 * QFFT_PI * (double)i) / (double)n;
        if (preset_id == 0) {
            double s = sin(t);
            xs[i] = 16.0 * s * s * s * 7.5;
            ys[i] = -(13.0 * cos(t) - 5.0 * cos(2.0 * t) - 2.0 * cos(3.0 * t) - cos(4.0 * t)) * 7.5;
        } else {
            double r = (i % 8 < 4) ? 120.0 : 52.0;
            xs[i] = r * cos(t);
            ys[i] = r * sin(t);
        }
    }
}

bool flab_build_epicycles(const double *xs, const double *ys, size_t n, Epicycle *out_epi) {
    if (xs == NULL || ys == NULL || out_epi == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_1D) {
        return false;
    }
    FComplex buf[QFFT_MAX_1D];
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(xs[i]) || !isfinite(ys[i])) return false;
        buf[i] = fc_make(xs[i], ys[i]);
    }
    qfft_transform(buf, n, false);
    for (size_t k = 0; k < n; k++) {
        int freq = (k <= n / 2) ? (int)k : (int)k - (int)n;
        out_epi[k].freq = freq;
        out_epi[k].amp = fc_abs(buf[k]) / (double)n;
        out_epi[k].phase = fc_arg(buf[k]);
    }
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            if (out_epi[j].amp > out_epi[i].amp) {
                Epicycle tmp = out_epi[i];
                out_epi[i] = out_epi[j];
                out_epi[j] = tmp;
            }
        }
    }
    return true;
}

void flab_eval_epicycle_point(const Epicycle *epi, size_t count, double t, double *ox, double *oy) {
    if (epi == NULL || ox == NULL || oy == NULL) return;
    double x = 0.0, y = 0.0;
    for (size_t i = 0; i < count; i++) {
        double ang = (double)epi[i].freq * t + epi[i].phase;
        x += epi[i].amp * cos(ang);
        y += epi[i].amp * sin(ang);
    }
    *ox = x;
    *oy = y;
}

void flab_make_noisy_audio(double *clean_ref, double *noisy, size_t n) {
    if (clean_ref == NULL || noisy == NULL || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        double t = (2.0 * QFFT_PI * (double)i) / (double)n;
        double sig = sin(3.0 * t) + 0.5 * cos(6.0 * t);
        double nz = 0.35 * sin(29.0 * t) + 0.3 * cos(41.0 * t) + 0.25 * sin(53.0 * t);
        clean_ref[i] = sig;
        noisy[i] = sig + nz;
    }
}

bool flab_audio_denoise(const double *noisy, double *clean, double *mag_before, double *mag_after, size_t n, double threshold) {
    if (noisy == NULL || clean == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_1D || !isfinite(threshold) || threshold < 0.0) {
        return false;
    }
    FComplex buf[QFFT_MAX_1D];
    for (size_t i = 0; i < n; i++) buf[i] = fc_make(noisy[i], 0.0);
    qfft_transform(buf, n, false);
    for (size_t i = 0; i < n; i++) {
        double m = fc_abs(buf[i]);
        if (mag_before != NULL) mag_before[i] = m;
        if (m < threshold) buf[i] = fc_make(0.0, 0.0);
        if (mag_after != NULL) mag_after[i] = fc_abs(buf[i]);
    }
    qfft_transform(buf, n, true);
    for (size_t i = 0; i < n; i++) clean[i] = buf[i].re;
    return true;
}

void flab_make_cocktail_mix(double *s1_ref, double *s2_ref, double *mix, size_t n) {
    if (s1_ref == NULL || s2_ref == NULL || mix == NULL || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        double t = (2.0 * QFFT_PI * (double)i) / (double)n;
        s1_ref[i] = sin(2.0 * t) + 0.4 * sin(4.0 * t);
        s2_ref[i] = 0.8 * cos(18.0 * t) + 0.4 * sin(24.0 * t);
        mix[i] = s1_ref[i] + s2_ref[i];
    }
}

bool flab_cocktail_separate(const double *mix, double *src1, double *src2, size_t n, size_t split_bin) {
    if (mix == NULL || src1 == NULL || src2 == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_1D || split_bin == 0 || split_bin >= n / 2) {
        return false;
    }
    FComplex b1[QFFT_MAX_1D];
    FComplex b2[QFFT_MAX_1D];
    for (size_t i = 0; i < n; i++) b1[i] = fc_make(mix[i], 0.0);
    qfft_transform(b1, n, false);
    memcpy(b2, b1, sizeof(FComplex) * n);
    for (size_t k = 0; k < n; k++) {
        size_t dist = (k <= n / 2) ? k : (n - k);
        if (dist > split_bin) b1[k] = fc_make(0.0, 0.0);
        else b2[k] = fc_make(0.0, 0.0);
    }
    qfft_transform(b1, n, true);
    qfft_transform(b2, n, true);
    for (size_t i = 0; i < n; i++) {
        src1[i] = b1[i].re;
        src2[i] = b2[i].re;
    }
    return true;
}

void flab_make_test_image(double *img, size_t n) {
    if (img == NULL || n == 0) return;
    for (size_t y = 0; y < n; y++) {
        for (size_t x = 0; x < n; x++) {
            double dx = (double)x - (double)n * 0.35;
            double dy = (double)y - (double)n * 0.35;
            double v = 0.1;
            if (dx * dx + dy * dy < (double)(n * n) * 0.05) v = 0.95;
            if (x > n / 2 && x < (n * 7) / 8 && y > n / 2 && y < (n * 7) / 8) v = 0.75;
            img[y * n + x] = v;
        }
    }
}

bool flab_image_compress(const double *img_in, double *img_out, size_t n, double keep_ratio, double *out_mse) {
    if (img_in == NULL || img_out == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_2D || !isfinite(keep_ratio) || keep_ratio <= 0.0 || keep_ratio > 1.0) {
        return false;
    }
    size_t total = n * n;
    FComplex grid[QFFT_MAX_2D * QFFT_MAX_2D];
    double mags[QFFT_MAX_2D * QFFT_MAX_2D];
    for (size_t i = 0; i < total; i++) grid[i] = fc_make(img_in[i], 0.0);
    qfft_2d(grid, n, false);
    for (size_t i = 0; i < total; i++) mags[i] = fc_abs(grid[i]);

    for (size_t i = 0; i < total; i++) {
        for (size_t j = i + 1; j < total; j++) {
            if (mags[j] > mags[i]) {
                double t = mags[i]; mags[i] = mags[j]; mags[j] = t;
            }
        }
    }
    size_t keep_idx = (size_t)(keep_ratio * (double)(total - 1));
    double thresh = mags[keep_idx];
    for (size_t i = 0; i < total; i++) {
        if (fc_abs(grid[i]) < thresh) grid[i] = fc_make(0.0, 0.0);
    }
    qfft_2d(grid, n, true);
    double mse = 0.0;
    for (size_t i = 0; i < total; i++) {
        img_out[i] = grid[i].re;
        double d = img_in[i] - img_out[i];
        mse += d * d;
    }
    if (out_mse != NULL) *out_mse = mse / (double)total;
    return true;
}

bool flab_conv2d_fft(const double *img, const double *kernel, size_t ksize, double *out, size_t n) {
    if (img == NULL || kernel == NULL || out == NULL || !qfft_is_pow2(n) || n > QFFT_MAX_2D || ksize == 0 || ksize > n) {
        return false;
    }
    size_t total = n * n;
    FComplex ibuf[QFFT_MAX_2D * QFFT_MAX_2D];
    FComplex kbuf[QFFT_MAX_2D * QFFT_MAX_2D];
    memset(kbuf, 0, sizeof(FComplex) * total);
    for (size_t i = 0; i < total; i++) ibuf[i] = fc_make(img[i], 0.0);
    for (size_t ky = 0; ky < ksize; ky++) {
        for (size_t kx = 0; kx < ksize; kx++) {
            kbuf[ky * n + kx] = fc_make(kernel[ky * ksize + kx], 0.0);
        }
    }
    qfft_2d(ibuf, n, false);
    qfft_2d(kbuf, n, false);
    for (size_t i = 0; i < total; i++) ibuf[i] = fc_mul(ibuf[i], kbuf[i]);
    qfft_2d(ibuf, n, true);
    for (size_t i = 0; i < total; i++) out[i] = ibuf[i].re;
    return true;
}

bool flab_conv2d_spatial(const double *img, const double *kernel, size_t ksize, double *out, size_t n) {
    if (img == NULL || kernel == NULL || out == NULL || n == 0 || ksize == 0 || ksize > n) {
        return false;
    }
    for (size_t y = 0; y < n; y++) {
        for (size_t x = 0; x < n; x++) {
            double s = 0.0;
            for (size_t ky = 0; ky < ksize; ky++) {
                for (size_t kx = 0; kx < ksize; kx++) {
                    size_t iy = (y + n - ky) % n;
                    size_t ix = (x + n - kx) % n;
                    s += img[iy * n + ix] * kernel[ky * ksize + kx];
                }
            }
            out[y * n + x] = s;
        }
    }
    return true;
}