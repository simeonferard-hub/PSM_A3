#include "qfft.h"
#include "unity.h"
#include <math.h>

void setUp(void) {}
void tearDown(void) {}

void test_fft_1d_and_2d(void) {
    TEST_ASSERT_FALSE(qfft_is_pow2(0));
    TEST_ASSERT_FALSE(qfft_is_pow2(6));
    TEST_ASSERT_TRUE(qfft_is_pow2(8));
    TEST_ASSERT_FALSE(qfft_transform(NULL, 8, false));

    FComplex x[8];
    for (size_t i = 0; i < 8; i++) x[i] = fc_make((double)i + 1.0, 0.0);
    TEST_ASSERT_TRUE(qfft_transform(x, 8, false));
    TEST_ASSERT_TRUE(qfft_transform(x, 8, true));
    for (size_t i = 0; i < 8; i++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-6, (double)i + 1.0, x[i].re);
        TEST_ASSERT_DOUBLE_WITHIN(1e-6, 0.0, x[i].im);
    }

    TEST_ASSERT_FALSE(qfft_2d(NULL, 4, false));
    TEST_ASSERT_FALSE(qfft_2d(x, 64, false));
    FComplex g[16];
    for (size_t i = 0; i < 16; i++) g[i] = fc_make((double)i, 0.0);
    TEST_ASSERT_TRUE(qfft_2d(g, 4, false));
    TEST_ASSERT_TRUE(qfft_2d(g, 4, true));
    for (size_t i = 0; i < 16; i++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-6, (double)i, g[i].re);
    }
}

void test_poly_mul_fast(void) {
    double a[3] = {1.0, 2.0, 3.0};
    double b[3] = {4.0, 5.0, 6.0};
    double out[8];
    size_t len = 0;
    TEST_ASSERT_FALSE(qfft_poly_mul(NULL, 3, b, 3, out, 8, &len));
    TEST_ASSERT_FALSE(qfft_poly_mul(a, 3, b, 3, out, 2, &len));
    TEST_ASSERT_FALSE(qfft_poly_mul(a, 400, b, 400, out, 900, &len));
    TEST_ASSERT_TRUE(qfft_poly_mul(a, 3, b, 3, out, 8, &len));
    TEST_ASSERT_EQUAL_UINT(5, len);
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, 4.0, out[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, 13.0, out[1]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, 28.0, out[2]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, 27.0, out[3]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, 18.0, out[4]);
    TEST_ASSERT_TRUE(qfft_poly_mul(a, 3, b, 3, out, 8, NULL));
}

int main(void) {
    UNITY_BEGIN();
    RUN_TEST(test_fft_1d_and_2d);
    RUN_TEST(test_poly_mul_fast);
    return UNITY_END();
}