/* Centered integer convolution. The caller retains the base address of the
   entire output array, including the negative-frequency half. */
#ifndef QAOA_CHECKED_CONV_H
#define QAOA_CHECKED_CONV_H
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#define EX __declspec(dllexport)
#else
#define EX __attribute__((visibility("default")))
#endif
typedef __int128 wide;
_Static_assert(sizeof(wide) == 2*sizeof(uint64_t), "128-bit arithmetic required");
static void limits(const int64_t *p, size_t n, int64_t *lo, int64_t *hi) {
    *lo = *hi = p[0];
    for (size_t i = 1; i < n; ++i) {
        int64_t a = p[2*i];
        if (a < *lo) *lo = a;
        if (a > *hi) *hi = a;
    }
}
/* Each input row contains an offset and an integer weight. All pair sums are
   checked before the first store. No sorted order or 16-byte alignment is
   required. A nonzero status invalidates the entire calculation. */
EX int addconv_checked(const int64_t *x, const int64_t *y, size_t n, size_t m,
                       uint64_t *buf, size_t width, size_t center) {
    if (!x || !y || !buf || !n || !m || !width || center >= width ||
        width > INT32_MAX || n > INT32_MAX || m > INT32_MAX) return 1;
    int64_t xl, xh, yl, yh;
    limits(x, n, &xl, &xh);
    limits(y, m, &yl, &yh);
    if (xl < -(int64_t)width || yl < -(int64_t)width ||
        xh > (int64_t)width || yh > (int64_t)width ||
        (wide)center + xl + yl < 0 || (wide)center + xh + yh >= (wide)width)
        return 2;
    for (size_t i = 0; i < n; ++i) {
        int64_t k = (int64_t)center + x[2*i];
        wide a = x[2*i + 1];
        for (size_t j = 0; j < m; ++j) {
            size_t pos = (size_t)(k + y[2*j]);
            wide old, sum;
            memcpy(&old, buf + 2*pos, sizeof old);
            if (__builtin_add_overflow(old, a * y[2*j + 1], &sum)) return 3;
            memcpy(buf + 2*pos, &sum, sizeof sum);
        }
    }
    return 0;
}
#endif
