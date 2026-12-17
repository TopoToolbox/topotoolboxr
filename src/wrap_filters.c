// Wrappers for the value filters of libtopotoolbox (min and max filters).
//
// The wrappers are called through .C(). The grids are row-major, so the
// dimensions are passed as {ncols, nrows}. Structuring elements are passed
// as R integers and converted to uint8_t.

#include <R.h>
#include <stddef.h>
#include <stdint.h>

#include "topotoolbox.h"
#include "topotoolboxr.h"

static uint8_t *to_uint8(const int *x, ptrdiff_t n) {
  uint8_t *y = R_Calloc(n > 0 ? n : 1, uint8_t);
  for (ptrdiff_t i = 0; i < n; i++) {
    y[i] = x[i] != 0;
  }
  return y;
}

#define WRAP_FILTER(NAME)                                                   \
  void wrap_##NAME(float *outputR, float *demR, int *seR, int *io_dimsR,    \
                   int *se_dimsR) {                                         \
    ptrdiff_t io_dims[2] = {io_dimsR[0], io_dimsR[1]};                      \
    ptrdiff_t se_dims[3] = {se_dimsR[0], se_dimsR[1], 1};                   \
    uint8_t *se = to_uint8(seR, se_dims[0] * se_dims[1]);                   \
    NAME(outputR, demR, se, io_dims, se_dims);                              \
    R_Free(se);                                                             \
  }

WRAP_FILTER(min_filter)
WRAP_FILTER(max_filter)

#define WRAP_FILTER_SQUARE(NAME)                                            \
  void wrap_##NAME(float *outputR, float *demR, int *widthR,                \
                   int *io_dimsR) {                                         \
    ptrdiff_t io_dims[2] = {io_dimsR[0], io_dimsR[1]};                      \
    float *tmp = R_Calloc(io_dims[0] * io_dims[1], float);                  \
    NAME(outputR, demR, tmp, (uint8_t)widthR[0], io_dims);                  \
    R_Free(tmp);                                                            \
  }

WRAP_FILTER_SQUARE(min_filter_square)
WRAP_FILTER_SQUARE(max_filter_square)
