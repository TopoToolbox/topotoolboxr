// Wrapper for the second-order gradient of libtopotoolbox, called through
// .C(). The grids are row-major, so dims = {ncols, nrows}.

#include <R.h>
#include <stddef.h>
#include <stdint.h>

#include "topotoolbox.h"
#include "topotoolboxr.h"

void wrap_gradient_secondorder(float *p0R, float *p1R, float *demR,
                               float *cellsizeR, int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  gradient_secondorder(p0R, p1R, demR, *cellsizeR, dims);
}
