#include <R.h>
#include <stddef.h>
#include <stdint.h>

#include "topotoolbox.h"
#include "topotoolboxr.h"

void wrap_excesstopography(float *excess, float *dem, float *threshold_slopes,
                           float *cellsize, int *dimsR) {
  // Transformation of integers and array allocation
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};

  // Call libtopotoolbox
  excesstopography_fsm2d(excess, dem, threshold_slopes, *cellsize, dims);
}

// Fast marching method with spatially variable threshold slopes. The storage
// of the priority queue is allocated here.
void wrap_excesstopography_fmm2d(float *excess, float *dem,
                                 float *threshold_slopes, float *cellsize,
                                 int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  ptrdiff_t n = dims[0] * dims[1];
  ptrdiff_t *heap = R_Calloc(n, ptrdiff_t);
  ptrdiff_t *back = R_Calloc(n, ptrdiff_t);

  excesstopography_fmm2d(excess, heap, back, dem, threshold_slopes,
                         *cellsize, dims);

  R_Free(heap);
  R_Free(back);
}

// Fast marching method with a stack of lithological layers. `lithstack` holds
// the elevation of the top of each layer with the layers of a cell stored
// next to each other, and `threshold_slopes` has one value per layer, from
// the bottom to the top layer.
void wrap_excesstopography_fmm3d(float *excess, float *dem, float *lithstack,
                                 float *threshold_slopes, float *cellsize,
                                 int *dimsR, int *nlayersR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  ptrdiff_t n = dims[0] * dims[1];
  ptrdiff_t *heap = R_Calloc(n, ptrdiff_t);
  ptrdiff_t *back = R_Calloc(n, ptrdiff_t);

  excesstopography_fmm3d(excess, heap, back, dem, lithstack, threshold_slopes,
                         *cellsize, dims, (ptrdiff_t)nlayersR[0]);

  R_Free(heap);
  R_Free(back);
}
