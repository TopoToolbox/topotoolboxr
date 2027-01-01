#include <stddef.h>
#include <stdint.h>
#include <R.h>

#include "topotoolbox.h"

#include "topotoolboxr.h"

// Grayscale reconstruction by dilation. The marker is updated in place.
void wrap_reconstruct(float *markerR, float *maskR, int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};

  reconstruct(markerR, maskR, dims);
}

// Hybrid reconstruction. The flag is 1 if the algorithm did not converge.
void wrap_reconstruct_hybrid(float *markerR, float *maskR, int *dimsR,
                             int *flagR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};

  ptrdiff_t *queue = R_Calloc(dims[0] * dims[1], ptrdiff_t);

  flagR[0] = reconstruct_hybrid(markerR, queue, maskR, dims);

  R_Free(queue);
}
