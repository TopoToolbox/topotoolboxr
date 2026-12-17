// Wrappers for the stream network functions of libtopotoolbox.
//
// All wrappers follow the conventions of the other wrap_*.c files: they are
// called through .C(), receive R integers for the edge lists and convert
// them to ptrdiff_t before calling libtopotoolbox. Edge lists are 0-based.

#include <stddef.h>
#include <stdint.h>
#include <R.h>

#include "topotoolbox.h"
#include "topotoolboxr.h"

// Convert an R integer vector to a newly allocated ptrdiff_t vector
static ptrdiff_t *to_ptrdiff(const int *x, ptrdiff_t n) {
  ptrdiff_t *y = R_Calloc(n > 0 ? n : 1, ptrdiff_t);
  for (ptrdiff_t i = 0; i < n; i++) {
    y[i] = (ptrdiff_t)x[i];
  }
  return y;
}

// Wrappers for functions with the signature
// f(float *output, float *input, ptrdiff_t *source, ptrdiff_t *target,
//   ptrdiff_t edge_count)
#define WRAP_TRAVERSE_F32(NAME)                                              \
  void wrap_##NAME(float *outputR, float *inputR, int *sourceR, int *targetR, \
                   int *edge_countR) {                                       \
    ptrdiff_t ne = (ptrdiff_t)edge_countR[0];                                \
    ptrdiff_t *source = to_ptrdiff(sourceR, ne);                             \
    ptrdiff_t *target = to_ptrdiff(targetR, ne);                             \
    NAME(outputR, inputR, source, target, ne);                               \
    R_Free(source);                                                          \
    R_Free(target);                                                          \
  }

WRAP_TRAVERSE_F32(traverse_down_f32_max_add)
WRAP_TRAVERSE_F32(traverse_up_f32_max_add)
WRAP_TRAVERSE_F32(traverse_down_f32_min_add)
WRAP_TRAVERSE_F32(traverse_down_f32_strahler)

// Boolean semiring traversals. R integers are signed, so the values are
// copied into uint32_t arrays and back.
#define WRAP_TRAVERSE_U32(NAME)                                              \
  void wrap_##NAME(int *outputR, int *inputR, int *sourceR, int *targetR,    \
                   int *node_countR, int *edge_countR) {                     \
    ptrdiff_t nn = (ptrdiff_t)node_countR[0];                                \
    ptrdiff_t ne = (ptrdiff_t)edge_countR[0];                                \
    ptrdiff_t *source = to_ptrdiff(sourceR, ne);                             \
    ptrdiff_t *target = to_ptrdiff(targetR, ne);                             \
    uint32_t *out = R_Calloc(nn > 0 ? nn : 1, uint32_t);                     \
    uint32_t *in = R_Calloc(ne > 0 ? ne : 1, uint32_t);                      \
    for (ptrdiff_t i = 0; i < nn; i++) out[i] = (uint32_t)outputR[i];        \
    for (ptrdiff_t i = 0; i < ne; i++) in[i] = (uint32_t)inputR[i];          \
    NAME(out, in, source, target, ne);                                       \
    for (ptrdiff_t i = 0; i < nn; i++) outputR[i] = (int)out[i];             \
    R_Free(source);                                                          \
    R_Free(target);                                                          \
    R_Free(out);                                                             \
    R_Free(in);                                                              \
  }

WRAP_TRAVERSE_U32(traverse_up_u32_or_and)
WRAP_TRAVERSE_U32(traverse_down_u32_or_and)

void wrap_edgelist_degree(int *indegreeR, int *outdegreeR, int *sourceR,
                          int *targetR, int *node_countR, int *edge_countR) {
  ptrdiff_t nn = (ptrdiff_t)node_countR[0];
  ptrdiff_t ne = (ptrdiff_t)edge_countR[0];
  ptrdiff_t *source = to_ptrdiff(sourceR, ne);
  ptrdiff_t *target = to_ptrdiff(targetR, ne);
  uint8_t *indeg = R_Calloc(nn > 0 ? nn : 1, uint8_t);
  uint8_t *outdeg = R_Calloc(nn > 0 ? nn : 1, uint8_t);

  edgelist_degree(indeg, outdeg, source, target, nn, ne);

  for (ptrdiff_t i = 0; i < nn; i++) {
    indegreeR[i] = (int)indeg[i];
    outdegreeR[i] = (int)outdeg[i];
  }
  R_Free(source);
  R_Free(target);
  R_Free(indeg);
  R_Free(outdeg);
}

void wrap_streamquad_trapz_f64(double *integralR, double *integrandR,
                               int *sourceR, int *targetR, float *weightR,
                               int *edge_countR) {
  ptrdiff_t ne = (ptrdiff_t)edge_countR[0];
  ptrdiff_t *source = to_ptrdiff(sourceR, ne);
  ptrdiff_t *target = to_ptrdiff(targetR, ne);
  streamquad_trapz_f64(integralR, integrandR, source, target, weightR, ne);
  R_Free(source);
  R_Free(target);
}

void wrap_propagatevaluesupstream_f64(double *dataR, int *sourceR,
                                      int *targetR, int *edge_countR) {
  ptrdiff_t ne = (ptrdiff_t)edge_countR[0];
  ptrdiff_t *source = to_ptrdiff(sourceR, ne);
  ptrdiff_t *target = to_ptrdiff(targetR, ne);
  propagatevaluesupstream_f64(dataR, source, target, ne);
  R_Free(source);
  R_Free(target);
}

// Lower convex envelope of the stream profiles. `elevation` is modified in
// place. The intermediate arrays are allocated here.
void wrap_lowerenv(float *elevationR, int *knickpointsR, float *distanceR,
                   int *sourceR, int *targetR, int *edge_countR,
                   int *node_countR) {
  ptrdiff_t ne = (ptrdiff_t)edge_countR[0];
  ptrdiff_t nn = (ptrdiff_t)node_countR[0];
  ptrdiff_t *source = to_ptrdiff(sourceR, ne);
  ptrdiff_t *target = to_ptrdiff(targetR, ne);
  uint8_t *knickpoints = R_Calloc(nn > 0 ? nn : 1, uint8_t);
  uint8_t *onenvelope = R_Calloc(nn > 0 ? nn : 1, uint8_t);
  ptrdiff_t *ix = R_Calloc(nn > 0 ? nn : 1, ptrdiff_t);
  for (ptrdiff_t i = 0; i < nn; i++) {
    knickpoints[i] = knickpointsR[i] != 0;
  }

  lowerenv(elevationR, knickpoints, distanceR, ix, onenvelope, source, target,
           ne, nn);

  R_Free(source);
  R_Free(target);
  R_Free(knickpoints);
  R_Free(onenvelope);
  R_Free(ix);
}
