#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <R.h>

#include "topotoolbox.h"
#include "topotoolboxr.h"

// Wrappers for D-infinity flow routing. The data are row-major (order = 1)
// because of terra. The routing is done in three steps from R:
//   1. wrap_dinf_directions: direction bitmap and flow proportions
//   2. wrap_dinf_flats: direction bitmap of the resolved flats
//   3. wrap_dinf_edgelist: merged, topologically sorted edge list with weights

#define DINF_ORDER 1

void wrap_dinf_directions(int *directionR, float *propR, float *demR,
                          int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  ptrdiff_t n = dims[0] * dims[1];
  uint8_t *direction = R_Calloc(n, uint8_t);

  flow_routing_dinf_directions(direction, propR, demR, dims, DINF_ORDER);

  for (ptrdiff_t i = 0; i < n; i++) directionR[i] = (int)direction[i];
  R_Free(direction);
}

void wrap_dinf_flats(int *rdirectionR, int *directionR, float *demR,
                     int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  ptrdiff_t n = dims[0] * dims[1];
  uint8_t *rdirection = R_Calloc(n, uint8_t);
  uint8_t *resolved = R_Calloc(n, uint8_t);
  float *path_distance = R_Calloc(n, float);
  ptrdiff_t *heap = R_Calloc(n, ptrdiff_t);
  ptrdiff_t *back = R_Calloc(n, ptrdiff_t);

  // Pixels with a flow direction and missing values count as resolved
  for (ptrdiff_t i = 0; i < n; i++) {
    resolved[i] = (isnan(demR[i]) || directionR[i] != 0) ? 0xff : 0;
  }

  resolve_flats_shortest_path(rdirection, resolved, path_distance, heap, back,
                              demR, dims, DINF_ORDER);

  for (ptrdiff_t i = 0; i < n; i++) rdirectionR[i] = (int)rdirection[i];

  R_Free(rdirection);
  R_Free(resolved);
  R_Free(path_distance);
  R_Free(heap);
  R_Free(back);
}

// edge_countR is the number of edges of the merged edge set, which R counts
// from the bitmaps. It is checked here against the library.
void wrap_dinf_edgelist(int *sourceR, int *targetR, int *streamR,
                        float *fractionR, int *edge_countR, int *directionR,
                        float *propR, int *rdirectionR, int *dimsR) {
  ptrdiff_t dims[2] = {dimsR[0], dimsR[1]};
  ptrdiff_t n = dims[0] * dims[1];

  uint8_t *direction = R_Calloc(n, uint8_t);
  uint8_t *rdirection = R_Calloc(n, uint8_t);
  for (ptrdiff_t i = 0; i < n; i++) {
    direction[i] = (uint8_t)directionR[i];
    rdirection[i] = (uint8_t)rdirectionR[i];
  }

  // Weights of the D-infinity edges
  ptrdiff_t count1 = edgeset_count(direction, dims);
  float *weight = R_Calloc(count1 > 0 ? count1 : 1, float);
  flow_routing_dinf_weights(weight, direction, propR, dims);

  // Weights of the edges that resolve flats
  ptrdiff_t count2 = edgeset_count(rdirection, dims);
  float *rweight = R_Calloc(count2 > 0 ? count2 : 1, float);
  resolve_flats_shortest_path_weights(rweight, count2);

  // Merge the two edge sets. The first bitmap is updated in place.
  ptrdiff_t count = edgeset_count_merged(direction, rdirection, dims);
  if (count != (ptrdiff_t)*edge_countR) {
    R_Free(direction); R_Free(rdirection); R_Free(weight); R_Free(rweight);
    error("Inconsistent number of edges.");
  }
  float *mweight = R_Calloc(count > 0 ? count : 1, float);
  ptrdiff_t *mscan = R_Calloc(n, ptrdiff_t);
  edgeset_merge(mweight, mscan, direction, weight, rdirection, rweight, dims);

  // Topological sort
  ptrdiff_t *stream = R_Calloc(n, ptrdiff_t);
  ptrdiff_t *source = R_Calloc(count > 0 ? count : 1, ptrdiff_t);
  ptrdiff_t *target = R_Calloc(count > 0 ? count : 1, ptrdiff_t);
  float *sweight = R_Calloc(count > 0 ? count : 1, float);
  ptrdiff_t *stack = R_Calloc(n, ptrdiff_t);
  uint8_t *stackdir = R_Calloc(n, uint8_t);
  uint8_t *visited = R_Calloc(n, uint8_t);

  flow_routing_tsort(stream, source, target, sweight, stack, stackdir,
                     direction, mweight, mscan, visited, count, dims,
                     DINF_ORDER);

  for (ptrdiff_t i = 0; i < n; i++) streamR[i] = (int)stream[i];
  for (ptrdiff_t e = 0; e < count; e++) {
    sourceR[e] = (int)source[e];
    targetR[e] = (int)target[e];
    fractionR[e] = sweight[e];
  }

  R_Free(direction); R_Free(rdirection); R_Free(weight); R_Free(rweight);
  R_Free(mweight); R_Free(mscan); R_Free(stream); R_Free(source);
  R_Free(target); R_Free(sweight); R_Free(stack); R_Free(stackdir);
  R_Free(visited);
}
