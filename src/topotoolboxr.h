#ifndef TOPOTOOLBOXR_H
#define TOPOTOOLBOXR_H

void wrap_has_topotoolbox(int *a);

void wrap_hillshade(float *outputR, float *dxR, float *dyR, float *demR, float *azimuthR, float *altitudeR, float *cellsizeR, int *dimsR);

void wrap_hillshade_fused(float *outputR, float *demR, float *azimuthR, float *altitudeR, float *cellsizeR, int *dimsR);

void wrap_gradient8(float *outputR,float *demR, float *cellsizeR,int *use_mpR, int* dimsR);

void wrap_fillsinks(float *output, float *dem, int *bcR, int *dimsR);

void wrap_fillsinks_hybrid(float *output, float *dem, int *bcR, int *dimsR);

void wrap_reconstruct(float *markerR, float *maskR, int *dimsR);

void wrap_reconstruct_hybrid(float *markerR, float *maskR, int *dimsR, int *flagR);

void wrap_gwdt_computecosts(float *costsR, int *flatsR, float *original_demR, float *filled_demR, int *dimsR);

void wrap_gwdt(float *distR, float *costsR, int *flatsR, int *dimsR);

void wrap_flow_routing_d8_carve(int *sourceR, int *directionR, float *demR, float *distR, int *flatsR, int *dimsR);

void wrap_dinf_directions(int *directionR, float *propR, float *demR, int *dimsR);

void wrap_dinf_flats(int *rdirectionR, int *directionR, float *demR, int *dimsR);

void wrap_dinf_edgelist(int *sourceR, int *targetR, int *streamR, float *fractionR, int *edge_countR, int *directionR, float *propR, int *rdirectionR, int *dimsR);

void wrap_flow_routing_d8_edgelist(int *edge_countR, int *sourceR, int *targetR, int *nodeR, int *directionR, int *dimsR);

void wrap_flow_accumulation_edgelist(float *accR, int *sourceR, int *targetR, float *fractionR, float *weightR, int *edge_countR, int *dimsR);

// Stream network wrappers (wrap_stream.c)
void wrap_traverse_down_f32_max_add(float *outputR, float *inputR, int *sourceR, int *targetR, int *edge_countR);
void wrap_traverse_up_f32_max_add(float *outputR, float *inputR, int *sourceR, int *targetR, int *edge_countR);
void wrap_traverse_down_f32_min_add(float *outputR, float *inputR, int *sourceR, int *targetR, int *edge_countR);
void wrap_traverse_down_f32_strahler(float *outputR, float *inputR, int *sourceR, int *targetR, int *edge_countR);
void wrap_traverse_up_u32_or_and(int *outputR, int *inputR, int *sourceR, int *targetR, int *node_countR, int *edge_countR);
void wrap_traverse_down_u32_or_and(int *outputR, int *inputR, int *sourceR, int *targetR, int *node_countR, int *edge_countR);
void wrap_edgelist_degree(int *indegreeR, int *outdegreeR, int *sourceR, int *targetR, int *node_countR, int *edge_countR);
void wrap_streamquad_trapz_f64(double *integralR, double *integrandR, int *sourceR, int *targetR, float *weightR, int *edge_countR);
void wrap_propagatevaluesupstream_f64(double *dataR, int *sourceR, int *targetR, int *edge_countR);

void wrap_lowerenv(float *elevationR, int *knickpointsR, float *distanceR, int *sourceR, int *targetR, int *edge_countR, int *node_countR);

// Value filters (wrap_filters.c)
void wrap_min_filter(float *outputR, float *demR, int *seR, int *io_dimsR, int *se_dimsR);
void wrap_max_filter(float *outputR, float *demR, int *seR, int *io_dimsR, int *se_dimsR);
void wrap_min_filter_square(float *outputR, float *demR, int *widthR, int *io_dimsR);
void wrap_max_filter_square(float *outputR, float *demR, int *widthR, int *io_dimsR);

// Second-order gradient (wrap_gradient_secondorder.c)
void wrap_gradient_secondorder(float *p0R, float *p1R, float *demR, float *cellsizeR, int *dimsR);

// Excess topography (wrap_excesstopography.c)
void wrap_excesstopography(float *excess, float *dem, float *threshold_slopes, float *cellsize, int *dimsR);
void wrap_excesstopography_fmm2d(float *excess, float *dem, float *threshold_slopes, float *cellsize, int *dimsR);
void wrap_excesstopography_fmm3d(float *excess, float *dem, float *lithstack, float *threshold_slopes, float *cellsize, int *dimsR, int *nlayersR);

#endif // TOPOTOOLBOXR_H
