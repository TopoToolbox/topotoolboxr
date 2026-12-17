// value_filters.c of libtopotoolbox is missing from the list of sources in
// libtopotoolbox/src/Makefile, which builds the static library for this
// package. It is therefore compiled here. If it is added to the Makefile,
// the linker keeps using this copy and this file can be removed.

#include "libs/libtopotoolbox/src/value_filters.c"
