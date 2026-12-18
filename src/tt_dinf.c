// dinf.c and helpers/edgeset.c of libtopotoolbox are missing from the list of
// sources in libtopotoolbox/src/Makefile, which builds the static library for
// this package. They are therefore compiled here. If they are added to the
// Makefile, the linker keeps using the copy in the library and this file can
// be removed.

#include "libs/libtopotoolbox/src/dinf.c"
#include "libs/libtopotoolbox/src/helpers/edgeset.c"
