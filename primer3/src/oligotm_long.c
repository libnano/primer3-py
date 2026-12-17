/*
 * Compiles Primer3's oligotm.c with a higher length limit.
 *
 * By default, oligotm() returns an error for sequences longer than 36 bases,
 * the longest primer that Primer3 designs. `calc_tm` uses the nearest-neighbor
 * model for up to `max_nn_length` bases (60 by default), so it needs a higher
 * limit. 10000 is the longest sequence that thal() accepts (THAL_MAX_SEQ).
 *
 * The design code in libprimer3.cc keeps its own limit of 36 bases.
 */
#define MAX_PRIMER_LENGTH 10000
#include "oligotm.c"
