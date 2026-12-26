
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern "C" {

//// Sort and order
//------------------
SEXP do_find_interval(SEXP x, SEXP breaks, SEXP left_open, SEXP num_threads);
SEXP do_partition_by_breaks(
	SEXP x,
	SEXP breaks, 
	SEXP left_open,
	SEXP offset, 
	SEXP num_threads);
SEXP do_partition_by_group(
	SEXP x,
	SEXP group, 
	SEXP ugroup,
	SEXP offset, 
	SEXP num_threads);
SEXP do_bucketsort(
	SEXP x,
	SEXP breaks, 
	SEXP left_open,
	SEXP offset, 
	SEXP num_threads);
SEXP do_map_argsort(SEXP x, SEXP global, SEXP offset, SEXP num_threads);
SEXP do_qorder(SEXP x);
SEXP do_qsort(SEXP x);
SEXP do_qselect(SEXP x, SEXP k);
SEXP do_qmedian(SEXP x);
SEXP do_qmad(SEXP x, SEXP center, SEXP constant);

//// Extrema
//-----------
SEXP do_argmaxs(SEXP keys, SEXP x, SEXP offset, SEXP num_threads);
SEXP do_argmins(SEXP keys, SEXP x, SEXP offset, SEXP num_threads);

//// Streaming statistics
//-----------------------
SEXP do_merge_stats(SEXP x, SEXP y);
SEXP do_group_stats(SEXP x, SEXP group, SEXP ugroup);

//// Vector statistics
//-----------------------
SEXP do_vec_stats(SEXP x, SEXP stat, SEXP offset, SEXP num_threads);
SEXP do_vec_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group,
	SEXP ugroup,
	SEXP offset,
	SEXP num_threads);

//// Matrix statistics
//-----------------------
SEXP do_col_stats(SEXP x, SEXP stat, SEXP num_threads);
SEXP do_col_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group,
	SEXP ugroup,
	SEXP num_threads);
SEXP do_row_stats(SEXP x, SEXP stat, SEXP num_threads);
SEXP do_row_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group,
	SEXP ugroup,
	SEXP num_threads);

//// Search and nearest neighbors
//--------------------------------
SEXP do_bsearch(
	SEXP query,
	SEXP table,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP nomatch,
	SEXP num_threads);
SEXP do_bsearch_aggregate(
	SEXP query,
	SEXP table,
	SEXP values,
	SEXP stat,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads);
SEXP do_kdtree(SEXP table);
SEXP do_kdsearch(
	SEXP query,
	SEXP tree,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads);
SEXP do_kdsearch_aggregate(
	SEXP query,
	SEXP tree,
	SEXP values,
	SEXP stat,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads);
SEXP do_knnsearch(
	SEXP query,
	SEXP tree,
	SEXP k,
	SEXP p,
	SEXP num_threads);

//// Signal processing
//---------------------
SEXP do_filt1_mean(SEXP y, SEXP k);
SEXP do_filt1_conv(SEXP y, SEXP w);

//// Peak processing
//------------------
SEXP do_peaks_find(SEXP y, SEXP k);
SEXP do_peaks_snrs(SEXP y, SEXP k, SEXP method, SEXP wlen);
SEXP do_peaks_prominences(SEXP y, SEXP k, SEXP wlen);
SEXP do_peaks_widths(SEXP y, SEXP x, SEXP k, SEXP fmax);
SEXP do_peaks_areas(SEXP y, SEXP x, SEXP k);
SEXP do_peaks_summary(
	SEXP y, 
	SEXP x, 
	SEXP k, 
	SEXP method, 
	SEXP wlen, 
	SEXP fmax,
	SEXP sizes,
	SEXP num_threads);

//// Test expressions
//--------------------
SEXP do_test_expression(SEXP x, SEXP index);

//// Register with R
//--------------------
#define CALLDEF(name, n)  {#name, (DL_FUNC) &name, n}

static const R_CallMethodDef callMethods[] = {
	// Sort and order
	CALLDEF(do_find_interval, 4),
	CALLDEF(do_partition_by_breaks, 5),
	CALLDEF(do_partition_by_group, 5),
	CALLDEF(do_bucketsort, 5),
	CALLDEF(do_map_argsort, 4),
	CALLDEF(do_qorder, 1),
	CALLDEF(do_qsort, 1),
	CALLDEF(do_qselect, 2),
	CALLDEF(do_qmedian, 1),
	CALLDEF(do_qmad, 3),
	CALLDEF(do_argmaxs, 4),
	CALLDEF(do_argmins, 4),
	// Streaming statistics
	CALLDEF(do_merge_stats, 2),
	CALLDEF(do_group_stats, 3),
	// Vector statistics
	CALLDEF(do_vec_stats, 4),
	CALLDEF(do_vec_group_stats, 6),
	// Matrix statistics
	CALLDEF(do_col_stats, 3),
	CALLDEF(do_col_group_stats, 5),
	CALLDEF(do_row_stats, 3),
	CALLDEF(do_row_group_stats, 5),
	// Search and nearest neighbors
	CALLDEF(do_bsearch, 7),
	CALLDEF(do_bsearch_aggregate, 8),
	CALLDEF(do_kdtree, 1),
	CALLDEF(do_kdsearch, 6),
	CALLDEF(do_kdsearch_aggregate, 8),
	CALLDEF(do_knnsearch, 5),
	// Signal processing
	CALLDEF(do_filt1_mean, 2),
	CALLDEF(do_filt1_conv, 2),
	// Peak processing
	CALLDEF(do_peaks_find, 2),
	CALLDEF(do_peaks_snrs, 4),
	CALLDEF(do_peaks_prominences, 3),
	CALLDEF(do_peaks_widths, 4),
	CALLDEF(do_peaks_areas, 3),
	CALLDEF(do_peaks_summary, 8),
	// Test expressions
	CALLDEF(do_test_expression, 2),
	{NULL, NULL, 0}
};

void R_init_CardinalCore(DllInfo * info)
{
	R_registerRoutines(info, NULL, callMethods, NULL, NULL);
}

} // extern "C"
