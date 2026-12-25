
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include "core.h"
#include "kernels.h"
#include "order.h"
#include "search.h"
#include "signal.h"
#include "peaks.h"
#include "stats.h"

//// Exports
//-----------

extern "C" {

//// Intervals
//------------

SEXP do_find_interval(SEXP x, SEXP breaks, SEXP left_open, SEXP num_threads)
{
	SEXP index = PROTECT(Rf_allocVector(INTSXP, XLENGTH(x)));
	switch(TYPEOF(x))
	{
		case INTSXP:
			compute(
				find_intervals{
					r_vec<int>(index),
					r_vec<int>(x),
					r_vec<int>(breaks),
					static_cast<bool>(Rf_asLogical(left_open))},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				find_intervals{
					r_vec<int>(index),
					r_vec<double>(x),
					r_vec<double>(breaks),
					static_cast<bool>(Rf_asLogical(left_open))},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'keys' must be integer or double");
	}
	UNPROTECT(1);
	return index;
}

SEXP do_partition_by_breaks(
	SEXP x, 
	SEXP breaks, 
	SEXP left_open, 
	SEXP offset, 
	SEXP num_threads)
{
	R_xlen_t p = XLENGTH(offset) - 1;
	R_xlen_t k = XLENGTH(breaks) + 1;
	SEXP bucket = PROTECT(Rf_allocVector(INTSXP, XLENGTH(x)));
	SEXP index = PROTECT(Rf_allocVector(INTSXP, XLENGTH(x)));
	SEXP xout = PROTECT(Rf_allocVector(TYPEOF(x), XLENGTH(x)));
	SEXP out_offset = PROTECT(Rf_allocVector(INTSXP, k + 1));
	SEXP out_counts = PROTECT(Rf_allocVector(INTSXP, k));
	SEXP out_nobs = PROTECT(Rf_allocVector(INTSXP, k));
	SEXP local_offset = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	SEXP local_counts = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	SEXP local_nobs = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	switch(TYPEOF(x))
	{
		case INTSXP:
			compute(
				find_buckets{
					r_mat<int>(local_counts),
					r_mat<int>(local_nobs),
					r_vecs_pack<int,int>(bucket, offset),
					r_vecs_pack<int,int>(x, offset),
					r_vec<int>(breaks),
					static_cast<bool>(Rf_asLogical(left_open))},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				find_buckets{
					r_mat<int>(local_counts),
					r_mat<int>(local_nobs),
					r_vecs_pack<int,int>(bucket, offset),
					r_vecs_pack<double,int>(x, offset),
					r_vec<double>(breaks),
					static_cast<bool>(Rf_asLogical(left_open))},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	process_bucket_counts(
		r_vec<int>(out_offset),
		r_vec<int>(out_counts),
		r_vec<int>(out_nobs),
		r_mat<int>(local_offset),
		r_mat<int>(local_counts),
		r_mat<int>(local_nobs));
	switch(TYPEOF(x))
	{
		case INTSXP:
			compute(
				permute_buckets{
					r_vec<int>(index),
					r_vec<int>(xout),
					r_vecs_pack<int,int>(x, offset),
					r_vecs_pack<int,int>(bucket, offset),
					r_mat<int>(local_offset)},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				permute_buckets{
					r_vec<int>(index),
					r_vec<double>(xout),
					r_vecs_pack<double,int>(x, offset),
					r_vecs_pack<int,int>(bucket, offset),
					r_mat<int>(local_offset)},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 10));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, xout);
	SET_VECTOR_ELT(out, 2, out_offset);
	SET_VECTOR_ELT(out, 3, out_counts);
	SET_VECTOR_ELT(out, 4, out_nobs);
	SET_VECTOR_ELT(out, 5, bucket);
	SET_VECTOR_ELT(out, 6, local_offset);
	SET_VECTOR_ELT(out, 7, local_counts);
	SET_VECTOR_ELT(out, 8, local_nobs);
	SET_VECTOR_ELT(out, 9, breaks);
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 10));
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("x"));
	SET_STRING_ELT(names, 2, Rf_mkChar("offset"));
	SET_STRING_ELT(names, 3, Rf_mkChar("counts"));
	SET_STRING_ELT(names, 4, Rf_mkChar("nobs"));
	SET_STRING_ELT(names, 5, Rf_mkChar("bucket"));
	SET_STRING_ELT(names, 6, Rf_mkChar("local_offset"));
	SET_STRING_ELT(names, 7, Rf_mkChar("local_counts"));
	SET_STRING_ELT(names, 8, Rf_mkChar("local_nobs"));
	SET_STRING_ELT(names, 9, Rf_mkChar("breaks"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(11);
	return out;
}

SEXP do_partition_by_group(
	SEXP x, 
	SEXP group, 
	SEXP ugroup,
	SEXP offset, 
	SEXP num_threads)
{
	R_xlen_t p = XLENGTH(offset) - 1;
	R_xlen_t k = XLENGTH(ugroup);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, XLENGTH(x)));
	SEXP xout = PROTECT(Rf_allocVector(TYPEOF(x), XLENGTH(x)));
	SEXP out_offset = PROTECT(Rf_allocVector(INTSXP, k + 1));
	SEXP out_counts = PROTECT(Rf_allocVector(INTSXP, k));
	SEXP out_nobs = PROTECT(Rf_allocVector(INTSXP, k));
	SEXP local_offset = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	SEXP local_counts = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	SEXP local_nobs = PROTECT(Rf_allocMatrix(INTSXP, p, k));
	compute(
		count_buckets{
			r_mat<int>(local_counts),
			r_mat<int>(local_nobs),
			r_vecs_pack<int,int>(group, offset)},
		Rf_asInteger(num_threads));
	process_bucket_counts(
		r_vec<int>(out_offset),
		r_vec<int>(out_counts),
		r_vec<int>(out_nobs),
		r_mat<int>(local_offset),
		r_mat<int>(local_counts),
		r_mat<int>(local_nobs));
	switch(TYPEOF(x))
	{
		case INTSXP:
			compute(
				permute_buckets{
					r_vec<int>(index),
					r_vec<int>(xout),
					r_vecs_pack<int,int>(x, offset),
					r_vecs_pack<int,int>(group, offset),
					r_mat<int>(local_offset)},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				permute_buckets{
					r_vec<int>(index),
					r_vec<double>(xout),
					r_vecs_pack<double,int>(x, offset),
					r_vecs_pack<int,int>(group, offset),
					r_mat<int>(local_offset)},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 8));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, xout);
	SET_VECTOR_ELT(out, 2, out_offset);
	SET_VECTOR_ELT(out, 3, out_counts);
	SET_VECTOR_ELT(out, 4, out_nobs);
	SET_VECTOR_ELT(out, 5, local_offset);
	SET_VECTOR_ELT(out, 6, local_counts);
	SET_VECTOR_ELT(out, 7, local_nobs);
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 8));
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("x"));
	SET_STRING_ELT(names, 2, Rf_mkChar("offset"));
	SET_STRING_ELT(names, 3, Rf_mkChar("counts"));
	SET_STRING_ELT(names, 4, Rf_mkChar("nobs"));
	SET_STRING_ELT(names, 5, Rf_mkChar("local_offset"));
	SET_STRING_ELT(names, 6, Rf_mkChar("local_counts"));
	SET_STRING_ELT(names, 7, Rf_mkChar("local_nobs"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(10);
	return out;
}

SEXP do_bucketsort(
	SEXP x, 
	SEXP breaks, 
	SEXP left_open, 
	SEXP offset, 
	SEXP num_threads)
{
	SEXP out = do_partition_by_breaks(x, breaks, left_open, offset, num_threads);
	SEXP index = VECTOR_ELT(out, 0);
	SEXP xout = VECTOR_ELT(out, 1);
	SEXP out_offset = VECTOR_ELT(out, 2);
	switch(TYPEOF(xout))
	{
		case INTSXP:
			compute(
				qsorts_by_key{
					r_vecs_pack<int,int>(xout, out_offset),
					r_vecs_pack<int,int>(index, out_offset)},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				qsorts_by_key{
					r_vecs_pack<double,int>(xout, out_offset),
					r_vecs_pack<int,int>(index, out_offset)},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	return out;
}

//// Quicksort and Quickselect
//----------------------------

SEXP do_qsort(SEXP x)
{
	SEXP xout = PROTECT(Rf_duplicate(x));
	switch(TYPEOF(xout))
	{
		case INTSXP:
			qsort(r_vec<int>(xout));
			break;
		case REALSXP:
			qsort(r_vec<double>(xout));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(1);
	return xout;
}

SEXP do_qorder(SEXP x)
{
	SEXP index = PROTECT(Rf_allocVector(INTSXP, LENGTH(x)));
	switch(TYPEOF(x))
	{
		case INTSXP:
			qsort_index(r_vec<int>(index).fill_seq(), r_vec<int>(x));
			break;
		case REALSXP:
			qsort_index(r_vec<int>(index).fill_seq(), r_vec<double>(x));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	add1(r_vec<int>(index));
	UNPROTECT(1);
	return index;
}

SEXP do_qselect(SEXP x, SEXP k)
{
	SEXP xout = PROTECT(Rf_allocVector(TYPEOF(x), LENGTH(k)));
	for ( R_len_t i = 0; i < LENGTH(k); ++i )
	{
		switch(TYPEOF(x))
		{
			case INTSXP:
				INTEGER(xout)[i] = qselect(r_vec<int>(x), INTEGER_ELT(k, i));
				break;
			case REALSXP:
				REAL(xout)[i] = qselect(r_vec<double>(x), INTEGER_ELT(k, i));
				break;
			default:
				Rf_error("'x' must be integer or double");
		}
	}
	UNPROTECT(1);
	return xout;
}

SEXP do_qmedian(SEXP x)
{
	double median = NA_REAL;
	switch(TYPEOF(x))
	{
		case INTSXP:
			median = qmedian(r_vec<int>(x));
			break;
		case REALSXP:
			median = qmedian(r_vec<double>(x));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	return Rf_ScalarReal(median);
}

SEXP do_qmad(SEXP x, SEXP center, SEXP constant)
{
	double mad = NA_REAL;
	switch(TYPEOF(x))
	{
		case INTSXP:
			mad = qmad(r_vec<int>(x), Rf_asReal(center), Rf_asReal(constant));
			break;
		case REALSXP:
			mad = qmad(r_vec<double>(x), Rf_asReal(center), Rf_asReal(constant));
			break;
		default:
			Rf_error("'x' must be integer or double");
	}
	return Rf_ScalarReal(mad);
}

//// Ordering
//-----------

SEXP do_keysort(SEXP keys, SEXP x, SEXP offset, SEXP num_threads)
{
	SEXP kout = PROTECT(Rf_duplicate(keys));
	SEXP xout = PROTECT(Rf_duplicate(x));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						qsorts_by_key{
							r_vecs_pack<int,int>(kout, offset),
							r_vecs_pack<int,int>(xout, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						qsorts_by_key{
							r_vecs_pack<double,int>(kout, offset),
							r_vecs_pack<int,int>(xout, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						qsorts_by_key{
							r_vecs_pack<int,int>(kout, offset),
							r_vecs_pack<double,int>(xout, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						qsorts_by_key{
							r_vecs_pack<double,int>(kout, offset),
							r_vecs_pack<double,int>(xout, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(2);
	return xout;
}

//// Extrema
//-----------

SEXP do_argmaxs(SEXP keys, SEXP x, SEXP offset, SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocVector(TYPEOF(x), XLENGTH(offset) - 1));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						argmaxs{
							r_vec<int>(xout).fill_na(),
							r_vecs_pack<int,int>(keys, offset),
							r_vecs_pack<int,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						argmaxs{
							r_vec<int>(xout).fill_na(),
							r_vecs_pack<double,int>(keys, offset),
							r_vecs_pack<int,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						argmaxs{
							r_vec<double>(xout).fill_na(),
							r_vecs_pack<int,int>(keys, offset),
							r_vecs_pack<double,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						argmaxs{
							r_vec<double>(xout).fill_na(),
							r_vecs_pack<double,int>(keys, offset),
							r_vecs_pack<double,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(1);
	return xout;
}

SEXP do_argmins(SEXP keys, SEXP x, SEXP offset, SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocVector(TYPEOF(x), XLENGTH(offset) - 1));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						argmins{
							r_vec<int>(xout).fill_na(),
							r_vecs_pack<int,int>(keys, offset),
							r_vecs_pack<int,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						argmins{
							r_vec<int>(xout).fill_na(),
							r_vecs_pack<double,int>(keys, offset),
							r_vecs_pack<int,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(keys))
			{
				case INTSXP:
					compute(
						argmins{
							r_vec<double>(xout).fill_na(),
							r_vecs_pack<int,int>(keys, offset),
							r_vecs_pack<double,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						argmins{
							r_vec<double>(xout).fill_na(),
							r_vecs_pack<double,int>(keys, offset),
							r_vecs_pack<double,int>(x, offset)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'keys' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(1);
	return xout;
}

//// Streaming statistics
//-----------------------

SEXP do_merge_stats(SEXP x, SEXP y)
{
	SEXP nx = Rf_getAttrib(x, Rf_install("nobs"));
	SEXP ny = Rf_getAttrib(y, Rf_install("nobs"));
	if ( TYPEOF(x) != REALSXP || TYPEOF(y) != REALSXP )
		Rf_error("'x' and 'y' must both be doubles");
	if ( TYPEOF(nx) == NILSXP || TYPEOF(ny) == NILSXP )
		Rf_error("nobs(x) and nobs(y) must both exist");
	if ( TYPEOF(nx) != TYPEOF(ny) )
		Rf_error("nobs(x) and nobs(y) must have the same data type");
	SEXP stat = Rf_getAttrib(x, Rf_install("stat"));
	SEXP xout = PROTECT(Rf_duplicate(x));
	switch(TYPEOF(nx))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				auto dst = stream_stats<Sum,double,int>::from(xout);
				auto src = stream_stats<Sum,double,int>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				auto dst = stream_stats<Prod,double,int>::from(xout);
				auto src = stream_stats<Prod,double,int>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				auto dst = stream_stats<Maximum,double,int>::from(xout);
				auto src = stream_stats<Maximum,double,int>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				auto dst = stream_stats<Minimum,double,int>::from(xout);
				auto src = stream_stats<Minimum,double,int>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				auto dst = stream_stats<Mean,double,int>::from(xout);
				auto src = stream_stats<Mean,double,int>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				auto dst = stream_stats<Var,double,int>::from(xout);
				auto src = stream_stats<Var,double,int>::from(y);
				dst.merge(src);
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				auto dst = stream_stats<Sum,double,double>::from(xout);
				auto src = stream_stats<Sum,double,double>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				auto dst = stream_stats<Prod,double,double>::from(xout);
				auto src = stream_stats<Prod,double,double>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				auto dst = stream_stats<Maximum,double,double>::from(xout);
				auto src = stream_stats<Maximum,double,double>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				auto dst = stream_stats<Minimum,double,double>::from(xout);
				auto src = stream_stats<Minimum,double,double>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				auto dst = stream_stats<Mean,double,double>::from(xout);
				auto src = stream_stats<Mean,double,double>::from(y);
				dst.merge(src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				auto dst = stream_stats<Var,double,double>::from(xout);
				auto src = stream_stats<Var,double,double>::from(y);
				dst.merge(src);
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		default:
			Rf_error("nobs(x) and nobs(y) must be integer or double");
	}
	UNPROTECT(1);
	return xout;
}

SEXP do_group_stats(SEXP x, SEXP group, SEXP ugroup)
{
	SEXP nx = Rf_getAttrib(x, Rf_install("nobs"));
	if ( TYPEOF(x) != REALSXP )
		Rf_error("'x' must be a double");
	if ( TYPEOF(nx) == NILSXP )
		Rf_error("nobs(x) must exist");
	int ngroups = LENGTH(ugroup);
	SEXP stat = Rf_getAttrib(x, Rf_install("stat"));
	SEXP xout = PROTECT(Rf_allocVector(REALSXP, ngroups));
	SEXP nobs = PROTECT(Rf_allocVector(TYPEOF(nx), ngroups));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, ngroups));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_NamesSymbol, Rf_coerceVector(ugroup, STRSXP));
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(nx))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				auto dst = stream_stats<Sum,double,int>::from(xout);
				auto src = stream_stats<Sum,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				auto dst = stream_stats<Prod,double,int>::from(xout);
				auto src = stream_stats<Prod,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				auto dst = stream_stats<Maximum,double,int>::from(xout);
				auto src = stream_stats<Maximum,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				auto dst = stream_stats<Minimum,double,int>::from(xout);
				auto src = stream_stats<Minimum,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				auto dst = stream_stats<Mean,double,int>::from(xout);
				auto src = stream_stats<Mean,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				auto dst = stream_stats<Var,double,int>::from(xout);
				auto src = stream_stats<Var,double,int>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				auto dst = stream_stats<Sum,double,double>::from(xout);
				auto src = stream_stats<Sum,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				auto dst = stream_stats<Prod,double,double>::from(xout);
				auto src = stream_stats<Prod,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				auto dst = stream_stats<Maximum,double,double>::from(xout);
				auto src = stream_stats<Maximum,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				auto dst = stream_stats<Minimum,double,double>::from(xout);
				auto src = stream_stats<Minimum,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				auto dst = stream_stats<Mean,double,double>::from(xout);
				auto src = stream_stats<Mean,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				auto dst = stream_stats<Var,double,double>::from(xout);
				auto src = stream_stats<Var,double,double>::from(x);
				dst.fill().scatter_merge(r_vec<int>(group), src);
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		default:
			Rf_error("nobs(x) and nobs(y) must be integer or double");
	}
	UNPROTECT(2);
	return xout;
}

//// Vector statistics
//---------------------

SEXP do_vec_stats(SEXP x, SEXP stat, SEXP offset, SEXP num_threads)
{
	R_xlen_t xlen = XLENGTH(offset) - 1;
	SEXP xout = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP nobs = PROTECT(Rf_allocVector(INTSXP, xlen));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, xlen));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Sum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Prod,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Maximum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Minimum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Mean,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Var,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Sum,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Prod,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Maximum,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Minimum,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Mean,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					vec_stats{
						stream_stats<Var,double,int>::from(xout).fill(),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(2);
	return xout;
}

SEXP do_vec_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group, 
	SEXP ugroup, 
	SEXP offset,
	SEXP num_threads)
{
	R_xlen_t xlen = XLENGTH(offset) - 1;
	SEXP xout = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), xlen));
	SEXP nobs = PROTECT(Rf_allocMatrix(INTSXP, LENGTH(ugroup), xlen));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), xlen));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	SEXP dnms = PROTECT(Rf_allocVector(VECSXP, 2));
	SET_VECTOR_ELT(dnms, 0, Rf_coerceVector(ugroup, STRSXP));
	SET_VECTOR_ELT(dnms, 1, R_NilValue);
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_DimNamesSymbol, dnms);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Sum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Prod,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Maximum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Minimum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Mean,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Var,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<int,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Sum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Prod,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Maximum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Minimum,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Mean,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					vec_scatter_stats{
						nstream_stats<Var,double,int>::from(xout).fill(),
						r_vecs_pack<int,int>(group, offset),
						r_vecs_pack<double,int>(x, offset)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(3);
	return xout;
}

//// Matrix statistics
//---------------------

SEXP do_col_stats(SEXP x, SEXP stat, SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocVector(REALSXP, Rf_ncols(x)));
	SEXP nobs = PROTECT(Rf_allocVector(INTSXP, Rf_ncols(x)));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, Rf_ncols(x)));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	if ( Rf_getAttrib(x, R_DimNamesSymbol) != R_NilValue )
		Rf_setAttrib(xout, R_NamesSymbol, 
			VECTOR_ELT(Rf_getAttrib(x, R_DimNamesSymbol), 1));
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Sum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Prod,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Maximum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Minimum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Mean,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Var,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Sum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Prod,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Maximum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Minimum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Mean,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					col_stats{
						stream_stats<Var,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(2);
	return xout;
}

SEXP do_col_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group, 
	SEXP ugroup, 
	SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), Rf_ncols(x)));
	SEXP nobs = PROTECT(Rf_allocMatrix(INTSXP, LENGTH(ugroup), Rf_ncols(x)));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), Rf_ncols(x)));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	SEXP dnms = PROTECT(Rf_allocVector(VECSXP, 2));
	SET_VECTOR_ELT(dnms, 0, Rf_coerceVector(ugroup, STRSXP));
	if ( Rf_getAttrib(x, R_DimNamesSymbol) != R_NilValue )
		SET_VECTOR_ELT(dnms, 1, VECTOR_ELT(Rf_getAttrib(x, R_DimNamesSymbol), 1));
	else
		SET_VECTOR_ELT(dnms, 1, R_NilValue);
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_DimNamesSymbol, dnms);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Sum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Prod,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Maximum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Minimum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Mean,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Var,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Sum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Prod,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Maximum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Minimum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Mean,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					col_scatter_stats{
						nstream_stats<Var,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(3);
	return xout;
}

SEXP do_row_stats(SEXP x, SEXP stat, SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocVector(REALSXP, Rf_nrows(x)));
	SEXP nobs = PROTECT(Rf_allocVector(INTSXP, Rf_nrows(x)));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, Rf_nrows(x)));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	if ( Rf_getAttrib(x, R_DimNamesSymbol) != R_NilValue )
		Rf_setAttrib(xout, R_NamesSymbol, 
			VECTOR_ELT(Rf_getAttrib(x, R_DimNamesSymbol), 0));
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Sum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Prod,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Maximum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Minimum,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Mean,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Var,int,int>::from(xout).fill(),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Sum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Prod,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Maximum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Minimum,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Mean,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					row_stats{
						stream_stats<Var,double,int>::from(xout).fill(),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(2);
	return xout;
}

SEXP do_row_group_stats(
	SEXP x, 
	SEXP stat, 
	SEXP group, 
	SEXP ugroup, 
	SEXP num_threads)
{
	SEXP xout = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), Rf_nrows(x)));
	SEXP nobs = PROTECT(Rf_allocMatrix(INTSXP, LENGTH(ugroup), Rf_nrows(x)));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocMatrix(REALSXP, LENGTH(ugroup), Rf_nrows(x)));
		Rf_setAttrib(xout, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	SEXP dnms = PROTECT(Rf_allocVector(VECSXP, 2));
	SET_VECTOR_ELT(dnms, 0, Rf_coerceVector(ugroup, STRSXP));
	if ( Rf_getAttrib(x, R_DimNamesSymbol) != R_NilValue )
		SET_VECTOR_ELT(dnms, 1, VECTOR_ELT(Rf_getAttrib(x, R_DimNamesSymbol), 0));
	else
		SET_VECTOR_ELT(dnms, 1, R_NilValue);
	Rf_setAttrib(xout, Rf_install("nobs"), nobs);
	Rf_setAttrib(xout, Rf_install("stat"), stat);
	Rf_setAttrib(xout, R_DimNamesSymbol, dnms);
	Rf_setAttrib(xout, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Sum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Prod,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Maximum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Minimum,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Mean,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Var,int,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<int>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Sum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Prod,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Maximum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Minimum,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Mean,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					row_scatter_stats{
						nstream_stats<Var,double,int>::from(xout).fill(),
						r_vec<int>(group),
						r_mat<double>(x)},
					Rf_asInteger(num_threads));
			}
			else
				Rf_error("unsupported summary statistic");

			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(3);
	return xout;
}

//// Search and nearest neighbors
//-------------------------------

SEXP do_bsearch(
	SEXP query,
	SEXP table,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP nomatch,
	SEXP num_threads)
{
	if ( TYPEOF(query) != TYPEOF(table) )
		Rf_error("'query' and 'table' must have the same data type");
	SEXP index = PROTECT(Rf_allocVector(INTSXP, LENGTH(query)));
	switch(TYPEOF(table))
	{
		case INTSXP:
			compute(
				sorted_searches{
					r_vec<int>(index),
					r_vec<int>(query),
					r_vec<int>(table),
					Rf_asReal(tolerance),
					static_cast<bool>(Rf_asLogical(relative)),
					static_cast<Ref>(Rf_asInteger(referent)),
					Rf_asInteger(nomatch),
				},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				sorted_searches{
					r_vec<int>(index),
					r_vec<double>(query),
					r_vec<double>(table),
					Rf_asReal(tolerance),
					static_cast<bool>(Rf_asLogical(relative)),
					static_cast<Ref>(Rf_asInteger(referent)),
					Rf_asInteger(nomatch),
				},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	add1(r_vec<int>(index));
	UNPROTECT(1);
	return index;
}

SEXP do_bsearch_aggregate(
	SEXP query,
	SEXP table,
	SEXP values,
	SEXP stat,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads)
{
	if ( TYPEOF(query) != TYPEOF(table) )
		Rf_error("'query' and 'table' must have the same data type");
	R_xlen_t xlen = XLENGTH(query);
	SEXP agg = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP nobs = PROTECT(Rf_allocVector(INTSXP, xlen));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, xlen));
		Rf_setAttrib(agg, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	Rf_setAttrib(agg, Rf_install("nobs"), nobs);
	Rf_setAttrib(agg, Rf_install("stat"), stat);
	Rf_setAttrib(agg, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(table))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Sum,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Prod,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Minimum,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Maximum,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Mean,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Var,double,int>::from(agg).fill(),
						r_vec<int>(query),
						r_vec<int>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Sum,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Prod,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Minimum,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Maximum,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Mean,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					sorted_aggregates{
						stream_stats<Var,double,int>::from(agg).fill(),
						r_vec<double>(query),
						r_vec<double>(table),
						r_vec<double>(values),
						Rf_asReal(tolerance),
						static_cast<bool>(Rf_asLogical(relative)),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			break;
		}
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	UNPROTECT(2);
	return agg;
}

SEXP do_kdtree(SEXP table)
{
	SEXP tree = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP left = PROTECT(Rf_allocVector(INTSXP, Rf_nrows(table)));
	SEXP right = PROTECT(Rf_allocVector(INTSXP, Rf_nrows(table)));
	ptrdiff_t root;
	SET_VECTOR_ELT(tree, 0, table);
	SET_VECTOR_ELT(tree, 1, left);
	SET_VECTOR_ELT(tree, 2, right);
	SET_VECTOR_ELT(tree, 3, Rf_ScalarInteger(NA_INTEGER));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_STRING_ELT(names, 0, Rf_mkChar("table"));
	SET_STRING_ELT(names, 1, Rf_mkChar("left"));
	SET_STRING_ELT(names, 2, Rf_mkChar("right"));
	SET_STRING_ELT(names, 3, Rf_mkChar("root"));
	Rf_setAttrib(tree, R_NamesSymbol, names);
	Rf_setAttrib(tree, R_ClassSymbol, Rf_mkString("kdtree"));
	switch(TYPEOF(table))
	{
		case INTSXP:
			root = kdtree<int,int>::from(tree).build();
			break;
		case REALSXP:
			root = kdtree<int,double>::from(tree).build();
			break;
		default:
			Rf_error("'table' must be integer or double");
	}
	SET_VECTOR_ELT(tree, 3, Rf_ScalarInteger(root));
	UNPROTECT(4);
	return tree;
}

SEXP do_kdsearch(
	SEXP query,
	SEXP tree,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads)
{
	SEXP table = VECTOR_ELT(tree, 0);
	if ( TYPEOF(query) != TYPEOF(table) )
		Rf_error("'query' and 'table' must have the same data type");
	if ( Rf_ncols(query) != Rf_ncols(table) )
		Rf_error("'query' and 'table' must have the same number of cols");
	if ( LENGTH(tolerance) != Rf_ncols(table) )
		Rf_error("length of 'tolerance' must match ncol(table)");
	if ( LENGTH(relative) != Rf_ncols(table) )
		Rf_error("length of 'relative' must match ncol(table)");
	SEXP counts = PROTECT(Rf_allocVector(INTSXP, Rf_nrows(query)));
	switch(TYPEOF(query))
	{
		case INTSXP:
			compute(
				kd_range_counts{
					r_vec<int>(counts),
					r_mat<int>(query),
					kdtree<int,int>::from(tree),
					r_vec<double>(tolerance),
					r_vec<int>(relative),
					static_cast<Ref>(Rf_asInteger(referent)),
				},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				kd_range_counts{
					r_vec<int>(counts),
					r_mat<double>(query),
					kdtree<int,double>::from(tree),
					r_vec<double>(tolerance),
					r_vec<int>(relative),
					static_cast<Ref>(Rf_asInteger(referent)),
				},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	SEXP offset = PROTECT(Rf_allocVector(INTSXP, 1 + XLENGTH(counts)));
	int * poffset = INTEGER(offset);
	int * pcounts = INTEGER(counts);
	for ( ptrdiff_t i = 0; i < XLENGTH(offset); ++i ) {
		if ( i == 0 )
			poffset[i] = 0;
		else
			poffset[i] = poffset[i - 1] + pcounts[i - 1];
	}
	SEXP index = PROTECT(Rf_allocVector(INTSXP, poffset[XLENGTH(counts)]));
	switch(TYPEOF(query))
	{
		case INTSXP:
			compute(
				kd_range_searches{
					r_vecs_pack<int,int>(index, offset),
					r_mat<int>(query),
					kdtree<int,int>::from(tree),
					r_vec<double>(tolerance),
					r_vec<int>(relative),
					static_cast<Ref>(Rf_asInteger(referent)),
				},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				kd_range_searches{
					r_vecs_pack<int,int>(index, offset),
					r_mat<double>(query),
					kdtree<int,double>::from(tree),
					r_vec<double>(tolerance),
					r_vec<int>(relative),
					static_cast<Ref>(Rf_asInteger(referent)),
				},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP hits = PROTECT(Rf_allocVector(VECSXP, 3));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
	SET_VECTOR_ELT(hits, 0, index);
	SET_VECTOR_ELT(hits, 1, offset);
	SET_VECTOR_ELT(hits, 2, counts);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("offset"));
	SET_STRING_ELT(names, 2, Rf_mkChar("counts"));
	Rf_setAttrib(hits, R_NamesSymbol, names);
	UNPROTECT(5);
	return hits;
}

SEXP do_kdsearch_aggregate(
	SEXP query,
	SEXP tree,
	SEXP values,
	SEXP stat,
	SEXP tolerance,
	SEXP relative,
	SEXP referent,
	SEXP num_threads)
{
	SEXP table = VECTOR_ELT(tree, 0);
	if ( TYPEOF(query) != TYPEOF(table) )
		Rf_error("'query' and 'table' must have the same data type");
	if ( Rf_ncols(query) != Rf_ncols(table) )
		Rf_error("'query' and 'table' must have the same number of cols");
	if ( LENGTH(values) != Rf_nrows(table) )
		Rf_error("length of 'values' must match nrow(table)");
	if ( LENGTH(tolerance) != Rf_ncols(table) )
		Rf_error("length of 'tolerance' must match ncol(table)");
	if ( LENGTH(relative) != Rf_ncols(table) )
		Rf_error("length of 'relative' must match ncol(table)");
	R_xlen_t xlen = Rf_nrows(query);
	SEXP agg = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP nobs = PROTECT(Rf_allocVector(INTSXP, xlen));
	if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
	{
		SEXP means = PROTECT(Rf_allocVector(REALSXP, xlen));
		Rf_setAttrib(agg, Rf_install("mean"), means);
		UNPROTECT(1);
	}
	Rf_setAttrib(agg, Rf_install("nobs"), nobs);
	Rf_setAttrib(agg, Rf_install("stat"), stat);
	Rf_setAttrib(agg, R_ClassSymbol, Rf_mkString("stream_stats"));
	switch(TYPEOF(query))
	{
		case INTSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Sum,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Prod,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Maximum,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Minimum,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Mean,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Var,double,int>::from(agg).fill(),
						r_mat<int>(query),
						kdtree<int,int>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			break;
		}
		case REALSXP:
		{
			if ( strcmp(CHAR(STRING_ELT(stat, 0)), "sum") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Sum,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "prod") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Prod,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "max") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Maximum,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "min") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Minimum,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "mean") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Mean,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			else if ( strcmp(CHAR(STRING_ELT(stat, 0)), "var") == 0 )
			{
				compute(
					kd_range_aggregates{
						stream_stats<Var,double,int>::from(agg).fill(),
						r_mat<double>(query),
						kdtree<int,double>::from(tree),
						r_vec<double>(values),
						r_vec<double>(tolerance),
						r_vec<int>(relative),
						static_cast<Ref>(Rf_asInteger(referent)),
					},
					Rf_asInteger(num_threads));
			}
			break;
		}
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	UNPROTECT(2);
	return agg;
}

SEXP do_knnsearch(
	SEXP query,
	SEXP tree,
	SEXP k,
	SEXP p,
	SEXP num_threads)
{
	SEXP table = VECTOR_ELT(tree, 0);
	if ( TYPEOF(query) != TYPEOF(table) )
		Rf_error("'query' and 'table' must have the same data type");
	if ( Rf_ncols(query) != Rf_ncols(table) )
		Rf_error("'query' and 'table' must have the same number of cols");
	SEXP offset = PROTECT(Rf_allocVector(INTSXP, 1 + XLENGTH(k)));
	int * poffset = INTEGER(offset);
	int * pcounts = INTEGER(k);
	for ( ptrdiff_t i = 0; i < XLENGTH(offset); ++i ) {
		if ( i == 0 )
			poffset[i] = 0;
		else
			poffset[i] = poffset[i - 1] + pcounts[i - 1];
	}
	SEXP index = PROTECT(Rf_allocVector(INTSXP, poffset[XLENGTH(k)]));
	SEXP dists = PROTECT(Rf_allocVector(REALSXP, poffset[XLENGTH(k)]));
	switch(TYPEOF(query))
	{
		case INTSXP:
			compute(
				kd_neighbor_searches{
					r_vecs_pack<int,int>(index, offset),
					r_vecs_pack<double,int>(dists, offset),
					r_mat<int>(query),
					kdtree<int,int>::from(tree),
					static_cast<Norm>(Rf_asInteger(p)),
				},
				Rf_asInteger(num_threads));
			break;
		case REALSXP:
			compute(
				kd_neighbor_searches{
					r_vecs_pack<int,int>(index, offset),
					r_vecs_pack<double,int>(dists, offset),
					r_mat<double>(query),
					kdtree<int,double>::from(tree),
					static_cast<Norm>(Rf_asInteger(p)),
				},
				Rf_asInteger(num_threads));
			break;
		default:
			Rf_error("'query' and 'table' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP hits = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_VECTOR_ELT(hits, 0, index);
	SET_VECTOR_ELT(hits, 1, dists);
	SET_VECTOR_ELT(hits, 2, offset);
	SET_VECTOR_ELT(hits, 3, k);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("distance"));
	SET_STRING_ELT(names, 2, Rf_mkChar("offset"));
	SET_STRING_ELT(names, 3, Rf_mkChar("counts"));
	Rf_setAttrib(hits, R_NamesSymbol, names);
	UNPROTECT(5);
	return hits;
}

//// Signal processing
//--------------------

SEXP do_filt1_mean(SEXP y, SEXP k)
{
	SEXP yout = PROTECT(Rf_allocVector(REALSXP, XLENGTH(y)));
	switch(TYPEOF(y))
	{
		case INTSXP:
			filt1_mean(
				r_vec<double>(yout),
				r_vec<int>(y),
				Rf_asInteger(k));
			break;
		case REALSXP:
			filt1_mean(
				r_vec<double>(yout),
				r_vec<double>(y),
				Rf_asInteger(k));
			break;
		default:
			Rf_error("'y' must be integer or double");
	}
	UNPROTECT(1);
	return yout;
}

SEXP do_filt1_conv(SEXP y, SEXP w)
{
	SEXP yout = PROTECT(Rf_allocVector(REALSXP, XLENGTH(y)));
	switch(TYPEOF(y))
	{
		case INTSXP:
			filt1_conv(
				r_vec<double>(yout),
				r_vec<int>(y),
				r_vec<double>(w));
			break;
		case REALSXP:
			filt1_conv(
				r_vec<double>(yout),
				r_vec<double>(y),
				r_vec<double>(w));
			break;
		default:
			Rf_error("'y' must be integer or double");
	}
	UNPROTECT(1);
	return yout;
}

//// Peak processing
//------------------

int peaks_count(SEXP y, SEXP k)
{
	int count = 0;
	auto x = seq<int>{0, XLENGTH(y)};
	switch(TYPEOF(y))
	{
		case INTSXP:
			count = peaks{r_vec<int>(y), x, Rf_asInteger(k)}.count();
			break;
		case REALSXP:
			count = peaks{r_vec<double>(y), x, Rf_asInteger(k)}.count();
			break;
		default:
			Rf_error("'y' must be integer or double");
	}
	return count;
}

SEXP do_peaks_find(SEXP y, SEXP k)
{
	int count = peaks_count(y, k);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, count));
	auto x = seq<int>{0, XLENGTH(y)};
	switch(TYPEOF(y))
	{
		case INTSXP:
			peaks{r_vec<int>(y), x, Rf_asInteger(k)}
				.index_into(r_vec<int>(index));
			break;
		case REALSXP:
			peaks{r_vec<double>(y), x, Rf_asInteger(k)}
				.index_into(r_vec<int>(index));
			break;
	}
	add1(r_vec<int>(index));
	UNPROTECT(1);
	return index;
}

SEXP do_peaks_snrs(SEXP y, SEXP k, SEXP method, SEXP wlen)
{
	int count = peaks_count(y, k);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP left_end = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP right_end = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP snrs = PROTECT(Rf_allocVector(REALSXP, count));
	auto x = seq<int>{0, XLENGTH(y)};
	switch(TYPEOF(y))
	{
		case INTSXP:
			peaks{r_vec<int>(y), x, Rf_asInteger(k)}
				.snrs_into(
					r_vec<int>(index),
					r_vec<int>(left_end),
					r_vec<int>(right_end),
					r_vec<double>(snrs),
					static_cast<Noise>(Rf_asInteger(method)),
					Rf_asInteger(wlen));
			break;
		case REALSXP:
			peaks{r_vec<double>(y), x, Rf_asInteger(k)}
				.snrs_into(
					r_vec<int>(index),
					r_vec<int>(left_end),
					r_vec<int>(right_end),
					r_vec<double>(snrs),
					static_cast<Noise>(Rf_asInteger(method)),
					Rf_asInteger(wlen));
			break;
		default:
			Rf_error("'y' must be integer or double");
	}
	add1(r_vec<int>(index));
	add1(r_vec<int>(left_end));
	add1(r_vec<int>(right_end));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, left_end);
	SET_VECTOR_ELT(out, 2, right_end);
	SET_VECTOR_ELT(out, 3, snrs);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("left_end"));
	SET_STRING_ELT(names, 2, Rf_mkChar("right_end"));
	SET_STRING_ELT(names, 3, Rf_mkChar("snr"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(6);
	return out;
}

SEXP do_peaks_prominences(SEXP y, SEXP k, SEXP wlen)
{
	int count = peaks_count(y, k);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP left_base = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP right_base = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP prominences = PROTECT(Rf_allocVector(REALSXP, count));
	auto x = seq<int>{0, XLENGTH(y)};
	switch(TYPEOF(y))
	{
		case INTSXP:
			peaks{r_vec<int>(y), x, Rf_asInteger(k)}
				.prominences_into(
					r_vec<int>(index),
					r_vec<int>(left_base),
					r_vec<int>(right_base),
					r_vec<double>(prominences),
					Rf_asInteger(wlen));
			break;
		case REALSXP:
			peaks{r_vec<double>(y), x, Rf_asInteger(k)}
				.prominences_into(
					r_vec<int>(index),
					r_vec<int>(left_base),
					r_vec<int>(right_base),
					r_vec<double>(prominences),
					Rf_asInteger(wlen));
			break;
		default:
			Rf_error("'y' must be integer or double");
	}
	add1(r_vec<int>(index));
	add1(r_vec<int>(left_base));
	add1(r_vec<int>(right_base));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, left_base);
	SET_VECTOR_ELT(out, 2, right_base);
	SET_VECTOR_ELT(out, 3, prominences);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("left_base"));
	SET_STRING_ELT(names, 2, Rf_mkChar("right_base"));
	SET_STRING_ELT(names, 3, Rf_mkChar("prominence"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(6);
	return out;
}

SEXP do_peaks_widths(SEXP y, SEXP x, SEXP k, SEXP fmax)
{
	if ( LENGTH(y) != LENGTH(x) )
		Rf_error("'y' and 'x' must have the same length");
	int count = peaks_count(y, k);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP left_ips = PROTECT(Rf_allocVector(REALSXP, count));
	SEXP right_ips = PROTECT(Rf_allocVector(REALSXP, count));
	SEXP widths = PROTECT(Rf_allocVector(REALSXP, count));
	switch(TYPEOF(y))
	{
		case INTSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					peaks{r_vec<int>(y), r_vec<int>(x), Rf_asInteger(k)}
						.widths_into(
							r_vec<int>(index),
							r_vec<double>(left_ips),
							r_vec<double>(right_ips),
							r_vec<double>(widths),
							Rf_asReal(fmax));
					break;
				case REALSXP:
					peaks{r_vec<int>(y), r_vec<double>(x), Rf_asInteger(k)}
						.widths_into(
							r_vec<int>(index),
							r_vec<double>(left_ips),
							r_vec<double>(right_ips),
							r_vec<double>(widths),
							Rf_asReal(fmax));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					peaks{r_vec<double>(y), r_vec<int>(x), Rf_asInteger(k)}
						.widths_into(
							r_vec<int>(index),
							r_vec<double>(left_ips),
							r_vec<double>(right_ips),
							r_vec<double>(widths),
							Rf_asReal(fmax));
					break;
				case REALSXP:
					peaks{r_vec<double>(y), r_vec<double>(x), Rf_asInteger(k)}
						.widths_into(
							r_vec<int>(index),
							r_vec<double>(left_ips),
							r_vec<double>(right_ips),
							r_vec<double>(widths),
							Rf_asReal(fmax));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'y' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, left_ips);
	SET_VECTOR_ELT(out, 2, right_ips);
	SET_VECTOR_ELT(out, 3, widths);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("left_ips"));
	SET_STRING_ELT(names, 2, Rf_mkChar("right_ips"));
	SET_STRING_ELT(names, 3, Rf_mkChar("width"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(6);
	return out;
}

SEXP do_peaks_areas(SEXP y, SEXP x, SEXP k)
{
	if ( LENGTH(y) != LENGTH(x) )
		Rf_error("'y' and 'x' must have the same length");
	int count = peaks_count(y, k);
	SEXP index = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP left_end = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP right_end = PROTECT(Rf_allocVector(INTSXP, count));
	SEXP areas = PROTECT(Rf_allocVector(REALSXP, count));
	switch(TYPEOF(y))
	{
		case INTSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					peaks{r_vec<int>(y), r_vec<int>(x), Rf_asInteger(k)}
						.areas_into(
							r_vec<int>(index),
							r_vec<int>(left_end),
							r_vec<int>(right_end),
							r_vec<double>(areas));
					break;
				case REALSXP:
					peaks{r_vec<int>(y), r_vec<double>(x), Rf_asInteger(k)}
						.areas_into(
							r_vec<int>(index),
							r_vec<int>(left_end),
							r_vec<int>(right_end),
							r_vec<double>(areas));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					peaks{r_vec<double>(y), r_vec<int>(x), Rf_asInteger(k)}
						.areas_into(
							r_vec<int>(index),
							r_vec<int>(left_end),
							r_vec<int>(right_end),
							r_vec<double>(areas));
					break;
				case REALSXP:
					peaks{r_vec<double>(y), r_vec<double>(x), Rf_asInteger(k)}
						.areas_into(
							r_vec<int>(index),
							r_vec<int>(left_end),
							r_vec<int>(right_end),
							r_vec<double>(areas));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'y' must be integer or double");
	}
	add1(r_vec<int>(index));
	add1(r_vec<int>(left_end));
	add1(r_vec<int>(right_end));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, left_end);
	SET_VECTOR_ELT(out, 2, right_end);
	SET_VECTOR_ELT(out, 3, areas);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("left_end"));
	SET_STRING_ELT(names, 2, Rf_mkChar("right_end"));
	SET_STRING_ELT(names, 3, Rf_mkChar("area"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(6);
	return out;
}

SEXP do_peaks_summary(
	SEXP y, 
	SEXP x, 
	SEXP k, 
	SEXP method, 
	SEXP wlen, 
	SEXP fmax,
	SEXP offset,
	SEXP num_threads)
{
	if ( LENGTH(y) != LENGTH(x) )
		Rf_error("'y' and 'x' must have the same length");
	SEXP out_counts = PROTECT(Rf_allocVector(INTSXP, XLENGTH(offset) - 1));
	switch(TYPEOF(y))
	{
		case INTSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					compute(
						peaks_counts{
							r_vec<int>(out_counts),
							r_vecs_pack<int,int>(y, offset),
							r_vecs_pack<int,int>(x, offset),
							Rf_asInteger(k)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						peaks_counts{
							r_vec<int>(out_counts),
							r_vecs_pack<int,int>(y, offset),
							r_vecs_pack<double,int>(x, offset),
							Rf_asInteger(k)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					compute(
						peaks_counts{
							r_vec<int>(out_counts),
							r_vecs_pack<double,int>(y, offset),
							r_vecs_pack<int,int>(x, offset),
							Rf_asInteger(k)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						peaks_counts{
							r_vec<int>(out_counts),
							r_vecs_pack<double,int>(y, offset),
							r_vecs_pack<double,int>(x, offset),
							Rf_asInteger(k)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'y' must be integer or double");
	}
	SEXP out_offset = PROTECT(Rf_allocVector(INTSXP, 1 + XLENGTH(out_counts)));
	int * pout_offset = INTEGER(out_offset);
	int * pout_counts = INTEGER(out_counts);
	for ( ptrdiff_t i = 0; i < XLENGTH(out_offset); ++i ) {
		if ( i == 0 )
			pout_offset[i] = 0;
		else
			pout_offset[i] = pout_offset[i - 1] + pout_counts[i - 1];
	}
	ptrdiff_t xlen = pout_offset[XLENGTH(out_counts)];
	SEXP index = PROTECT(Rf_allocVector(INTSXP, xlen));
	SEXP snrs = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP maxs = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP sums = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP areas = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP widths = PROTECT(Rf_allocVector(REALSXP, xlen));
	SEXP centroids = PROTECT(Rf_allocVector(REALSXP, xlen));
	switch(TYPEOF(y))
	{
		case INTSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					compute(
						peaks_summaries{
							r_vecs_pack<int,int>(index, out_offset),
							r_vecs_pack<double,int>(snrs, out_offset),
							r_vecs_pack<double,int>(maxs, out_offset),
							r_vecs_pack<double,int>(sums, out_offset),
							r_vecs_pack<double,int>(areas, out_offset),
							r_vecs_pack<double,int>(widths, out_offset),
							r_vecs_pack<double,int>(centroids, out_offset),
							r_vecs_pack<int,int>(y, offset),
							r_vecs_pack<int,int>(x, offset),
							Rf_asInteger(k),
							static_cast<Noise>(Rf_asInteger(method)),
							Rf_asInteger(wlen),
							Rf_asReal(fmax)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						peaks_summaries{
							r_vecs_pack<int,int>(index, out_offset),
							r_vecs_pack<double,int>(snrs, out_offset),
							r_vecs_pack<double,int>(maxs, out_offset),
							r_vecs_pack<double,int>(sums, out_offset),
							r_vecs_pack<double,int>(areas, out_offset),
							r_vecs_pack<double,int>(widths, out_offset),
							r_vecs_pack<double,int>(centroids, out_offset),
							r_vecs_pack<int,int>(y, offset),
							r_vecs_pack<double,int>(x, offset),
							Rf_asInteger(k),
							static_cast<Noise>(Rf_asInteger(method)),
							Rf_asInteger(wlen),
							Rf_asReal(fmax)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		case REALSXP:
		{
			switch(TYPEOF(x))
			{
				case INTSXP:
					compute(
						peaks_summaries{
							r_vecs_pack<int,int>(index, out_offset),
							r_vecs_pack<double,int>(snrs, out_offset),
							r_vecs_pack<double,int>(maxs, out_offset),
							r_vecs_pack<double,int>(sums, out_offset),
							r_vecs_pack<double,int>(areas, out_offset),
							r_vecs_pack<double,int>(widths, out_offset),
							r_vecs_pack<double,int>(centroids, out_offset),
							r_vecs_pack<double,int>(y, offset),
							r_vecs_pack<int,int>(x, offset),
							Rf_asInteger(k),
							static_cast<Noise>(Rf_asInteger(method)),
							Rf_asInteger(wlen),
							Rf_asReal(fmax)},
						Rf_asInteger(num_threads));
					break;
				case REALSXP:
					compute(
						peaks_summaries{
							r_vecs_pack<int,int>(index, out_offset),
							r_vecs_pack<double,int>(snrs, out_offset),
							r_vecs_pack<double,int>(maxs, out_offset),
							r_vecs_pack<double,int>(sums, out_offset),
							r_vecs_pack<double,int>(areas, out_offset),
							r_vecs_pack<double,int>(widths, out_offset),
							r_vecs_pack<double,int>(centroids, out_offset),
							r_vecs_pack<double,int>(y, offset),
							r_vecs_pack<double,int>(x, offset),
							Rf_asInteger(k),
							static_cast<Noise>(Rf_asInteger(method)),
							Rf_asInteger(wlen),
							Rf_asReal(fmax)},
						Rf_asInteger(num_threads));
					break;
				default:
					Rf_error("'x' must be integer or double");
			}
			break;
		}
		default:
			Rf_error("'y' must be integer or double");
	}
	add1(r_vec<int>(index));
	SEXP out = PROTECT(Rf_allocVector(VECSXP, 9));
	SEXP names = PROTECT(Rf_allocVector(STRSXP, 9));
	SET_VECTOR_ELT(out, 0, index);
	SET_VECTOR_ELT(out, 1, snrs);
	SET_VECTOR_ELT(out, 2, maxs);
	SET_VECTOR_ELT(out, 3, sums);
	SET_VECTOR_ELT(out, 4, areas);
	SET_VECTOR_ELT(out, 5, widths);
	SET_VECTOR_ELT(out, 6, centroids);
	SET_VECTOR_ELT(out, 7, out_offset);
	SET_VECTOR_ELT(out, 8, out_counts);
	SET_STRING_ELT(names, 0, Rf_mkChar("index"));
	SET_STRING_ELT(names, 1, Rf_mkChar("snr"));
	SET_STRING_ELT(names, 2, Rf_mkChar("max"));
	SET_STRING_ELT(names, 3, Rf_mkChar("sum"));
	SET_STRING_ELT(names, 4, Rf_mkChar("area"));
	SET_STRING_ELT(names, 5, Rf_mkChar("width"));
	SET_STRING_ELT(names, 6, Rf_mkChar("centroid"));
	SET_STRING_ELT(names, 7, Rf_mkChar("offset"));
	SET_STRING_ELT(names, 8, Rf_mkChar("counts"));
	Rf_setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(11);
	return out;
}

//// Test expressions
//--------------------

SEXP do_test_expression(SEXP x, SEXP index)
{
	SEXP result = PROTECT(Rf_allocVector(TYPEOF(x), XLENGTH(index)));
	switch(TYPEOF(x))
	{
		case INTSXP:
		{
			test_expression(
				r_vec<int>(result),
				r_vec<int>(x),
				r_vec<int>(index));
			break;
		}
		case REALSXP:
		{
			test_expression(
				r_vec<double>(result),
				r_vec<double>(x),
				r_vec<int>(index));
			break;
		}
		default:
			Rf_error("'x' must be integer or double");
	}
	UNPROTECT(1);
	return result;
}

} // extern "C"
