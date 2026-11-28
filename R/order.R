
#### Quickselect and Quicksort
## ----------------------------

qselect <- function(x, k)
{
	if ( any(k < 1L | k > length(x)) )
		stop("k includes out of bounds subscripts")
	.Call(C_do_qselect, x, as.integer(k - 1L))
}

qorder <- function(x)
{
	.Call(C_do_qorder, x) + 1L
}

#### Median and MAD
## -----------------

qmedian <- function(x)
{
	.Call(C_do_qmedian, x)
}

qmad <- function(x, center = qmedian(x), constant = 1.4826)
{
	.Call(C_do_qmad, x, center, constant)
}

#### Extrema
## ----------

argmax <- function(
	keys, 
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)
{
	collapse <- force(collapse)
	offset <- resolve_partition(sizes, keys, num.threads)
	index <- .Call(C_do_argmaxs, keys, seq_along(keys), offset, num.threads)
	if ( collapse )
		index <- index[which.max(keys[index])]
	index
}

argmin <- function(
	keys, 
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)
{
	collapse <- force(collapse)
	offset <- resolve_partition(sizes, keys, num.threads)
	index <- .Call(C_do_argmins, keys, seq_along(keys), offset, num.threads)
	if ( collapse )
		index <- index[which.max(keys[index])]
	index
}

argminmax <- function(
	keys, 
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)
{
	collapse <- force(collapse)
	offset <- resolve_partition(sizes, keys, num.threads)
	imin <- .Call(C_do_argmins, keys, seq_along(keys), offset, num.threads)
	imax <- .Call(C_do_argmaxs, keys, seq_along(keys), offset, num.threads)
	if ( collapse ) {
		imin <- imin[which.min(keys[imin])]
		imax <- imax[which.max(keys[imax])]
	}
	c(imin, imax)
}

