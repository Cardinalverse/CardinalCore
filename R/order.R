
#### Intervals
## -----------

find_intervals <- function(x, vec, left.open = FALSE, num.threads = 0L)
{
	if ( is.unsorted(vec) )
		stop("'vec' must be sorted")
	if ( is.double(x) && is.integer(vec) )
		vec <- as.double(vec)
	if ( is.integer(x) && is.double(vec) )
		x <- as.double(x)
	.Call(C_do_find_intervals, x, vec, isTRUE(left.open), num.threads)
}

find_partition <- function(x, vec, sizes = NULL, left.open = FALSE, num.threads = 0L)
{
	if ( is.unsorted(vec) )
		stop("'vec' must be sorted")
	if ( is.double(x) && is.integer(vec) )
		vec <- as.double(vec)
	if ( is.integer(x) && is.double(vec) )
		x <- as.double(x)
	offset <- resolve_partition(sizes, x, num.threads)
	b <- .Call(C_do_find_buckets, x, vec, isTRUE(left.open), offset, num.threads)
	p <- .Call(C_do_permute_buckets,
		b$interval, seq_along(x), b$offset, offset, num.threads)
	p
}

resolve_partition <- function(sizes, x, num.parts = 0L)
{
	if ( is.null(sizes) ) {
		nx <- max(1L, 2L * num.parts)
		sizes <- ceiling(length(x) / nx)
	} else if ( any(sizes < 0L) ) {
		stop("sizes must be non-negative")
	}
	if ( length(sizes) == 1L ) {
		nx <- length(x) %/% sizes
		remainder <- length(x) %% sizes
		sizes <- rep.int(sizes, nx)
		if ( remainder != 0L )
			sizes <- c(sizes, remainder)
	}
	offset <- as.integer(cumsum(c(0L, sizes)))
	xlen <- offset[length(offset)]
	if ( xlen != length(x) )
		stop("sum(sizes) [", xlen, "] and ",
			"length(x) [", length(x), "] must be equal")
	offset
}

#### Quickselect and Quicksort
## ----------------------------

qorder <- function(x)
{
	.Call(C_do_qorder, x)
}

qsort <- function(x)
{
	.Call(C_do_qsort, x)
}

qselect <- function(x, k)
{
	if ( any(k < 1L | k > length(x)) )
		stop("k includes out of bounds subscripts")
	.Call(C_do_qselect, x, as.integer(k - 1L))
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

#### Ordering
## ----------

map_argsort <- function(
	keys,
	x = seq_along(keys),
	sizes = NULL,
	num.threads = 0L)
{
	offset <- resolve_partition(sizes, keys, num.threads)
	.Call(C_do_argsort, keys, x, offset, num.threads)
}

argsort <- function(
	keys,
	splitters = NULL,
	sizes = NULL,
	merge = is.null(sizes),
	num.threads = 0L)
{
	merge <- force(merge)
	offset <- resolve_partition(sizes, keys, num.threads)
	if ( is.null(splitters) )
		splitters <- offset[c(-1L, -length(offset))]
	v <- sort(keys[splitters])
	ugroup <- as.character(seq_len(length(splitters) + 1L))
	group <- find_intervals(keys, v, num.threads=num.threads)
	index <- seq_along(group)
	index <- .Call(C_do_group_contiguous, index, group, ugroup, offset, 0L)
	offset <- attr(index, "offset")
	offset <- as.integer(c(0L, offset[nrow(offset),,drop=TRUE]))
	.Call(C_do_argsort, keys[index], c(index), offset, num.threads)
}

#### Extrema
## ----------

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

