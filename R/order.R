
#### Intervals
## -----------

find_interval <- function(x, vec, left.open = FALSE, num.threads = 0L)
{
	if ( is.unsorted(vec) || anyNA(vec) )
		stop("'vec' must be sorted and not contain NAs")
	if ( is.double(x) && is.integer(vec) )
		vec <- as.double(vec)
	if ( is.integer(x) && is.double(vec) )
		x <- as.double(x)
	.Call(C_do_find_interval, x, vec, isTRUE(left.open), num.threads)
}

partition_by_breaks <- function(
	x, 
	breaks, 
	left.open = FALSE, 
	sizes = NULL, 
	num.threads = 0L)
{
	if ( is.unsorted(breaks) || anyNA(breaks) )
		stop("'breaks' must be sorted and not contain NAs")
	if ( is.double(x) && is.integer(breaks) )
		breaks <- as.double(breaks)
	if ( is.integer(x) && is.double(breaks) )
		x <- as.double(x)
	offset <- resolve_partition(sizes, x, num.threads)
	.Call(C_do_partition_by_breaks, x, breaks, isTRUE(left.open), offset, num.threads)
}

partition_by_group <- function(
	x, 
	group, 
	reorder = TRUE, 
	sizes = NULL, 
	num.threads = 0L)
{
	offset <- resolve_partition(sizes, x, num.threads)
	if ( is.factor(group) ) {
		ugroup <- levels(group)
		group <- as.integer(group) - 1L
	} else {
		ugroup <- if (reorder) sort(unique(group)) else unique(group)
		group <- as.integer(match(group, ugroup)) - 1L
	}
	.Call(C_do_partition_by_group, x, group, ugroup, offset, num.threads)
}

bucketsort <- function(
	x, 
	breaks, 
	left.open = FALSE, 
	sizes = NULL, 
	num.threads = 0L)
{
	if ( is.unsorted(breaks) || anyNA(breaks) )
		stop("'breaks' must be sorted and not contain NAs")
	if ( is.double(x) && is.integer(breaks) )
		breaks <- as.double(breaks)
	if ( is.integer(x) && is.double(breaks) )
		x <- as.double(x)
	offset <- resolve_partition(sizes, x, num.threads)
	.Call(C_do_bucketsort, x, breaks, isTRUE(left.open), offset, num.threads)
}

samplesort <- function(
	x,
	splitters = 255L,
	k = log2(length(x)) %/% 5L,
	sizes = NULL,
	num.threads = 0L)
{
	if ( length(splitters) == 1L ) {
		k <- max(1L, k)
		b <- max(1L, min(splitters, length(x) %/% 5L))
		xs <- sort(sample(x, k * b))
		i <- seq(from=k, by=k, length.out=min(b, length(xs)))
		breaks <- xs[i]
	} else {
		breaks <- sort(x[splitters])
	}
	bucketsort(x, breaks, sizes=sizes, num.threads=num.threads)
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
	x,
	global = FALSE,
	sizes = NULL,
	num.threads = 0L)
{
	offset <- resolve_partition(sizes, x, num.threads)
	.Call(C_do_map_argsort, x, isTRUE(global), offset, num.threads)
}

argsort <- function(
	keys,
	splitters = 255L,
	sizes = NULL,
	num.threads = 0L)
{
	samplesort(keys, splitters=splitters, sizes=sizes, num.threads=num.threads)$index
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

