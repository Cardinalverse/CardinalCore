
#### Streaming statistics
## ----------------------

stream_stats <- function(x, stat, nobs = NULL)
{
	stat <- match.arg(stat, c("sum", "prod", "max", "min", "mean", "var"))
	if ( is.null(nobs) ) {
		nobs <- as.integer(!is.na(x))
	} else {
		nobs <- rep_len(nobs, length(x))
	}
	if ( stat == "var" ) {
		if ( any(nobs > 1L) )
			stop("initializing nobs > 1 not supported for stat 'var'")
		out <- structure(rep(NA_real_, length(x)), mean=as.double(x), 
			nobs=nobs, stat=stat, class="stream_stats")
	} else {
		out <- structure(as.double(x), 
			nobs=nobs, stat=stat, class="stream_stats")
	}
	if ( !is.null(dim(x)) )
		dim(out) <- dim(x)
	out
}

print.stream_stats <- function(x, nobs.max = 6L, ...)
{
	cat("Streaming ", attr(x, "stat"), "(s)\n", sep="")
	n <- attr(x, "nobs")
	s <- .unclass_stream_stats(x)
	print.default(s, ...)
	if ( length(n) > nobs.max ) {
		cat("nobs():", head(as.vector(n), nobs.max), " ...\n")
	} else {
		cat("nobs():", n, "\n")
	}
}

nobs.stream_stats <- function(object, ...) {
	attr(object, "nobs")
}

.unclass_stream_stats <- function(x) {
	attributes(x) <- list(dim=dim(x), dimnames=dimnames(x), names=names(x))
	x
}

Ops.stream_stats <- function(e1, e2) .unclass_stream_stats(NextMethod())

Math.stream_stats <- function(x, ...) .unclass_stream_stats(NextMethod())

`[.stream_stats` <- function(x, ..., drop = TRUE)
{
	out <- NextMethod()
	if ( !inherits(out, "stream_stat") )
		out <- stream_stats(out, stat=attr(x, "stat"))
	attr(out, "nobs") <- attr(x, "nobs")[..., drop=drop]
	if ( attr(x, "stat") == "var" )
		dim(attr(out, "mean")) <- attr(x, "mean")[..., drop=drop]
	out
}

`[<-.stream_stats` <- function(x, ..., value)
{
	out <- NextMethod()
	if ( !inherits(value, "stream_stat") )
		value <- stream_stats(value, stat=attr(x, "stat"))
	attr(out, "nobs")[...] <- attr(value, "nobs")
	if ( attr(x, "stat") == "var" )
		attr(out, "mean")[...] <- attr(value, "mean")
	out
}

`dim<-.stream_stats` <- function(x, value)
{
	out <- NextMethod()
	dim(attr(out, "nobs")) <- dim(out)
	if ( attr(x, "stat") == "var" )
		dim(attr(out, "mean")) <- dim(out)
	out
}

`t.stream_stats` <- function(x)
{
	out <- NextMethod()
	attr(out, "nobs") <- t(attr(x, "nobs"))
	if ( attr(x, "stat") == "var" )
		attr(out, "mean") <- t(attr(x, "mean"))
	out
}

.drop_stream_stats <- function(x) {
	out <- drop(x)
	attr(out, "nobs") <- drop(attr(x, "nobs"))
	if ( attr(x, "stat") == "var" )
		attr(out, "mean") <- drop(attr(x, "mean"))
	out
}

merge_stats <- function(x, y, ...)
{
	if ( !inherits(x, "stream_stats") )
		x <- stream_stats(x, ...)
	if ( !inherits(y, "stream_stats") )
		y <- stream_stats(y, ...)
	if ( length(x) != length(y) )
		stop("length(x) [", length(x), "] and ",
			"length(y) [", length(y), "] must be equal")
	if ( attr(x, "stat") != attr(y, "stat") )
		stop("'x' is a ", attr(x, "stat"), " but 'y' is a ", attr(y, "stat"))
	.Call(C_do_merge_stats, x, y)
}

group_stats <- function(x, group, reorder = TRUE, ...)
{
	if ( !inherits(x, "stream_stats") )
		x <- stream_stats(x, ...)
	collapse <- missing(group)
	if ( missing(group) || is.null(group) ) {
		collapse <- TRUE
		group <- rep.int(1L, length(x))
	} else {
		collapse <- FALSE
		if ( length(group) != length(x) )
			stop("length(group) [", length(group), "] and ",
				"length(x) [", length(x), "] must be equal")
	}
	if ( is.factor(group) ) {
		ugroup <- levels(group)
		group <- as.integer(group) - 1L
	} else {
		ugroup <- if (reorder) sort(unique(group)) else unique(group)
		group <- as.integer(match(group, ugroup)) - 1L
	}
	out <- .Call(C_do_group_stats, x, group, ugroup)
	if ( collapse )
		out <- unname(out)
	out
}

#### Vector statistics
## -------------------

vec_stats <- function(
	x,
	stat,
	group = NULL,
	reorder = TRUE,
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)
{
	stat <- match.arg(stat, c("sum", "prod", "max", "min", "mean", "var"))
	collapse <- force(collapse)
	offset <- resolve_partition(sizes, x, num.threads)
	if ( !is.null(group) )
	{
		if ( length(group) != length(x) )
			stop("length(group) [", length(group), "] and ",
				"length(x) [", NROW(x), "] must be equal")
		if ( is.factor(group) ) {
			ugroup <- levels(group)
			group <- as.integer(group) - 1L
		} else {
			ugroup <- if (reorder) sort(unique(group)) else unique(group)
			group <- as.integer(match(group, ugroup)) - 1L
		}
	}
	if ( is.null(group) ) {
		out <- .Call(C_do_vec_stats, x, stat, offset, num.threads)
	} else {
		out <- .Call(C_do_vec_group_stats, 
			x, stat, group, ugroup, offset, num.threads)
	}
	if ( collapse ) {
		if ( is.null(group) ) {
			if ( length(out) > 1L )
				out <- group_stats(out, rep.int(1L, length(out)))
			out <- unname(out)
		} else {
			if ( ncol(out) > 1L )
				out <- group_stats(out, rep_len(rownames(out), length(out)))
			out <- .drop_stream_stats(out)
		}
	}
	out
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

#### Matrix statistics
## -------------------

col_stats <- function(
	x, 
	stat, 
	group = NULL,
	reorder = TRUE,
	num.threads = 0L)
{
	stat <- match.arg(stat, c("sum", "prod", "max", "min", "mean", "var"))
	if ( !is.null(group) )
	{
		if ( length(group) != NROW(x) )
			stop("length(group) [", length(group), "] and ",
				"NROW(x) [", NROW(x), "] must be equal")
		if ( is.factor(group) ) {
			ugroup <- levels(group)
			group <- as.integer(group) - 1L
		} else {
			ugroup <- if (reorder) sort(unique(group)) else unique(group)
			group <- as.integer(match(group, ugroup)) - 1L
		}
	}
	if ( is.null(group) ) {
		.Call(C_do_col_stats, as.matrix(x), stat, num.threads)
	} else {
		.Call(C_do_col_group_stats, 
			as.matrix(x), stat, group, ugroup, num.threads)
	}
}

row_stats <- function(
	x, 
	stat, 
	group = NULL,
	reorder = TRUE,
	num.threads = 0L)
{
	stat <- match.arg(stat, c("sum", "prod", "max", "min", "mean", "var"))
	if ( !is.null(group) )
	{
		if ( length(group) != NCOL(x) )
			stop("length(group) [", length(group), "] and ",
				"NCOL(x) [", NCOL(x), "] must be equal")
		if ( is.factor(group) ) {
			ugroup <- levels(group)
			group <- as.integer(group) - 1L
		} else {
			ugroup <- if (reorder) sort(unique(group)) else unique(group)
			group <- as.integer(match(group, ugroup)) - 1L
		}
	}
	if ( is.null(group) ) {
		.Call(C_do_row_stats, as.matrix(x), stat, num.threads)
	} else {
		.Call(C_do_row_group_stats, 
			as.matrix(x), stat, group, ugroup, num.threads)
	}
}

#### Collapse statistics
## ---------------------

collapse_by <- function(
	data,
	by,
	stat,
	count = "nobs",
	reorder = TRUE,
	sizes = NULL,
	num.threads = 0L)
{
	options <- c("sum", "prod", "max", "min", "mean", "var")
	stat <- resolve_named_arg(stat, options,
		aliases=setdiff(colnames(data), c(by, count)))
	if ( by %notin% colnames(data) )
		stop("missing 'by' column [", by, "]")
	group <- data[,by,drop=TRUE]
	if ( !is.factor(group) ) {
		ugroup <- if (reorder) sort(unique(group)) else unique(group)
		group <- factor(group, levels=ugroup)
	}
	columns <- c(names(stat), count)
	out <- setNames(vector("list", length(columns)), columns)
	for ( i in seq_along(stat) ) {
		nm <- names(stat)[i]
		xi <- data[,nm,drop=TRUE]
		out[[nm]] <- vec_stats(xi, stat=stat[i], sizes=sizes, 
			group=group, collapse=TRUE, num.threads=num.threads)
	}
	if ( count %in% colnames(data) ) {
		n <- data[,count,drop=TRUE]
	} else {
		n <- as.integer(!is.na(group))
	}
	out[[count]] <- vec_stats(n, stat="sum", sizes=sizes, 
		group=group, collapse=TRUE, num.threads=num.threads)
	out <- as.data.frame(out)
	row.names(out) <- levels(group)
	out
}

resolve_named_arg <- function(arg, options, aliases)
{
	i <- pmatch(arg, options, duplicates.ok=TRUE)
	unsupported <- which(is.na(i))
	if ( length(unsupported) > 0 ) {
		badoptions <- unique(arg[unsupported])
		stop("unsupported option(s) [", paste0(badoptions, collapse=", "), "]")
	}
	if ( is.null(names(arg)) )
		names(arg) <- rep.int("", length(arg))
	default <- which(names(arg) == "")
	if ( length(default) > 1 ) {
		stop("only one option can be unnamed (default)")
	} else if ( length(default) > 0 ) {
		cols <- setdiff(aliases, names(arg))
		cols <- setNames(rep.int(arg[default], length(cols)), cols)
		arg <- c(arg[-default], cols)
	}
	names(arg) <- match.arg(names(arg), aliases, several.ok=TRUE)
	if ( anyDuplicated(names(arg)) ) {
		dups <- names(arg)[duplicated(names(arg))]
		stop("duplicate named option(s) [", paste0(dups, collapse=", "), "]")
	}
	arg
}


