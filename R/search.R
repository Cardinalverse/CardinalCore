
#### Binary search
## ----------------

bsearch <- function(
	query,
	table,
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	nomatch = NA_integer_,
	num.threads = 0L)
{
	if ( is.unsorted(table) )
		stop("'table' must be sorted")
	if ( is.double(query) && is.integer(table) )
		table <- as.double(table)
	if ( is.integer(query) && is.double(table) )
		query <- as.double(query)
	relative <- isTRUE(relative)
	referent <- c("query"=0L, "table"=1L)[match.arg(relative_to)]
	.Call(C_do_bsearch, query, table,
		tolerance, relative, referent, nomatch, num.threads)
}

bsearch_agg <- function(
	query,
	table,
	values,
	stat = c("sum", "prod", "max", "min", "mean", "var"),
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	num.threads = 0L)
{
	stat <- match.arg(stat)
	if ( is.unsorted(table) )
		stop("'table' must be sorted")
	if ( length(table) != length(values) )
		stop("length of 'values' must equal length of 'table'")
	if ( is.double(query) && is.integer(table) )
		table <- as.double(table)
	if ( is.integer(query) && is.double(table) )
		query <- as.double(query)
	values <- as.double(values)
	relative <- isTRUE(relative)
	referent <- c("query"=0L, "table"=1L)[match.arg(relative_to)]
	.Call(C_do_bsearch_aggregate, query, table, values, stat,
		tolerance, relative, referent, num.threads)
}

bsearch_first <- function(query, table, ...)
{
	bsearch_agg(query, table, seq_along(table), stat="min", ...)
}

bsearch_last <- function(query, table, ...)
{
	bsearch_agg(query, table, seq_along(table), stat="max", ...)
}

#### Binary multisearch
## ---------------------

msearch <- function(
	query,
	tables,
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	nomatch = NA_integer_,
	num.threads = 0L)
{
	query <- as.matrix(query)
	if ( ncol(query) != length(tables) )
		stop("number of columns in 'query' must equal length of 'tables'")
	tolerance <- rep_len(tolerance, ncol(query))
	relative <- rep_len(relative, ncol(query))
	hits <- matrix(NA_integer_, nrow=nrow(query), ncol=ncol(query))
	dimnames(hits) <- dimnames(query)
	for ( i in seq_along(tables) )
		hits[,i] <- bsearch(
			query[,i],
			tables[[i]],
			tolerance=tolerance[i],
			relative=relative[i],
			relative_to=relative_to,
			nomatch=nomatch,
			num.threads=num.threads)
	hits
}

msearch_agg <- function(
	query,
	tables,
	values,
	stat = c("sum", "prod", "max", "min", "mean", "var"),
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	num.threads = 0L)
{
	query <- as.matrix(query)
	if ( ncol(query) != length(tables) )
		stop("number of columns in query must equal length of tables")
	if ( !identical(lengths(tables), lengths(values)) )
		stop("lengths of 'values' must match lengths of 'tables'")
	tolerance <- rep_len(tolerance, ncol(query))
	relative <- rep_len(relative, ncol(query))
	aggs <- matrix(NA_real_, nrow=nrow(query), ncol=ncol(query))
	dimnames(aggs) <- dimnames(query)
	for ( i in seq_along(tables) )
		aggs[,i] <- bsearch_agg(
			query[,i],
			tables[[i]],
			values[[i]],
			stat=stat,
			tolerance=tolerance[i],
			relative=relative[i],
			relative_to=relative_to,
			num.threads=num.threads)
	aggs
}

msearch_first <- function(query, tables, ...)
{
	msearch_agg(query, tables, lapply(tables, seq_along), stat="min", ...)
}

msearch_last <- function(query, tables, ...)
{
	msearch_agg(query, tables, lapply(tables, seq_along), stat="max", ...)
}

#### Kd-tree range search
## ----------------------

kdtree <- function(table)
{
	if ( inherits(table, "kdtree") )
		return(table)
	.Call(C_do_kdtree, as.matrix(table))
}

kdsearch <- function(
	query,
	table,
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	nomatch = NA_integer_,
	split = TRUE,
	num.threads = 0L)
{
	query <- as.matrix(query)
	if ( !inherits(table, "kdtree") )
		table <- kdtree(table)
	if ( ncol(query) != ncol(table$table) )
		stop("'query' must have the same number of columns as 'table'")
	if ( anyNA(tolerance) )
		stop("'tolerance' must not contain NAs")
	if ( anyNA(relative) )
		stop("'relative' must not contain NAs")
	if ( is.integer(query) && is.double(table$table) )
		storage.mode(query) <- "double"
	if ( is.double(query) && is.integer(table$table) )
		storage.mode(table$table) <- "double"
	tolerance <- as.double(rep_len(tolerance, ncol(table$table)))
	relative <- as.logical(rep_len(relative, ncol(table$table)))
	referent <- c("query"=0L, "table"=1L)[match.arg(relative_to)]
	hits <- .Call(C_do_kdsearch, query, table,
		tolerance, relative, referent, num.threads)
	if ( split ) {
		if ( is.null(rownames(query)) ) {
			f <- rep.int(seq_len(nrow(query)), hits$count)
		} else {
			f <- rep.int(rownames(query), hits$count)
		}
		hits <- setNames(split(hits$index, f), rownames(query))
	}
	hits
}

kdsearch_agg <- function(
	query,
	table,
	values,
	stat = c("sum", "prod", "max", "min", "mean", "var"),
	tolerance = 0,
	relative = !missing(relative_to),
	relative_to = c("query", "table"),
	num.threads = 0L)
{
	stat <- match.arg(stat)
	query <- as.matrix(query)
	if ( !inherits(table, "kdtree") )
		table <- kdtree(table)
	if ( length(values) != nrow(table$table) )
		stop("length of 'values' must equal number of rows in 'table'")
	if ( ncol(query) != ncol(table$table) )
		stop("'query' must have the same number of columns as 'table'")
	if ( anyNA(tolerance) )
		stop("'tolerance' must not contain NAs")
	if ( anyNA(relative) )
		stop("'relative' must not contain NAs")
	if ( is.integer(query) && is.double(table$table) )
		storage.mode(query) <- "double"
	if ( is.double(query) && is.integer(table$table) )
		storage.mode(table$table) <- "double"
	values <- as.double(values)
	tolerance <- as.double(rep_len(tolerance, ncol(table$table)))
	relative <- as.logical(rep_len(relative, ncol(table$table)))
	referent <- c("query"=0L, "table"=1L)[match.arg(relative_to)]
	.Call(C_do_kdsearch_aggregate, query, table, values, stat,
		tolerance, relative, referent, num.threads)
}

kdsearch_first <- function(query, table, ...)
{
	kdsearch_agg(query, table, seq_len(nrow(table)), stat="min", ...)
}

kdsearch_last <- function(query, table, ...)
{
	kdsearch_agg(query, table, seq_len(nrow(table)), stat="max", ...)
}

#### Kd-tree neighbor search
## -------------------------

knnsearch <- function(
	query,
	table,
	k = 1L,
	metric = c("Euclidean", "Manhattan", "Maximum"),
	split = TRUE,
	num.threads = 0L)
{
	query <- as.matrix(query)
	if ( !inherits(table, "kdtree") )
		table <- kdtree(table)
	if ( is.integer(query) && is.double(table$table) )
		storage.mode(query) <- "double"
	if ( is.double(query) && is.integer(table$table) )
		storage.mode(table$table) <- "double"
	if ( ncol(query) != ncol(table$table) )
		stop("'query' must have the same number of columns as 'table'")
	k <- rep_len(as.integer(k), nrow(query))
	metric <- match.arg(metric)
	metric <- c("Manhattan"=0L, "Euclidean"=1L, "Maximum"=2L)[metric]
	hits <- .Call(C_do_knnsearch, query, table, k,
		metric, num.threads)
	if ( split ) {
		if ( is.null(rownames(query)) ) {
			f <- rep.int(seq_len(nrow(query)), hits$count)
		} else {
			f <- rep.int(rownames(query), hits$count)
		}
		index <- setNames(split(hits$index, f), rownames(query))
		distance <- setNames(split(hits$distance, f), rownames(query))
		hits <- list(index=index, distance=distance)
	}
	hits
}

#### Locate extrema
## ----------------

argmax <- function(
	keys, 
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)
{
	collapse <- force(collapse)
	offset <- resolve_partition_offsets(sizes, keys, num.threads)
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
	offset <- resolve_partition_offsets(sizes, keys, num.threads)
	index <- .Call(C_do_argmins, keys, seq_along(keys), offset, num.threads)
	if ( collapse )
		index <- index[which.max(keys[index])]
	index
}

