\name{stream_stats}
\docType{methods}

\alias{stream_stats}
\alias{merge_stats}
\alias{group_stats}
\alias{vec_stats}
\alias{col_stats}
\alias{row_stats}
\alias{collapse_by}
\alias{resolve_named_opts}

\title{Streaming Statistics}

\description{
    These functions compute streaming statistics that can be grouped and merged.
}

\usage{
# Create streaming statistics
stream_stats(
    x = numeric(), 
    nobs = NULL, 
	stat = c("sum", "prod", "max", "min", "mean", "var"))

# Merge streaming statistics
merge_stats(x, y, \dots)

# Group streaming statistics
group_stats(x, group, reorder = TRUE, \dots)

# Compute vector summaries
vec_stats(
	x,
	stat,
	group = NULL,
	reorder = TRUE,
	sizes = NULL,
	collapse = is.null(sizes),
	num.threads = 0L)

# Compute column summaries
col_stats(
	x, 
	stat, 
	group = NULL,
	reorder = TRUE,
	num.threads = 0L)

# Compute row summaries
row_stats(
	x, 
	stat, 
	group = NULL,
	reorder = TRUE,
	num.threads = 0L)

# Collapse columns by group
collapse_by(
	data,
	by,
	stat,
	count = "nobs",
	reorder = TRUE,
	sizes = NULL,
	num.threads = 0L)
}

\arguments{
    \item{x, y}{A numeric vector or array to aggregate, group, or merge.}

    \item{nobs}{A numeric vector or array with the corresponding numbers of observations for each statistic.}

    \item{stat}{The streaming statistic to accumulate.}

    \item{group}{A factor or vector giving the grouping. If \code{NULL}, no grouping will be used.}

    \item{reorder}{If \code{group} is not a factor, should their order in the result be sorted? If \code{TRUE}, then the result order is sorted. If \code{FALSE}, then the result is in the order that groups were encountered.}

    \item{sizes}{Partition sizes over \code{x}. A statistic is computed for each partition. Must satisfy \code{sum(lengths(sizes)) == length(x)} if not a scalar. If \code{NULL}, then the partition will be generated automatically based on \code{num.threads}.}

    \item{collapse}{If \code{TRUE}, then the partitioned result are reduced to a single statistic if \code{group} is \code{NULL}, or a statistic per group otherwise.}

    \item{data}{A data frame or matrix with column names.}

    \item{by}{The name of a column to group by.}

    \item{count}{The name of the column in the result giving the number of rows summarized for each group.}

	\item{num.threads}{The number of threads, parallelized over \code{sizes}, where 0 means no thread dispatch at all, and 1 or greater dispatches work to that number of worker threads.}

    \item{\dots}{Additional arguments to pass to \code{stream_stats}.}
}

\details{
    TODO.
}

\value{
    TODO.
}

\author{Kylie A. Bemis}

\references{
    B. P. Welford. ``Note on a Method for Calculating Corrected Sums of Squares and Products.'' Technometrics, vol. 4, no. 3, pp. 1-3, Aug. 1962.

    B. O'Neill. ``Some Useful Moment Results in Sampling Problems.'' The American Statistician, vol. 68, no. 4, pp. 282-296, Sep. 2014.
}

\seealso{
    \code{\link{rowsum}}
}

\examples{
set.seed(1)
x <- runif(10)
y <- runif(10)
}

\keyword{univar}
