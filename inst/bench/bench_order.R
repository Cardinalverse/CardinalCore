require(CardinalCore, quietly=TRUE)

# ordering on doubles
set.seed(1)
keys <- runif(1e6)
keys <- replace(keys, sample(length(keys), 100L), NA_real_)
s <- samplesort(keys, num.threads=8)

bench::mark(sort(keys), qsort(keys))
bench::mark(order(keys), qorder(keys))
bench::mark(median(keys), qmedian(keys))

set.seed(1)
keys <- runif(1e7)
bench::mark(
	order(keys),
	argsort(keys, num.threads=0),
	argsort(keys, num.threads=1),
	argsort(keys, num.threads=2),
	argsort(keys, num.threads=4),
	argsort(keys, num.threads=8),
	argsort(keys, num.threads=16))
s <- samplesort(keys, num.threads=8)

set.seed(1)
keys <- runif(2.5e8)
bench::mark(
	order(keys),
	argsort(keys, num.threads=8),
	argsort(keys, num.threads=16))

keys2 <- sort(keys)
bench::mark(
	order(keys2),
	qorder(keys2),
	argsort(keys2))
	
v <- sort(keys[sample(length(keys), 10L)])
bench::mark(find_interval(keys, v, num.threads=8))
bench::mark(partition_by_breaks(keys, v, num.threads=8))
bench::mark(argsort(keys, num.threads=8))

# partition
set.seed(1)
g <- sample(6, size=1e7, replace=TRUE)
f <- factor(g)
partition_by_group(g, f)
bench::mark(
	partition_by_group(g, f, num.threads=0)$x,
	partition_by_group(g, f, num.threads=1)$x,
	partition_by_group(g, f, num.threads=2)$x,
	partition_by_group(g, f, num.threads=4)$x,
	partition_by_group(g, f, num.threads=8)$x,
	partition_by_group(g, f, num.threads=16)$x)

# find_interval
set.seed(1)
x <- runif(1e7)
y <- sort(x)
vec <- sort(runif(255L))

bench::mark(
	findInterval(x, vec),
	find_interval(x, vec, num.threads=0),
	find_interval(x, vec, num.threads=1),
	find_interval(x, vec, num.threads=2),
	find_interval(x, vec, num.threads=4),
	find_interval(x, vec, num.threads=8))

bench::mark(
	findInterval(y, vec),
	find_interval(y, vec, num.threads=0),
	find_interval(y, vec, num.threads=1),
	find_interval(y, vec, num.threads=2),
	find_interval(y, vec, num.threads=4),
	find_interval(y, vec, num.threads=8))

