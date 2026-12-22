require(CardinalCore, quietly=TRUE)

# ordering on doubles
set.seed(1)
keys <- runif(1e6)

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

set.seed(1)
keys <- runif(2.5e7)
bench::mark(order(keys), argsort(keys, num.threads=16))

keys2 <- sort(keys)
bench::mark(
	order(keys2),
	qorder(keys2),
	argsort(keys2))
	
v <- sort(keys[sample(length(keys), 10L)])
bench::mark(find_intervals(keys, v, num.threads=8))
bench::mark(argsort(keys, num.threads=8))

# find_intervals
set.seed(1)
x <- runif(1e7)
y <- sort(x)
vec <- sort(runif(255L))

bench::mark(
	findInterval(x, vec),
	find_intervals(x, vec, num.threads=0),
	find_intervals(x, vec, num.threads=1),
	find_intervals(x, vec, num.threads=2),
	find_intervals(x, vec, num.threads=4),
	find_intervals(x, vec, num.threads=8))

bench::mark(
	findInterval(y, vec),
	find_intervals(y, vec, num.threads=0),
	find_intervals(y, vec, num.threads=1),
	find_intervals(y, vec, num.threads=2),
	find_intervals(y, vec, num.threads=4),
	find_intervals(y, vec, num.threads=8))

