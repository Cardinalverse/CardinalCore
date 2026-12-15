require(CardinalCore, quietly=TRUE)

# ordering on doubles
set.seed(1)
keys <- runif(1e7)
keys2 <- sort(keys)

bench::mark(
	order(keys),
	qorder(keys),
	argsort(keys))
	

bench::mark(
	order(keys2),
	qorder(keys2),
	argsort(keys2))
	
# find_intervals
set.seed(1)
x <- runif(1e7)
y <- sort(x)
vec <- sort(runif(99))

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

