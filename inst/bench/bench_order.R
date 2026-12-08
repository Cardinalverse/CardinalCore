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
	

