require(CardinalCore, quietly=TRUE)
require(tinytest, quietly=TRUE)

# peaks locations
y1 <- c(0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 2, 2, 3, 0, 1)
y2 <- c(0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 3, 2, 3, 0, 1)
y3 <- c(0, 0, 0, 0, 1, 0, 0, 0, 0, 0)
y4 <- c(0, 1, 0, 3, 1, 3, 0, 4, 0, 0)

i1 <- peaks_find(y1)
i2 <- peaks_find(y2)
i3 <- peaks_find(y3)
i4 <- peaks_find(y4)
expect_equal(i1, c(4, 7, 13))
expect_equal(i2, c(4, 7, 11))
expect_equal(i3, 5)
expect_equal(i4, c(4, 8))

# peaks snrs
r1 <- peaks_snrs(y1)
r2 <- peaks_snrs(y2)
r3 <- peaks_snrs(y3)
r4 <- peaks_snrs(y4)
ns1 <- mean(abs(y1 - mean(diff(y1))))
ns2 <- mean(abs(y2 - mean(diff(y2))))
ns3 <- mean(abs(y3 - mean(diff(y3))))
ns4 <- mean(abs(y4 - mean(diff(y4))))
expect_equal(r1$snr, y1[r1$index] / ns1)
expect_equal(r2$snr, y2[r2$index] / ns2)
expect_equal(r3$snr, y3[r3$index] / ns3)
expect_equal(r4$snr, y4[r4$index] / ns4)
expect_equal(r1$left_end, c(3, 6, 10))
expect_equal(r1$right_end, c(5, 10, 14))
expect_equal(r2$left_end, c(3, 6, 10))
expect_equal(r2$right_end, c(5, 10, 14))
expect_equal(r3$left_end, 4)
expect_equal(r3$right_end, 6)
expect_equal(r4$left_end, c(3, 7))
expect_equal(r4$right_end, c(7, 9))

# peaks prominences
p1 <- peaks_prominences(y1)
p2 <- peaks_prominences(y2)
p3 <- peaks_prominences(y3)
p4 <- peaks_prominences(y4)
expect_equal(p1$prominence, c(1, 1, 3))
expect_equal(p2$prominence, c(1, 1, 3))
expect_equal(p3$prominence, 1)
expect_equal(p4$prominence, c(3, 4))
expect_equal(p1$left_base, c(3, 6, 10))
expect_equal(p1$right_base, c(5, 10, 14))
expect_equal(p2$left_base, c(3, 6, 10))
expect_equal(p2$right_base, c(5, 10, 14))
expect_equal(p3$left_base, 4)
expect_equal(p3$right_base, 6)
expect_equal(p4$left_base, c(3, 7))
expect_equal(p4$right_base, c(7, 9))

# peaks widths and areas
x <- seq(from=-4, to=4, length.out=1000L)
y <- dnorm(x)
w <- peaks_widths(y, x)
a <- peaks_areas(y, x)
expect_equal(w$width, 2 * sqrt(2 * log(2)), tolerance=1e-4)
expect_equal(a$area, 1, tolerance=1e-4)

# peaks summaries
set.seed(1L)
ys <- replicate(3L, rlnorm(100L), simplify=FALSE)
ps <- peaks_summary(unlist(ys), sizes=lengths(ys))
snrs <- split(ps$snr, rep.int(1:3, ps$counts))
expect_equal(snrs[[1L]], peaks_snrs(ys[[1L]])$snr)
expect_equal(snrs[[2L]], peaks_snrs(ys[[2L]])$snr)
expect_equal(snrs[[3L]], peaks_snrs(ys[[3L]])$snr)

# match to self
n <- 10
x <- seq_len(n)
y <- rep.int(1, n)
g1 <- match_to_self(x, y, tolerance=1)
g2 <- match_to_self(x, y, tolerance=2)
g3 <- match_to_self(x, x, tolerance=2)
expect_equal(g1, c(1, 1, 3, 3, 5, 5, 7, 7, 9, 9))
expect_equal(g2, c(1, 1, 1, 4, 4, 4, 7, 7, 7, 10))
expect_equal(g3, c(1, 4, 4, 4, 7, 7, 7, 10, 10, 10))

# match to ref
set.seed(1)
n <- 21
x <- seq(from=0, to=1, length.out=n)
ref <- sort(runif(5))
match_to_ref(x, ref)
match_to_ref(x, list(ref))

