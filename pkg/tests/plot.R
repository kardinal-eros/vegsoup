require(vegsoup)

data(barmstein)
x <- barmstein

plot(x)
plotPCO(x)
plot(VegsoupPartition(x, k = 2, method = "flexible"))


#	plot method for class VegsoupPartition
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 4)
op <- par(no.readonly = TRUE)
ord <- plot(x)
#	graphical parameters are restored
stopifnot(identical(op$mfrow, par("mfrow")), identical(op$mar, par("mar")))

#	the ordination uses the dissimilarities of the object
s <- scores(ord, display = "sites", choices = seq_along(ord$CA$eig), scaling = "sites", const = 1)
e <- vegan::capscale(as.dist(x) ~ 1)$CA$eig
stopifnot(inherits(ord, "capscale"), all.equal(ord$CA$eig, e))
decostand(x) <- "pa"
stopifnot(!isTRUE(all.equal(plot(x)$CA$eig, e)))

#	ordination can be supplied, plots are matched by names
m <- s[nrow(s):1, 1:2]
partitionNames(x) <- letters[1:getK(x)]
stopifnot(identical(plot(x, ord = m), m))
plot(x, ord = ord, choices = c(3, 1), legend = TRUE, main = "two axes", xlab = "x")
plot(x, ord = ord, choices = 1:4, spider = FALSE, ellipse = FALSE, label = FALSE, main = "four axes")
plot(x, ord = ord, col = 1:2, pch = 1, conf = 0.95, legend = FALSE)

fails <- function (x) inherits(try(x, silent = TRUE), "try-error")
stopifnot(fails(plot(x, ord = m, choices = 1:3)), fails(plot(x, ord = m[-1, ])),
	fails(plot(x, choices = 1)), fails(plot(x, conf = 1)))

#	a single partition, partitions of one or two plots, many partitions
plot(VegsoupPartition(windsfeld, k = 1))
x <- VegsoupPartition(windsfeld, method = "external",
	clustering = c(1, 2, 2, rep(3:50, length.out = nrow(windsfeld) - 3)))
plot(x)
#	ellipses contain the expected share of plots
set.seed(1)
xy <- matrix(rnorm(20000), ncol = 2) %*% matrix(c(2, 1, 0, 1), 2)
e <- vegsoup:::.partitionEllipse(xy, 0.68)
d <- stats::mahalanobis(e, colMeans(xy), cov(xy))
stopifnot(all.equal(d, rep(qchisq(0.68, 2), nrow(e))),
	abs(mean(stats::mahalanobis(xy, colMeans(xy), cov(xy)) < d[1]) - 0.68) < 0.02)
