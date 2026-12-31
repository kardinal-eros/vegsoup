#	TWINSPAN and its modification by Rolecek et al. (2009)

require(vegsoup)

core <- vegsoup:::.twinspan
split <- vegsoup:::.twinsplit

data(windsfeld)
x <- twinspan(windsfeld)
m <- vegsoup:::.cast(windsfeld, "numeric")

#	results of package twinspan 0.9-9, numbers of plots
stopifnot(table(cut(x, 1)) == c(77, 24))
stopifnot(names(table(cut(x, 2))) == 4:7, table(cut(x, 2)) == c(14, 63, 16, 8))
stopifnot(all.equal(x$quadrat$eig[1:3], c(0.447, 0.408, 0.633), tolerance = 1e-3))
stopifnot(identical(names(cut(x)), rownames(windsfeld)))
stopifnot(identical(names(cut(x, what = "species")), colnames(windsfeld)))

#	indicators separate the groups, score is the sum of signs
j <- x$quadrat$indicators[, 1]
j <- j[j != 0]
s <- vegsoup:::.twinstack(x)
s <- s[, abs(j), drop = FALSE] %*% sign(j)
stopifnot(mean((s >= x$quadrat$positivelimit[1]) == (cut(x, 1) == 3)) > 0.9)

#	pseudospecies
p <- vegsoup:::.twinstack(x)
stopifnot(sum(p) == sum(sapply(x$cutlevels, function (i) sum(m > 0 & m >= i))))

#	species are arranged along the diagonal
i <- m[x$quadrat$index, x$species$labels[x$species$index]] > 0
stopifnot(cor(row(i)[i], col(i)[i]) > 0)

#	two distinct groups
y <- matrix(0, 20, 20, dimnames = list(1:20, letters[1:20]))
i <- (row(y) + col(y)) %% 3 > 0
y[1:12, 1:10] <- i[1:12, 1:10]
y[13:20, 11:20] <- i[13:20, 11:20]
y[, 10] <- 1
g <- core(y, cutlevels = 0, levmax = 1)$quadrat$iclass
stopifnot(length(unique(g[1:12])) == 1, length(unique(g[13:20])) == 1, g[1] != g[20])

#	cover regardless of standardization
z <- windsfeld
decostand(z) <- "pa"
stopifnot(identical(twinspan(z)$quadrat, x$quadrat))

#	total inertia is that of a correspondence analysis
h <- vegsoup:::.twinheterogeneity(x)
y <- p[1:30, ]
y <- y[, colSums(y) > 0]
w <- pmin(colSums(y) / 6, 1)
w <- ifelse(w < 1, w * 0.99 + 0.01, 1)
stopifnot(all.equal(h(1:30), vegan::cca(sweep(y, 2, w, "*"))$tot.chi))

#	the most heterogeneous group is divided next, partitions are nested
part <- lapply(2:8, function (k) VegsoupPartition(windsfeld, k = k, method = "twinspan"))
stopifnot(sapply(part, getK) == 2:8)
for (i in 2:length(part)) {
	a <- partitioning(part[[i - 1]])
	b <- partitioning(part[[i]])
	stopifnot(rowSums(table(b, a) > 0) == 1)
	j <- which(colSums(table(b, a) > 0) == 2)
	v <- sapply(seq_len(i), function (g) if (sum(a == g) < 5) 0 else h(which(a == g)))
	stopifnot(which.max(v) == j)
}

#	the same groups as in the tree
t1 <- cutree(as.hclust(x, "heterogeneity"), 6)
g <- t1[match(cut(x), as.integer(sub(" .*", "", names(t1))))]
stopifnot(rowSums(table(g, partitioning(part[[5]])) > 0) == 1)
t1 <- cutree(as.hclust(x), 4)
g <- t1[match(cut(x), as.integer(sub(" .*", "", names(t1))))]
stopifnot(rowSums(table(g, cut(x, 2)) > 0) == 1)
stopifnot(!is.unsorted(as.hclust(x, "heterogeneity")$height))

#	other arguments
for (i in c("whittaker", "dissimilarity")) {
	stopifnot(getK(VegsoupPartition(windsfeld, k = 5, method = "twinspan", heterogeneity = i)) == 5)
}
r <- VegsoupPartition(windsfeld, k = 4, method = "twinspan", cutlevels = 0)
stopifnot(!identical(partitioning(r), partitioning(part[[3]])))

#	less partitions than requested
r <- tryCatch(VegsoupPartition(windsfeld, k = 5, method = "twinspan", groupmin = 70), warning = conditionMessage)
stopifnot(grepl("only 3 instead of 5", r))

#	OptimStride() keeps partitions together with further arguments
o <- OptimStride(windsfeld, k = 4, method = c("ward", "twinspan"), cutlevels = 0, verbose = FALSE)
r <- VegsoupPartition(windsfeld, k = 4, method = "twinspan", cutlevels = 0)
stopifnot(identical(VegsoupPartition(o, k = 4, method = "twinspan"), r))
#	not among the defaults
stopifnot(!any(eval(formals(OptimStride)$method) == "twinspan"))

#	errors
fails <- function (x) inherits(try(x, silent = TRUE), "try-error")
stopifnot(fails(twinspan(m)))
stopifnot(fails(twinspan(windsfeld, cutlevels = c(0, 5, 2))))
stopifnot(fails(twinspan(windsfeld, cutlevels = 0:9)))
stopifnot(fails(twinspan(windsfeld, cutlevels = 99)))
stopifnot(fails(twinspan(windsfeld, groupmin = 1)))
stopifnot(fails(twinspan(windsfeld, levmax = 16)))
stopifnot(fails(VegsoupPartition(windsfeld, k = 3, method = "twinspan", alpha = 0.1)))

#	methods
print(x)
summary(x, level = 1)
summary(x, "species", level = 1)
pdf(NULL)
plot(x)
plot(x, "heterogeneity")
dev.off()
