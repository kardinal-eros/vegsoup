#	names of partitions

require(vegsoup)

fails <- function (x, text) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(text, r)
}
#	name of the partition of each plot
f <- function (x) {
	n <- partitionNames(x)
	stopifnot(validObject(x), length(n) == getK(x))
	structure(n[match(partitioning(x), sort(unique(partitioning(x))))], names = rownames(x))
}

`partitioning<-` <- vegsoup:::`partitioning<-` # not exported

data(windsfeld)
a <- structure(as.character(windsfeld$alliance), names = rownames(windsfeld))
x <- VegsoupPartition(windsfeld, clustering = "alliance")
stopifnot(identical(f(x), a), identical(partitionNames(x), sort(unique(a))))
stopifnot(is.numeric(partitioning(x)))
stopifnot(identical(f(VegsoupPartition(windsfeld, clustering = a)), a))
#	order of levels, unused levels are dropped
l <- c("unused", rev(sort(unique(a))))
y <- VegsoupPartition(windsfeld, clustering = factor(a, levels = l))
stopifnot(identical(f(y), a), identical(partitionNames(y), l[-1]))

#	objects without names
z <- VegsoupPartition(x, k = 4)
stopifnot(length(z@labels) == 0, identical(partitionNames(z), as.character(1:4)))
z <- VegsoupPartition(x, clustering = partitioning(x))
stopifnot(length(z@labels) == 0)
z <- VegsoupPartition(windsfeld, clustering = rep("a", nrow(windsfeld)))
stopifnot(identical(partitionNames(z), "a"))
#	numbers of the sites data have a meaning, except 1 to k
z <- windsfeld
z$num <- rep(c(10, 20), length.out = nrow(z))
stopifnot(identical(partitionNames(VegsoupPartition(z, clustering = "num")), c("10", "20")))
stopifnot(length(VegsoupPartition(z, clustering = z$num)@labels) == 0)
z$num <- z$num / 10
stopifnot(length(VegsoupPartition(z, clustering = "num")@labels) == 0)

#	replacement
z <- x
partitionNames(z) <- LETTERS[seq_len(getK(z))]
stopifnot(identical(partitionNames(z), LETTERS[seq_len(getK(z))]))
stopifnot(fails(partitionNames(z) <- "A", "a name for each"))
stopifnot(fails(partitionNames(z) <- rep("A", getK(z)), "unique"))
z@labels[2] <- "A"
stopifnot(fails(validObject(z), "unique"))
partitionNames(z) <- NULL
stopifnot(identical(partitionNames(z), as.character(seq_len(getK(z)))))
z <- x
partitioning(z) <- partitioning(z)
stopifnot(identical(f(z), a))
partitioning(z) <- rev(as.vector(partitioning(z)))
stopifnot(length(z@labels) == 0)

#	names follow the partitions
i <- which(partitioning(x) %in% c(2, 4, 5))
stopifnot(identical(f(x[i, ]), a[i]), identical(f(x[rev(i), ]), a[rev(i)]))
stopifnot(identical(f(partition(x, 3)), a[partitioning(x) == 3]))
stopifnot(identical(f(fidelity(x, verbose = FALSE)), a))
stopifnot(identical(f(as(fidelity(x, verbose = FALSE), "VegsoupPartition")), a))
s <- seriation(x)
stopifnot(identical(f(s), a[rownames(s)]))
r <- reorder(x, as.dendrogram(x))
stopifnot(!identical(partitioning(r), partitioning(x)), identical(f(r), a))
r <- hcr(partition(x, which(partitions(x) > 4)), size = 3, nperm = 10)
stopifnot(identical(f(r), a[rownames(r)]))

y <- isolate(x, rownames(x)[c(1, 5)])
b <- replace(a, c(1, 5), "isolated")
stopifnot(identical(f(y), b))
i <- rownames(x)[partitioning(x) == 2] # partition 2 disappears
stopifnot(identical(f(isolate(x, i)), replace(a, i, "isolated")))

i <- partitioning(x) <= 3
y <- bind(x[i, ], x[!i, ])
stopifnot(identical(f(y), a[rownames(y)]))
i <- seq_len(nrow(x)) %% 2 == 0
y <- bind(x[i, ], x[!i, ])
stopifnot(sub("[.]1$", "", f(y)) == a[rownames(y)])
y <- bind(x[i, ], VegsoupPartition(windsfeld[!i, ], k = 2))
stopifnot(identical(f(y)[rownames(x)[i]], a[i]))

i <- seq(3, nrow(windsfeld), by = 10)
y <- x[-i, ]
z <- predict(y, windsfeld[i, ], type = "partition")
stopifnot(identical(f(z)[rownames(y)], a[-i]))
stopifnot(f(z)[rownames(x)[i]] == partitionNames(y)[predict(y, windsfeld[i, ])$partition])

#	optimization may drop partitions,
#	plots are moved to other partitions, but most of them remain
for (g in list(optsil, remos, optindval, opttdv, optpred)) {
	#	many partitions, some of them have a single plot
	y <- VegsoupPartition(windsfeld, k = 25)
	n <- paste0("p", partitioning(y))
	y <- VegsoupPartition(windsfeld, clustering = n)
	z <- suppressMessages(g(y))
	stopifnot(mean(f(z) == n) > 0.4)
}
n <- c("single", rep(c("x", "y"), length.out = nrow(windsfeld) - 1))
y <- VegsoupPartition(windsfeld, clustering = n, polish = TRUE)
stopifnot(validObject(y), length(partitionNames(y)) == getK(y))

#	comparison by name
y <- x
q <- a
q[a == partitionNames(x)[2]] <- partitionNames(x)[5]
y <- VegsoupPartition(windsfeld, clustering = q)
stopifnot(getK(y) == getK(x) - 1)
r <- confusion(x, y)
stopifnot(identical(dim(r$confusion), rep(getK(x), 2L)), sum(r$confusion) == nrow(x))
stopifnot(identical(rownames(r$confusion), colnames(r$confusion)))
stopifnot(all.equal(r$correct, mean(a == q) * 100))
s <- accuracy(x, y)
stopifnot(all.equal(s$accuracy, mean(a == q)), sum(is.na(s$precision.predicted)) == 1)
stopifnot(identical(names(which(is.na(s$precision.predicted))), partitionNames(x)[2]))
stopifnot(sum(is.na(accuracy(y, x)$recall.predicted)) == 1)
#	the order of plots does not matter
stopifnot(all.equal(confusion(x, y[rev(seq_len(nrow(y))), ]), r))
#	a different set of names in the same order would be wrong by number
z <- VegsoupPartition(windsfeld, clustering = factor(a, levels = rev(sort(unique(a)))))
stopifnot(confusion(x, z)$correct == 100)
#	by number as before
y <- VegsoupPartition(windsfeld, k = getK(x))
r <- confusion(x, y)
stopifnot(all.equal(r$correct, mean(partitioning(x) == partitioning(y)) * 100))
stopifnot(fails(confusion(x, VegsoupPartition(windsfeld, k = 2)), "Numbers of k differ"))
stopifnot(fails(accuracy(x, VegsoupPartition(windsfeld, k = 2)), "Numbers of k differ"))
stopifnot(fails(confusion(x, x[-1, ]), "same plots"))

#	partitions of earlier versions
old <- VegsoupPartition(windsfeld, clustering = partitioning(x))
attr(old, "labels") <- NULL
stopifnot(!.hasSlot(old, "labels"))
stopifnot(identical(partitionNames(old), as.character(seq_len(getK(x)))))
stopifnot(validObject(old[1:20, ]), confusion(old, x)$correct == 100)
y <- updateVegsoup(old)
stopifnot(validObject(y), identical(updateVegsoup(y), y))
z <- fidelity(old, verbose = FALSE)
stopifnot(validObject(z), validObject(VegsoupPartition(old, k = 3)), validObject(optsil(old)))
attr(z, "labels") <- NULL
stopifnot(validObject(VegsoupPartition(z, k = 3)), validObject(updateVegsoup(z)))
