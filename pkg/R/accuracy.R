#	calculate prediction accuracy statistics for two partitionings
setGeneric("accuracy",
	function (obj1, obj2, match = FALSE)
		standardGeneric("accuracy"),
	signature = c("obj1", "obj2")
)

#	the assignment of rows to columns with the largest sum, each used only once
#	Hungarian method with potentials, O(n^3)
#	returns the column of each row, NA for rows left over if there are less columns
.assignment <- function (x) {
	nr <- nrow(x)
	n <- max(dim(x))
	#	minimise costs of a square matrix
	C <- matrix(0, n, n)
	C[seq_len(nr), seq_len(ncol(x))] <- -x
	
	u <- numeric(n)           # potentials of rows
	v <- numeric(n + 1)       # ... and columns, the last column is auxiliary
	row <- integer(n + 1)     # row assigned to a column, 0 if free
	s <- seq_len(n)
	for (i in s) {
		row[n + 1] <- i
		j <- n + 1
		d <- rep(Inf, n)
		way <- integer(n)
		used <- logical(n + 1)
		repeat {
			used[j] <- TRUE
			r <- row[j]
			free <- s[!used[s]]
			new <- C[r, free] - u[r] - v[free]
			less <- new < d[free]
			d[free[less]] <- new[less]
			way[free[less]] <- j
			to <- free[which.min(d[free])]
			delta <- d[to]
			u[row[used]] <- u[row[used]] + delta
			v[used] <- v[used] - delta
			d[free] <- d[free] - delta
			j <- to
			if (row[j] == 0) break
		}
		#	exchange along the path
		while (j != n + 1) {
			row[j] <- row[way[j]]
			j <- way[j]
		}
	}
	r <- order(row[s])[seq_len(nr)]
	r[r > ncol(x)] <- NA
	return(r)
}

setMethod("accuracy",
	signature(obj1 = "ANY", obj2 = "ANY"),
	function (obj1, obj2, match = FALSE) {

	#	statistics are those of function crosstable.statistics in package polytomous

	#	original author
	#	(C) Antti Arppe 2007-2011
	#	E-mail: antti.arppe@helsinki.fi

	#	Menard, S. (1995). Applied Logistic Regression Analysis.
	#	Sage University Paper Series on Quantitative Applications in the Social Sciences 07-106.
	#	Thousand Oaks: Sage Publications.
	
	#	reference (observed) as row margins, comparison (predicted) as column margins
	# 	according to Menard (1995: 24-32)
	
	if (!isTRUE(match) && !isFALSE(match))
		stop("match must be either TRUE or FALSE", call. = FALSE)

	#	contingency table, and the column m that corresponds to each row
	X <- .crosstab(obj1, obj2, match = match)
	m <- seq_len(nrow(X))
	if (match) {
		a <- .assignment(X)
		#	matched columns first, in the order of rows
		j <- c(a[!is.na(a)], setdiff(seq_len(ncol(X)), a))
		X <- X[, j, drop = FALSE]
		m <- base::match(a, j)
		#	without common plots a match is arbitrary
		m[!is.na(m) & X[cbind(seq_along(m), m)] == 0] <- NA
	}
	N <- sum(X)
	
	sum_r <- rowSums(X) # sum of rows
	sum_c <- colSums(X)[m] # sum of the corresponding columns
	names(sum_c) <- names(sum_r)
	hit <- structure(X[cbind(seq_along(m), m)], names = names(sum_r))
	hit[is.na(m)] <- 0
	
	err_m <- N - sum(hit) # errors with model
	err_p <- N - max(sum_r) # errors without model prediction
	err_c <- sum(sum_r * ((N - sum_r) / N)) # errors without model classification
	
	#	improvement and its test, undefined if there is a single partition
	f <- function (e) {
		if (e == 0) return(c(NA_real_, NA_real_, NA_real_))
		d <- (e / N - err_m / N) / sqrt((e / N) * (1 - e / N) / N)
		c(1 - err_m / e, d, pnorm(d, lower.tail = FALSE))
	}
	lambda <- f(err_p)
	tau <- f(err_c)
	#	the best match is better than expected by chance also for random partitions
	if (match) lambda[2:3] <- tau[2:3] <- NA
	
	recall <- hit / sum_r
	precision <- hit / sum_c
	#	partitions that are present in one of the objects only
	recall[sum_r == 0] <- NA
	precision[is.na(sum_c) | sum_c == 0] <- NA
	
	#	Cohen's kappa
	S <- sum(sum_r * sum_c, na.rm = TRUE)
	kappa <- if (S == N^2) NA_real_ else (N * sum(hit) - S) / (N^2 - S)

	res <- list(
	accuracy = sum(hit) / N,
	recall.predicted = recall,
	precision.predicted = precision,
	lambda.prediction = lambda[1],
	tau.classification = tau[1],
	d.lambda.prediction = lambda[2],
	d.tau.classification = tau[2],
	p.lambda.prediction = lambda[3],
	p.tau.classification = tau[3],
	f1.predicted = 2 * hit / (sum_r + ifelse(is.na(sum_c), 0, sum_c)),
	kappa = kappa,
	confusion = X)
	if (match) res$match <- structure(colnames(X)[m], names = rownames(X))
	
	return(res)
}
)
