#	cast species (and abundances) given in table footers
#	schema[ 1 ] prune either species or plot
#	schema[ 2 ] prune either abundance or plot

#	species.first = TRUE, abundance.first = FALSE, multiple = TRUE
#	Melica nutans: 262 +, 264 1
#	Carex aterima: 1, 109, 23

#	species.first = TRUE, abundance.first = TRUE, multiple = FALSE
#	Aster bellidiastrum: 1, 5

#	species.first = FALSE, abundance.first = FALSE
#	11: Aster bellidiastrum 1, Linum catharticum +, Lotus comiculatus +

#	species.first = FALSE, abundance.first = TRUE
#	16: + Aruncus dioicus, + Urtica dioica

#	species.first = FALSE, abundance.first = NA
#	1: Sisymbrium officinale, Sambucus nigra

castFooter <- function (file, schema = c(":", "," , " "), species.first = FALSE, abundance.first = TRUE, multiple = TRUE, abundance = "+", layers) {

	if (missing(file)) {
		stop("need a file name")
	}
	if (!missing(layers)) {
		at <- layers[ 1 ]
		layers <- TRUE
	} else {
		layers <- FALSE
	}

#	if (!is.logical(species.first)) {
#		stop("argument species.first must of mode logical")
#	}
	
#	if (is.na(abundance.first)) {
#		message("don't expect to find abundances, set to default: ", abundance)
#	} else {
#		if (!is.logical(abundance.first)) {
#			stop("argument abundance.first must be either of mode logical or NA")
#		}
#	}

#	if (!is.logical(multiple)) {
#		stop("argument species.first must of mode logical")
#	}

	#	separate abundance value from species string
	.separateFirst <- function (x, y) {
		m <- regexpr(y, x) # first schema match
		v <- .trim(substring(x, 1, m)) # value
		s <- .trim(substring(x, m + 1, nchar(x))) # species
		r <- cbind(v, s)
		colnames(r) <- NULL
		return(r)	
	}

	.separateLast <- function (x, y) {
		r <- matrix("", nrow = length(x), ncol = 2)
		for (i in seq_along(x)) {
			p <- max(gregexpr(y, x[ i ])[[ 1 ]]) # position of last schema match
			v <- .trim(substring(x[ i], p + 1, nchar(x[ i ]))) # value
			s <- .trim(substring(x[ i ], 1, p)) # species
			r[ i, 1 ] <- v
			r[ i, 2 ] <- s
		}
		return(r)	
	}
	
	.separate <- function (x, y) {
		r <- strsplit(x, y)
		r <- sapply(r, .trim, simplify = FALSE)
		return(r)
	}
	
	x <- readLines(file)
	
	test <- which(x == "")
	if (length(test > 0)) {
		message("skip line(s) ", test)
		x <- x[ -test ]	
	}
	
	# split schema[1]

	
	if (species.first) { # genu spec: 10 +, 32 1 \n or genu spec: 10, + \n
		
		xx <- strsplit(x, schema[ 1 ], fixed = TRUE)
		
		if (multiple) { # genu spec: 10 +, 32 1 \n
			
			s <- .trim(sapply(xx, "[[", 1)) # species
			pa <- .trim(sapply(xx, "[[", 2)) # plots (and abundances) or vice-versa 
			pa <- strsplit(pa, schema[ 2 ], fixed = TRUE)
			pa <- sapply(pa, .trim, simplify = FALSE)
			s <- rep(s, times = sapply(pa, length))
		
			if (is.na(abundance.first)) {
				p <- unlist(pa)
				a <- rep(abundance, length(s))
			} else {
				if (abundance.first) {
					sa <- .separateFirst(unlist(pa), schema[ 3 ])
				} else {
					sa <- .separateLast(unlist(pa), schema[ 3 ])
				}
				p <- sa[ ,2]
				a <- sa[ ,1]
			}
		}
		
		if (!multiple) { # genu spec: 10, + \n
			s <- .trim(sapply(xx, "[[", 1)) # species
			pa <- .trim(sapply(xx, "[[", 2)) # plots (and abundances) or vice-versa
			
			if (abundance.first) {
				pa <- sapply(pa, function (x) .separate(x, schema[ 3 ]))
				p <- sapply(pa, "tail", 1)
				a <- sapply(pa, "head", 1)
			} else {
				pa <- sapply(pa, function (x) .separate(x, schema[ 3 ]))
				p <- sapply(pa, "head", 1)
				a <- sapply(pa, "tail", 1)
			}
						
		}
	}
	
	if (!species.first) { # 10: genu spec, genu spec \n

		xx <- strsplit(x, schema[ 1 ], fixed = TRUE)
		
		# plot
		p <- .trim(sapply(xx, "[[", 1))	
		# species (and abundance)
		sa <- .trim(sapply(xx, "[[", 2))
		sa <- strsplit(sa, schema[ 2 ], fixed = TRUE)
		sa <- lapply(sa, .trim)
		# expand plot vector
		p <- rep(p, times = sapply(sa, length))
		#	cast string to values and species
		if (is.na(abundance.first)) {
			s <- unlist(sa)
			a <- rep(abundance, length(s))
		} else {
			if (abundance.first) {	
				sa <- .separateFirst(unlist(sa), schema[ 3 ])
			} else {
				sa <- .separateLast(unlist(sa), schema[ 3 ])
			}
			s <- sa[ ,2]
			a <- sa[ ,1]
		}		
	}
	
	if (layers) {
		#	message("new implementation")
		x <- strsplit(s, at)
		s <- sapply(sapply(x, "[", 1), .trim)
		l <- sapply(sapply(x, "[", 2), .trim)
	} else {
		l <- "0l"
	}

	r <- species(cbind(p, s, l, a))

	return(r)
}
