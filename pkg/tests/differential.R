#	differential taxa, compared with the results printed in Tsiripidis et al. (2009)

require(vegsoup)

f <- vegsoup:::.differential

#	constancy values, followed by the result for each group and the name
#	p: positive, n: negative, b: positive-negative (pn), -: not differentiating
parse <- function (x, k) {
	x <- strsplit(x, " ")
	r <- t(sapply(x, function (y) strsplit(y[k + 1], "")[[1]]))
	r[r == "b"] <- "pn"
	list(x = t(sapply(x, function (y) as.numeric(y[seq_len(k)]))),
		r = r,
		taxon = sapply(x, function (y) paste(y[-seq_len(k + 1)], collapse = " ")))
}
#	index of species with a different result
compare <- function (p) {
	r <- t(apply(p$x, 1, f))
	which(rowSums(r != p$r) > 0)
}

#	worked example in the text
stopifnot(f(c(0, 10, 30, 80, 100)) == c("n", "n", "pn", "p", "p"))
#	order of groups does not matter
stopifnot(f(c(80, 0, 30, 100, 10)) == c("p", "n", "pn", "p", "n"))

#	table 1, simulated data
t1 <- parse(readLines(textConnection("25 0 0 pnn
50 0 0 pnn
75 0 0 pnn
100 0 0 pnn
25 25 0 ppn
50 25 0 ppn
75 25 0 pbn
100 25 0 pbn
50 50 0 ppn
75 50 0 ppn
100 50 0 ppn
75 75 0 ppn
100 75 0 ppn
100 100 0 ppn
25 25 25 ---
50 25 25 ---
75 25 25 pnn
100 25 25 pnn
50 50 25 ---
75 50 25 p-n
100 50 25 p-n
75 75 25 ppn
100 75 25 ppn
100 100 25 ppn
50 50 50 ---
75 50 50 ---
100 50 50 ---
75 75 50 ---
100 75 50 ---
100 100 50 ---
75 75 75 ---
100 75 75 ---
100 100 75 ---
100 100 100 ---")), 3)
stopifnot(nrow(t1$x) == 34, length(compare(t1)) == 0)

#	table 2, beech forests
t2 <- parse(readLines(textConnection("80 28 1 0 0 pbnnn Calamagrostis arundinacea
69 4 22 1 24 pnnnn Vaccinium myrtillus
52 19 23 17 0 p-p-n Epilobium montanum
40 4 14 5 0 pn-nn Rubus idaeus
33 2 0 0 0 pnnnn Pinus sylvestris
30 7 14 7 0 p---n Veronica officinalis
27 5 0 0 0 p-nnn Symphytum tuberosum
23 18 1 5 0 p-n-n Hypericum perforatum
22 3 0 0 0 p-nnn Poa pratensis angustifolia
20 14 0 1 0 p-n-n Rosa canina
74 97 66 77 12 ppppn Poa nemoralis
24 46 49 80 0 ppppn Veronica chamaedrys
47 27 25 14 0 ppp-n Monotropa hypopitys
100 67 23 4 0 ppnnn Luzula luzuloides
71 67 0 16 0 ppnnn Euphorbia amygdaloides
33 72 20 77 0 ppbpn Pteridium aquilinum
60 36 10 2 0 ppnnn Deschampsia flexuosa
50 38 0 10 0 ppnnn Carex digitata
32 51 6 5 6 ppnnn Galium mollugo agg.
28 47 1 8 0 ppnnn Primula veris
21 47 1 8 0 ppn-n Corylus avellana
37 2 73 13 82 pnpnp Orthilia secunda
26 5 0 0 35 pnnnp Rosa pendulina
22 72 2 18 0 -pnnn Campanula persicifolia
19 30 0 0 0 -pnnn Digitalis viridiflora
12 30 0 0 0 -pnnn Hypericum cerastoides
12 40 0 3 0 -pnnn Prunus avium
10 75 2 18 0 npnnn Quercus petraea medwediewii
8 37 0 17 0 npn-n Dactylis glomerata
8 26 0 0 0 -pnnn Tanacetum corymbosum
7 36 2 1 0 bpnnn Hieracium olympicum
7 28 0 1 0 -pnnn Silene atropurpurea
3 36 0 20 3 npn-n Fraxinus ornus
1 27 1 1 0 npnnn Epilobium lanceolatum
1 25 0 8 0 npn-n Chamaecytisus austriacus
1 30 1 18 0 npn-n Rosa arvensis
1 21 0 0 0 -pnnn Crataegus monogyna var. monogyna
1 20 0 0 0 -pnnn Thymus species
0 32 2 19 0 npn-n Melittis melissophyllum albida
0 44 20 69 0 npppn Luzula forsteri
0 24 2 44 0 npnpn Viola alba
0 32 0 27 0 npnpn Sorbus torminalis
1 32 2 23 0 npnpn Asplenium adiantum-nigrum
0 0 24 57 0 nnppn Lathyrus alpestris
1 0 85 70 44 nnppp Galium rotundifolium
1 0 40 44 94 nnppp Luzula sylvatica
0 1 25 58 65 nnppp Festuca drymeja
12 15 23 41 0 --ppn Moehringia trinervia
0 8 14 83 0 nnnpn Lathyrus laxiflorus laxiflorus
0 0 6 66 0 nnnpn Cyclamen hederifolium
22 32 11 55 26 --np- Rubus hirtus
0 8 9 54 0 nnnpn Physospermum cornubiense
0 10 1 53 0 nnnpn Hedera helix
0 4 5 53 0 nnnpn Primula acaulis
1 18 5 47 0 n-npn Melica uniflora
9 20 7 43 0 ---pn Festuca heterophylla
0 0 8 41 0 nnnpn Campanula spatulata
2 8 12 40 26 n--p- Sanicula europaea
0 4 10 38 0 nn-pn Doronicum orientale
0 0 7 34 0 nnnpn Crocus veluchensis
0 2 1 34 0 nnnpn Lathyrus venetus
0 6 8 34 0 nn-pn Polystichum setiferum
4 9 0 34 0 n-npn Ostrya carpinifolia
0 2 2 33 0 nnnpn Polygonatum odoratum
0 10 0 33 0 n-npn Lathyrus niger niger
14 15 13 33 0 ---pn Epipactis helleborine
0 0 3 31 0 nnnpn Ilex aquifolium
0 0 0 30 0 nnnpn Galium laconicum
0 0 1 30 0 nnnpn Trifolium pignantii
15 13 5 30 0 --npn Campanula patula et sparsa
0 11 3 29 0 n-npn Castanea sativa
0 8 2 29 0 n-npn Silene italica italica
0 0 2 27 0 nnnpn Vicia cracca
10 6 12 27 0 ---pn Polypodium vulgare
4 16 5 27 0 ---pn Satureja vulgaris
0 0 4 24 0 nn-pn Hieracium bracteolatum
4 5 6 23 0 ---pn Cystopteris fragilis
0 2 5 21 0 n--pn Cephalanthera longifolia
0 0 0 20 0 nnnpn Selinum silaifolium
0 0 18 49 56 nn-pp Galium odoratum
0 0 1 38 38 nnnpp Daphne laureola
15 0 42 23 100 nn-np Abies borisii-regis
21 6 24 11 94 nnnnp Prenanthes purpurea
52 33 35 55 91 -nn-p Aremonia agrimonioides
0 0 0 0 65 nnnnp Cardamine graeca
0 0 0 7 62 nnnnp Euphorbia heldreichii
7 0 0 0 59 nnnnp Sorbus aucuparia
20 0 10 2 56 -n-bp Corallorhiza trifida
0 0 12 17 53 nnn-p Satureja grandiflora
10 20 5 23 47 n-n-p Saxifraga rotundifolia
0 0 0 0 41 nnnnp Polystichum lonchitis
0 0 0 0 38 nnnnp Pinus heldreichii
1 1 0 0 38 nnnnp Sorbus aria
0 0 0 0 35 nnnnp Euonymus verrucosus
0 0 0 0 29 nnnnp Cotoneaster nebrodensis
0 0 0 0 29 nnnnp Polystichum aculeatum
0 2 8 13 26 nn--p Cephalanthera rubra
2 9 1 9 24 n-n-p Solidago virgaurea
3 0 1 0 24 -nnnp Pyrola chlorantha
7 0 4 0 21 -n-np Pyrola minor
2 2 0 3 21 --n-p Lilium martagon
47 67 75 82 71 ----- Mycelis muralis
44 66 44 72 41 ----- Potentilla micrantha
33 30 53 43 38 ----- Neottia nidus-avis
38 44 34 52 18 ----- Viola riviniana et reichenbachiana
25 38 32 39 50 ----- Hieracium murorum et spec.
44 15 13 13 21 ----- Fragaria vesca
11 15 14 16 26 ----- Cardamine bulbifera
7 21 3 9 18 ----- Hieracium racemosum")), 5)
stopifnot(nrow(t2$x) == 109)
#	Hieracium olympicum (7 % in group A) and Corallorhiza trifida (2 % in group D) are printed as
#	positive-negative, but this needs at least 20 %; the reason is unknown for Campanula persicifolia
stopifnot(setequal(t2$taxon[compare(t2)],
	c("Campanula persicifolia", "Hieracium olympicum", "Corallorhiza trifida")))

#	values equal to the threshold, 100 * 0.28 + 20 is not exact
stopifnot(f(c(100 * 7 / 25, 100 * 19 / 25)) == c("n", "p"))
stopifnot(f(c(28, 75.9)) == "-")

#	method for class VegsoupPartition
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)
d <- differential(x, min.size = 0)
stopifnot(identical(dimnames(d$differential), dimnames(constancy(x))))
stopifnot(all.equal(round(d$constancy), constancy(x), check.attributes = FALSE))
stopifnot(sapply(seq_len(ncol(x)), function (i) {
	identical(unname(d$differential[i, ]), unname(f(d$constancy[i, ])))
}))
stopifnot((d$type == "none") == (rowSums(d$differential != "-") == 0))
stopifnot((d$type == "full") == (rowSums(d$differential == "-") == 0))
#	every differentiating species has a positive and a negative partition
i <- d$type != "none"
stopifnot(any(i))
stopifnot(rowSums(d$differential[i, ] == "p") > 0, rowSums(d$differential[i, ] == "n") > 0)

#	message for small partitions, no result for a single partition
stopifnot(inherits(try(withCallingHandlers(differential(x, min.size = 1000),
	message = function (m) stop("message")), silent = TRUE), "try-error"))
stopifnot(is.null(suppressMessages(differential(VegsoupPartition(windsfeld, k = 1)))))
