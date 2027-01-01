/* Written for vegsoup. Calls of Fortran subroutines that don't copy their
   arguments, see predstride.f90 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/RS.h>

void F77_NAME(prdovl)(int *pa, int *numplt, int *numspc, int *ovl, double *dis);

void F77_NAME(prdpth)(int *pa, int *numplt, int *numspc, int *mincls,
	int *maxcls, int *start, int *back, int *numgrd, int *numfrq,
	double *tabprs, double *tababs, double *tabnum, int *spcfrq, int *ovl,
	int *clusid, double *score);

/* pa: integer matrix, species in rows */
SEXP prdovl_call(SEXP pa)
{
	int numspc = nrows(pa), numplt = ncols(pa);
	const char *names[] = {"ovl", "dis", ""};

	if (!isInteger(pa)) error("need an integer matrix");
	SEXP r = PROTECT(mkNamed(VECSXP, names));
	SEXP ovl = allocMatrix(INTSXP, numplt, numplt);
	SET_VECTOR_ELT(r, 0, ovl);
	SEXP dis = allocVector(REALSXP, (R_xlen_t) numplt * (numplt - 1) / 2);
	SET_VECTOR_ELT(r, 1, dis);
	F77_CALL(prdovl)(INTEGER(pa), &numplt, &numspc, INTEGER(ovl), REAL(dis));
	UNPROTECT(1);
	return r;
}

/* start: integer matrix, partitions into mincls and more clusters
   first: a further start for mincls or NULL
   tab: list, see .predstride.tables() */
SEXP prdpth_call(SEXP pa, SEXP mincls, SEXP start, SEXP first, SEXP back,
	SEXP tabprs, SEXP tababs, SEXP tabnum, SEXP spcfrq, SEXP ovl)
{
	int numspc = nrows(pa), numplt = ncols(pa), numcls = ncols(start);
	int min = asInteger(mincls), max = min + numcls - 1, bck = asInteger(back);
	int numgrd = nrows(tabnum);
	const char *names[] = {"part", "score", ""};

	if (!isInteger(pa) || !isInteger(start) || !isInteger(spcfrq) ||
		!isInteger(ovl) || !(isNull(first) || isInteger(first)) ||
		!isReal(tabprs) || !isReal(tababs) || !isReal(tabnum))
		error("wrong type of argument");
	R_xlen_t size = (R_xlen_t) numgrd * (numplt + 1);
	int numfrq = (int) (XLENGTH(tabprs) / size);
	if (nrows(start) != numplt || LENGTH(spcfrq) != numspc ||
		XLENGTH(ovl) != (R_xlen_t) numplt * numplt ||
		(!isNull(first) && LENGTH(first) != numplt) ||
		XLENGTH(tabnum) != size || XLENGTH(tabprs) != size * numfrq ||
		XLENGTH(tababs) != size * numfrq)
		error("arguments do not match");

	SEXP r = PROTECT(mkNamed(VECSXP, names));
	SEXP part = allocMatrix(INTSXP, numplt, numcls);
	SET_VECTOR_ELT(r, 0, part);
	SEXP score = allocVector(REALSXP, numcls);
	SET_VECTOR_ELT(r, 1, score);
	int *p = INTEGER(part);
	for (R_xlen_t i = 0; i < XLENGTH(part); i++) p[i] = 0;
	if (!isNull(first)) {
		for (int i = 0; i < numplt; i++) p[i] = INTEGER(first)[i];
	}
	F77_CALL(prdpth)(INTEGER(pa), &numplt, &numspc, &min, &max, INTEGER(start),
		&bck, &numgrd, &numfrq, REAL(tabprs), REAL(tababs), REAL(tabnum),
		INTEGER(spcfrq), INTEGER(ovl), p, REAL(score));
	UNPROTECT(1);
	return r;
}
