/* registration of native routines */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/RS.h>
#include <R_ext/Rdynload.h>

void F77_NAME(optpart)(double *simptp, double *simptc, double *simctc,
	double *simrat, double *cardin, int *numplt, int *numclu, double *musubx,
	double *final, int *clusid, double *maxdmu, int *maxitr, int *numitr,
	double *dratio, double *maxdif, double *dltamu, int *pltdif);

void F77_NAME(optsil)(double *simptp, int *clusid, int *numplt, int *numclu,
	int *maxitr, double *sils, int *numitr, double *sumsim, int *clssiz);

void F77_NAME(optindval)(int *ptr, int *spc, double *val, int *numocc,
	int *numplt, int *numspc, int *clusid, int *numcls, int *maxitr,
	int *minsiz, double *sums, int *numitr, double *abu, int *occ, int *clssiz,
	double *totabu, int *top, double *sumind, double *crtpr);

void F77_NAME(opttdv)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *maxitr, int *minsiz, int *numitr, double *tdv, int *cnt,
	int *clssiz);

void F77_NAME(optpred)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *maxitr, int *numitr, double *start, double *score,
	double *shrink, int *cnt, int *clssiz, int *spctot, double *clsscr,
	int *usewgt, double *wgt, double *nbr, int *crtrn);

void F77_NAME(prdtab)(int *numplt, int *numgrd, double *grid, int *numfrq,
	int *frq, double *tabprs, double *tababs, double *tabnum);

void F77_NAME(crvbll)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *numtrd);

void F77_NAME(remos)(double *dis, int *clusid, int *numplt, int *numclu,
	double *lim, int *method, int *maxitr, int *numitr, int *bstitr,
	int *numneg, double *sumneg, double *sumdis, int *clssiz, double *width,
	int *neighb, int *curid, int *oldid);

void F77_NAME(tabdev)(double *tab, int *nrow, int *ncol, int *mu, int *ntypes,
	double *devian, double *totdev, double *pval, int *nitr, double *relsum,
	double *colsum, double *spcsum, int *pclass, int *tclass);

/* TWINSPAN, twinspan.f */
void F77_NAME(pseudo)(int *mm, int *nn, int *nmax, int *nl, int *ndat,
	int *nspec, int *idat, int *lcut, int *jnflag, int *jname1, int *jnam,
	int *indpot, int *iiy);

void F77_NAME(class)(int *mm, int *nn, int *ndat, int *mind, int *mmz,
	int *mms, int *ix, int *iclass, int *iirow, int *iaddr, int *indpot,
	int *indord, int *izone, int *iy, int *jjcol, int *idat, int *indsig,
	int *ipict, double *x, double *xx, double *rtot, double *rrwt,
	double *rowwgt, double *y, double *yy, double *ctot, double *ccwt,
	double *colwgt, int *jname1, int *jnam, double *x3, double *x4,
	double *x5, int *lind, int *inlevmax, int *inmmin, double *eigen,
	int *indics, int *limpos, int *isec);

/* prdcall.c */
SEXP prdovl_call(SEXP pa);

SEXP prdpth_call(SEXP pa, SEXP mincls, SEXP start, SEXP first, SEXP back,
	SEXP tabprs, SEXP tababs, SEXP tabnum, SEXP spcfrq, SEXP ovl);

static const R_CallMethodDef CallEntries[] = {
	{"prdovl", (DL_FUNC) &prdovl_call, 1},
	{"prdpth", (DL_FUNC) &prdpth_call, 10},
	{NULL, NULL, 0}
};

static const R_FortranMethodDef FortranEntries[] = {
	{"optpart",   (DL_FUNC) &F77_NAME(optpart),   17},
	{"optsil",    (DL_FUNC) &F77_NAME(optsil),    9},
	{"optindval", (DL_FUNC) &F77_NAME(optindval), 19},
	{"opttdv",    (DL_FUNC) &F77_NAME(opttdv),    11},
	{"optpred",   (DL_FUNC) &F77_NAME(optpred),   18},
	{"prdtab",    (DL_FUNC) &F77_NAME(prdtab),    8},
	{"crvbll",    (DL_FUNC) &F77_NAME(crvbll),    6},
	{"remos",     (DL_FUNC) &F77_NAME(remos),     17},
	{"tabdev",    (DL_FUNC) &F77_NAME(tabdev),    14},
	{"pseudo",    (DL_FUNC) &F77_NAME(pseudo),    13},
	{"class",     (DL_FUNC) &F77_NAME(class),     40},
	{NULL, NULL, 0}
};

void R_init_vegsoup(DllInfo *dll)
{
	R_registerRoutines(dll, NULL, CallEntries, FortranEntries, NULL);
	R_useDynamicSymbols(dll, FALSE);
	R_forceSymbols(dll, TRUE);
}
