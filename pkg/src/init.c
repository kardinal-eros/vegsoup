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

void F77_NAME(prdtab)(int *numplt, int *numgrd, double *grid, double *tabprs,
	double *tababs, double *tabnum);

void F77_NAME(prdpth)(int *pa, int *numplt, int *numspc, int *mincls,
	int *maxcls, int *start, int *back, int *numgrd, double *tabprs,
	double *tababs, double *tabnum, int *clusid, double *score);

void F77_NAME(crvbll)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *numtrd);

void F77_NAME(remos)(double *dis, int *clusid, int *numplt, int *numclu,
	double *lim, int *method, int *maxitr, int *numitr, int *bstitr,
	int *numneg, double *sumneg, double *sumdis, int *clssiz, double *width,
	int *neighb, int *curid, int *oldid);

void F77_NAME(tabdev)(double *tab, int *nrow, int *ncol, int *mu, int *ntypes,
	double *devian, double *totdev, double *pval, int *nitr, double *relsum,
	double *colsum, double *spcsum, int *pclass, int *tclass);

static const R_FortranMethodDef FortranEntries[] = {
	{"optpart",   (DL_FUNC) &F77_NAME(optpart),   17},
	{"optsil",    (DL_FUNC) &F77_NAME(optsil),    9},
	{"optindval", (DL_FUNC) &F77_NAME(optindval), 19},
	{"opttdv",    (DL_FUNC) &F77_NAME(opttdv),    11},
	{"optpred",   (DL_FUNC) &F77_NAME(optpred),   18},
	{"prdtab",    (DL_FUNC) &F77_NAME(prdtab),    6},
	{"prdpth",    (DL_FUNC) &F77_NAME(prdpth),    13},
	{"crvbll",    (DL_FUNC) &F77_NAME(crvbll),    6},
	{"remos",     (DL_FUNC) &F77_NAME(remos),     17},
	{"tabdev",    (DL_FUNC) &F77_NAME(tabdev),    14},
	{NULL, NULL, 0}
};

void R_init_vegsoup(DllInfo *dll)
{
	R_registerRoutines(dll, NULL, NULL, FortranEntries, NULL);
	R_useDynamicSymbols(dll, FALSE);
	R_forceSymbols(dll, TRUE);
}
