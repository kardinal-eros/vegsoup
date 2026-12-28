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

void F77_NAME(optindval)(double *veg, int *numplt, int *numspc, int *clusid,
	int *numcls, double *relfrq, double *relabu, double *indval,
	double *indcls, int *clstab, int *maxcls, double *sumind, int *maxitr,
	int *minsiz, double *sums, int *numitr, int *tmpclu);

void F77_NAME(opttdv)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *maxitr, int *minsiz, int *numitr, double *tdv, int *cnt,
	int *clssiz);

void F77_NAME(optpred)(int *pa, int *numplt, int *numspc, int *clusid,
	int *numcls, int *maxitr, int *numitr, double *start, double *score,
	double *shrink, int *cnt, int *clssiz, int *spctot, double *clsscr);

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
	{"optindval", (DL_FUNC) &F77_NAME(optindval), 17},
	{"opttdv",    (DL_FUNC) &F77_NAME(opttdv),    11},
	{"optpred",   (DL_FUNC) &F77_NAME(optpred),   14},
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
