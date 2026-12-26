/* Taken from package optpart, version 3.0-3, by David W. Roberts, GPL (>= 2) */
#include <R.h>
#include <Rmath.h>
void F77_SUB(rndstart)(void){GetRNGstate();}
void F77_SUB(rndend)(void){PutRNGstate();}
double F77_SUB(unifrnd)(void){return runif(0,1);}
