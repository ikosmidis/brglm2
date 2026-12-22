#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* .C calls */
extern void expectedValues(double *mu, double *k, int *ymax, int *n, double *Es2, double *Es2y, double *Es1s2, double *Es3);

static const R_CMethodDef CEntries[] = {
    {"expectedValues", (DL_FUNC) &expectedValues, 8},
    {NULL, NULL, 0}
};

void R_init_brglm2(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
