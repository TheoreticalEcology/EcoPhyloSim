#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* FIXME: 
Check these declarations against the C/Fortran source code.
 
See also comments here https://github.com/florianhartig/BayesianTools/issues/31
*/

/* .Call calls */
// every parameter passed to callModel must be represented as SEXP here
// the number of parameters must be passed to CallEntries
extern SEXP _EcoPhyloSim_callModel(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP);
extern SEXP _EcoPhyloSim_multinomialDrawCounts(SEXP, SEXP);
extern SEXP _EcoPhyloSim_binnedParentCounts(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
        {"_EcoPhyloSim_callModel", (DL_FUNC) & _EcoPhyloSim_callModel, 39},
        {"_EcoPhyloSim_multinomialDrawCounts", (DL_FUNC) & _EcoPhyloSim_multinomialDrawCounts, 2},
        {"_EcoPhyloSim_binnedParentCounts", (DL_FUNC) & _EcoPhyloSim_binnedParentCounts, 10},
        {NULL,                  NULL,                            0}
};

void R_init_EcoPhyloSim(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}