/* Calls the unmodified upstream likelihood_test (rMATS_C/src/myfunc.c) from the prototype.
   Used only by --solver legacy, to separate "same optimiser, less overhead" from solver changes. */
#include <gsl/gsl_vector.h>
#include "include/type.h"
#include "include/myfunc.h"
#include <time.h>
int quiet_printf(const char* f, ...) { (void)f; return 0; }
double rho = 0.9; double cutoff = 0.0001; clock_t dur = 0;
static gsl_vector* v(const double* x, int n) { gsl_vector* r = gsl_vector_alloc(n); for (int i = 0; i < n; i++) gsl_vector_set(r, i, x[i]); return r; }
double rmats_likelihood_test(const double* i1, const double* s1, int n1, const double* i2, const double* s2, int n2, int li, int ls, double c) {
    gsl_vector *a = v(i1, n1), *b = v(i2, n2), *d = v(s1, n1), *e = v(s2, n2); cutoff = c;
    double p = likelihood_test(a, b, d, e, li, ls, 1, "x"); gsl_vector_free(a); gsl_vector_free(b); gsl_vector_free(d); gsl_vector_free(e); return p;
}
