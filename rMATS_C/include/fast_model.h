#ifndef TRANS_FAST_MODEL
#define TRANS_FAST_MODEL


/**
 * @brief unpaired likelihood-ratio test for one event.
 *
 * This is the same statistical model as likelihood_test() in myfunc.c, with the
 * same alternating scheme, starting points, bounds and stopping rules.  The
 * one-variable minimisations are done by a small dedicated solver instead of the
 * general L-BFGS-B routine, so late digits of the p-value can differ.
 *
 * Unlike likelihood_test() it does not read uninitialised memory: the result
 * depends only on the arguments.
 *
 * @param inc1 inclusion counts of group 1 (n1 values)
 * @param skp1 skipping counts of group 1 (n1 values)
 * @param inc2 inclusion counts of group 2 (n2 values)
 * @param skp2 skipping counts of group 2 (n2 values)
 * @param inclu_len effective length of the inclusion form
 * @param skip_len effective length of the skipping form
 * @param cutoff the splicing difference tested for
 *
 * @return the p-value
 */
double fast_likelihood_test(const double *inc1, const double *skp1, int n1,
                            const double *inc2, const double *skp2, int n2,
                            int inclu_len, int skip_len, double cutoff);


#endif
