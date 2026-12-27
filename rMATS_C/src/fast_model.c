/**
 * Faster implementation of the unpaired rMATS model.  See fast_model.h.
 *
 * Most of the time in myfunc.c is spent in minimisations over one bounded
 * variable.  With one variable, the limited-memory BFGS matrix of L-BFGS-B is
 * just the last observed curvature, so its Cauchy point, subspace step and line
 * search reduce to a few scalar operations.  minimize_1d() performs those
 * directly.  The Fortran routine is still used for the only two-variable problem
 * and for the searches where its result is not that of the scalar operations
 * (see minimize_1d).
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_statistics_double.h>
#include "../include/type.h"
#include "../include/util.h"
#include "../include/fast_model.h"
#include "../include/global.h"


// These match the arguments given to l_bfgs_b_wrapper in myfunc.c
#define FACTR 1.0e7
#define PGTOL 1.0e-5
#define MAX_EVALUATIONS 15000
#define MAX_LINE_SEARCH_STEPS 20
#define MAX_ITERATIONS 100
#define ITERATION_CUTOFF 0.01
#define MIN_VARIANCE 0.01
#define PSI_LOWER 0.01
#define PSI_UPPER 0.99
#define TIED_LOWER 0.001
#define TIED_UPPER 0.999

// The correlation of the prior is 0.9 (rho in main.c)
#define PRIOR_RHO 0.9
#define PRIOR_SCALE (PRIOR_RHO * PRIOR_RHO / (1 - PRIOR_RHO * PRIOR_RHO))
#define SQRT_2_PI 2.50662827463100050242

#define L_BFGS_B_MAX_N 2
#define L_BFGS_B_M 10
#define L_BFGS_B_WA_SIZE (2 * L_BFGS_B_M * L_BFGS_B_MAX_N + 5 * L_BFGS_B_MAX_N \
                          + 11 * L_BFGS_B_M * L_BFGS_B_M + 8 * L_BFGS_B_M)

#define ALWAYS_INLINE static inline __attribute__((always_inline))


// Returns the function value at x and stores the derivatives in der.
// Both arrays have one element for each variable.
typedef double (*objective_function)(const double x[], double der[], const void *context);


// The replicates of one sample group
typedef struct {
    int n;
    const double *inc;
    const double *skp;
    double *psi;
    double *logit_psi;
    // Parts of the marginal likelihood that do not depend on beta
    double *marginal_const;
    double *der2_const;
    double *der2_slope;
    double *der3;
    double var;
} sample_group;


typedef struct {
    sample_group groups[2];
    double inclu_len;
    double skip_len;
    double cutoff;
} event_model;


ALWAYS_INLINE double square(double x) {
    return x * x;
}


// fmin and fmax are library calls unless compiled with -ffast-math
ALWAYS_INLINE double min2(double a, double b) {
    return a < b ? a : b;
}


ALWAYS_INLINE double max2(double a, double b) {
    return a > b ? a : b;
}


ALWAYS_INLINE double max3(double a, double b, double c) {
    return max2(max2(a, b), c);
}


ALWAYS_INLINE double clipped_logit(double x) {
    if (x < 0.01) {
        x = 0.01;
    } else if (x > 0.99) {
        x = 0.99;
    }
    return log(x / (1 - x));
}


/*
 * The line search of More' and Thuente as used by L-BFGS-B
 * (dcsrch and dcstep in lbfgsb.f, with a minimum step of 0).
 */
#define LINE_SEARCH_FTOL 1.0e-3
#define LINE_SEARCH_GTOL 0.9
#define LINE_SEARCH_XTOL 0.1

typedef struct {
    double step;
    double f;
    double der;
} search_point;


typedef struct {
    int bracketed;
    int stage;
    double f_init;
    double der_init;
    double der_test;
    double width;
    double prev_width;
    search_point best;
    search_point other;
    double step_min;
    double step_max;
    double step_limit;
} line_search;


static void line_search_init(line_search *search, double f, double der,
                             double step, double step_limit) {
    search->bracketed = 0;
    search->stage = 1;
    search->f_init = f;
    search->der_init = der;
    search->der_test = LINE_SEARCH_FTOL * der;
    search->width = step_limit;
    search->prev_width = 2 * step_limit;
    search->best.step = 0;
    search->best.f = f;
    search->best.der = der;
    search->other = search->best;
    search->step_min = 0;
    search->step_max = step + 4 * step;
    search->step_limit = step_limit;
}


// dcstep: update the interval that contains the minimum and choose the next step
static double line_search_next_step(search_point *best, search_point *other,
                                    const search_point *cur, int *bracketed,
                                    double step_min, double step_max) {
    double theta, s, gamma, p, q, r, cubic, quadratic, next;
    const double step = cur->step;
    const double sign = cur->der * (best->der / fabs(best->der));

    if (cur->f > best->f) {
        // Higher function value: the minimum is bracketed
        theta = 3 * (best->f - cur->f) / (step - best->step) + best->der + cur->der;
        s = max3(fabs(theta), fabs(best->der), fabs(cur->der));
        gamma = s * sqrt(square(theta / s) - (best->der / s) * (cur->der / s));
        if (step < best->step) {
            gamma = -gamma;
        }
        p = (gamma - best->der) + theta;
        q = ((gamma - best->der) + gamma) + cur->der;
        r = p / q;
        cubic = best->step + r * (step - best->step);
        quadratic = best->step
            + ((best->der / ((best->f - cur->f) / (step - best->step) + best->der)) / 2)
            * (step - best->step);
        if (fabs(cubic - best->step) < fabs(quadratic - best->step)) {
            next = cubic;
        } else {
            next = cubic + (quadratic - cubic) / 2;
        }
        *bracketed = 1;
    } else if (sign < 0) {
        // Lower function value and derivatives of opposite sign: bracketed
        theta = 3 * (best->f - cur->f) / (step - best->step) + best->der + cur->der;
        s = max3(fabs(theta), fabs(best->der), fabs(cur->der));
        gamma = s * sqrt(square(theta / s) - (best->der / s) * (cur->der / s));
        if (step > best->step) {
            gamma = -gamma;
        }
        p = (gamma - cur->der) + theta;
        q = ((gamma - cur->der) + gamma) + best->der;
        r = p / q;
        cubic = step + r * (best->step - step);
        quadratic = step + (cur->der / (cur->der - best->der)) * (best->step - step);
        if (fabs(cubic - step) > fabs(quadratic - step)) {
            next = cubic;
        } else {
            next = quadratic;
        }
        *bracketed = 1;
    } else if (fabs(cur->der) < fabs(best->der)) {
        // Lower function value, same sign, and the derivative shrinks
        theta = 3 * (best->f - cur->f) / (step - best->step) + best->der + cur->der;
        s = max3(fabs(theta), fabs(best->der), fabs(cur->der));
        gamma = s * sqrt(max2(0, square(theta / s) - (best->der / s) * (cur->der / s)));
        if (step > best->step) {
            gamma = -gamma;
        }
        p = (gamma - cur->der) + theta;
        q = (gamma + (best->der - cur->der)) + gamma;
        r = p / q;
        if (r < 0 && gamma != 0) {
            cubic = step + r * (best->step - step);
        } else if (step > best->step) {
            cubic = step_max;
        } else {
            cubic = step_min;
        }
        quadratic = step + (cur->der / (cur->der - best->der)) * (best->step - step);
        if (*bracketed) {
            next = fabs(cubic - step) < fabs(quadratic - step) ? cubic : quadratic;
            if (step > best->step) {
                next = min2(step + 0.66 * (other->step - step), next);
            } else {
                next = max2(step + 0.66 * (other->step - step), next);
            }
        } else {
            next = fabs(cubic - step) > fabs(quadratic - step) ? cubic : quadratic;
            next = max2(step_min, min2(step_max, next));
        }
    } else if (*bracketed) {
        // Lower function value, same sign, and the derivative does not shrink
        theta = 3 * (cur->f - other->f) / (other->step - step) + other->der + cur->der;
        s = max3(fabs(theta), fabs(other->der), fabs(cur->der));
        gamma = s * sqrt(square(theta / s) - (other->der / s) * (cur->der / s));
        if (step > other->step) {
            gamma = -gamma;
        }
        p = (gamma - cur->der) + theta;
        q = ((gamma - cur->der) + gamma) + other->der;
        r = p / q;
        next = step + r * (other->step - step);
    } else {
        next = step > best->step ? step_max : step_min;
    }

    if (cur->f > best->f) {
        *other = *cur;
    } else {
        if (sign < 0) {
            *other = *best;
        }
        *best = *cur;
    }

    return next;
}


// dcsrch: returns 1 if *step is accepted. Otherwise *step is the next one to try.
static int line_search_update(line_search *search, double f, double der, double *step) {
    const double der_test = search->der_test;
    const double f_test = search->f_init + *step * der_test;
    search_point cur = {*step, f, der};

    if (search->stage == 1 && f <= f_test && der >= 0) {
        search->stage = 2;
    }

    if (search->bracketed
        && (*step <= search->step_min || *step >= search->step_max
            || search->step_max - search->step_min
               <= LINE_SEARCH_XTOL * search->step_max)) {
        return 1;
    }
    if (*step == search->step_limit && f <= f_test && der <= der_test) {
        return 1;
    }
    if (*step == 0 && (f > f_test || der >= der_test)) {
        return 1;
    }
    if (f <= f_test && fabs(der) <= LINE_SEARCH_GTOL * -search->der_init) {
        return 1;
    }

    if (search->stage == 1 && f <= search->best.f && f > f_test) {
        // Use a modified function until there is a sufficient decrease
        cur.f -= cur.step * der_test;
        cur.der -= der_test;
        search->best.f -= search->best.step * der_test;
        search->best.der -= der_test;
        search->other.f -= search->other.step * der_test;
        search->other.der -= der_test;
        *step = line_search_next_step(&search->best, &search->other, &cur,
                                      &search->bracketed, search->step_min,
                                      search->step_max);
        search->best.f += search->best.step * der_test;
        search->best.der += der_test;
        search->other.f += search->other.step * der_test;
        search->other.der += der_test;
    } else {
        *step = line_search_next_step(&search->best, &search->other, &cur,
                                      &search->bracketed, search->step_min,
                                      search->step_max);
    }

    if (search->bracketed) {
        const double width = fabs(search->other.step - search->best.step);
        if (width >= 0.66 * search->prev_width) {
            *step = search->best.step + 0.5 * (search->other.step - search->best.step);
        }
        search->prev_width = search->width;
        search->width = width;
        search->step_min = min2(search->best.step, search->other.step);
        search->step_max = max2(search->best.step, search->other.step);
    } else {
        search->step_min = *step + 1.1 * (*step - search->best.step);
        search->step_max = *step + 4 * (*step - search->best.step);
    }

    *step = min2(max2(*step, 0), search->step_limit);
    if (search->bracketed
        && (*step <= search->step_min || *step >= search->step_max
            || search->step_max - search->step_min
               <= LINE_SEARCH_XTOL * search->step_max)) {
        *step = search->best.step;
    }
    return 0;
}


// Minimise with the Fortran routine as l_bfgs_b_wrapper does, but with zeroed
// work arrays so that the result does not depend on earlier memory contents.
static double minimize_l_bfgs_b(integer n, double x[], double lower, double upper,
                                objective_function objective, const void *context) {
    integer m = L_BFGS_B_M, iprint = -1, max_line_search = MAX_LINE_SEARCH_STEPS;
    integer nbd[L_BFGS_B_MAX_N] = {2, 2};
    integer iwa[3 * L_BFGS_B_MAX_N] = {0}, isave[44] = {0};
    logical lsave[4] = {0};
    doublereal lowers[L_BFGS_B_MAX_N] = {lower, lower};
    doublereal uppers[L_BFGS_B_MAX_N] = {upper, upper};
    doublereal f = 0, der[L_BFGS_B_MAX_N] = {0}, factr = FACTR, pgtol = PGTOL;
    doublereal dsave[29] = {0}, wa[L_BFGS_B_WA_SIZE] = {0};
    char task[SIXTY], csave[SIXTY];
    int evaluations = 0;

    memset(task, ' ', sizeof(task));
    memset(csave, ' ', sizeof(csave));
    memcpy(task, "START", 5);
    while (evaluations < MAX_EVALUATIONS) {
        setulb_(&n, &m, x, lowers, uppers, nbd, &f, der, &factr, &pgtol, wa,
                iwa, task, &iprint, csave, lsave, isave, dsave, &max_line_search);
        if (strncmp(task, "FG", 2) == 0) {
            f = objective(x, der, context);
            ++evaluations;
        } else if (strncmp(task, "NEW_X", 5) != 0) {
            break;
        }
    }
    return f;
}


ALWAYS_INLINE double projected_gradient(double x, double der, double lower, double upper) {
    if (der < 0) {
        return fabs(max2(x - upper, der));
    }
    return fabs(min2(x - lower, der));
}


/**
 * @brief minimise a function of one variable within [lower, upper].
 *
 * Follows the iterations of L-BFGS-B. Inlined into each caller so that the
 * objective function is inlined too.
 *
 * There is one exception. If a step ends at a bound after the first curvature
 * update, then no variable is free and the Fortran routine does not update one
 * of its matrices (formk is skipped in lbfgsb.f). Its next steps then use
 * outdated or unset values, and usually differ from the scalar operations. Those
 * searches are repeated with the Fortran routine to stay close to v4.4.0.
 *
 * @return the function value at the final *x_ptr
 */
ALWAYS_INLINE double minimize_1d(double *x_ptr, double lower, double upper,
                                 objective_function objective, const void *context) {
    double x = min2(max2(*x_ptr, lower), upper);
    double der, curvature = 1;
    double f = objective(&x, &der, context);
    int has_curvature = 0, iteration = 0, evaluations = 1;

    while (iteration > 0 || projected_gradient(x, der, lower, upper) > PGTOL) {
        const double start_x = x, start_f = f, start_der = der;
        // Newton step with the current curvature, cut off at the bounds
        const double bound = der > 0 ? lower : upper;
        const double newton_step = 1 / curvature;
        const double target = newton_step < (x - bound) / der ? x - newton_step * der : bound;
        const double direction = target - x;
        const double start_slope = der * direction;
        double step = 1;
        int found = 0;

        if (has_curvature && target == bound) {
            return minimize_l_bfgs_b(1, x_ptr, lower, upper, objective, context);
        }

        if (start_slope < 0) {
            double step_limit = 1;
            line_search search;
            int i;
            if (iteration > 0) {
                step_limit = min2(1.0e10, ((direction < 0 ? lower : upper) - x) / direction);
            }
            line_search_init(&search, f, start_slope, step, step_limit);
            for (i = 0; i < MAX_LINE_SEARCH_STEPS && !found; ++i) {
                x = step == 1 ? target : step * direction + start_x;
                f = objective(&x, &der, context);
                ++evaluations;
                found = line_search_update(&search, f, der * direction, &step);
            }
        }

        if (!found) {
            // Return to the start of this iteration. Retry once without curvature.
            x = start_x, f = start_f, der = start_der;
            if (!has_curvature) {
                break;
            }
            has_curvature = 0, curvature = 1;
            continue;
        }

        ++iteration;
        if (projected_gradient(x, der, lower, upper) <= PGTOL
            || start_f - f <= FACTR * DBL_EPSILON * max3(fabs(start_f), fabs(f), 1)
            || evaluations >= MAX_EVALUATIONS) {
            break;
        }

        const double der_change = der - start_der;
        const double slope_change = (der * direction - start_slope) * step;
        if (slope_change > DBL_EPSILON * -start_slope * step) {
            curvature = square(der_change) / slope_change;
            has_curvature = 1;
        }
    }

    *x_ptr = x;
    return f;
}


/*
 * Objective functions
 */

// The negative log likelihood of the inclusion level of one replicate
typedef struct {
    double inc;
    double skp;
    double inclu_len;
    double skip_len;
    double logit_beta;
    double var;
} replicate_context;


// The operations are in the same order as in myfunc_individual, because in rare
// cases a different rounding leads to a visibly different result.
ALWAYS_INLINE double replicate_objective(const double x[], double der[], const void *context) {
    const replicate_context *c = (const replicate_context*)context;
    const double psi = x[0];
    const double one_psi = 1 - psi;
    const double len = c->inclu_len * psi + c->skip_len * one_psi;
    const double inc_ratio = c->inclu_len * psi / len;
    const double skp_ratio = 1 - inc_ratio;
    const double inc_ratio_der = c->inclu_len * c->skip_len / (len * len);
    const double diff = log(psi / one_psi) - c->logit_beta;

    der[0] = 1 / psi + c->skp / skp_ratio * inc_ratio_der + diff / (c->var * psi * one_psi)
        - (1 / one_psi + c->inc / inc_ratio * inc_ratio_der);
    return square(diff) / (2 * c->var)
        - (c->inc * log(inc_ratio) + c->skp * log(skp_ratio) - log(psi) - log(one_psi));
}


// The squared distance of the replicates from the group mean x
ALWAYS_INLINE double distance_from_mean(const sample_group *group, double x, double *der) {
    const double logit_x = clipped_logit(x);
    double sum = 0, sum_diff = 0;
    int i;
    for (i = 0; i < group->n; ++i) {
        const double diff = group->logit_psi[i] - logit_x;
        sum += square(diff);
        sum_diff += diff;
    }
    *der = sum_diff / ((x * x - x) * group->var);
    return sum / (2 * group->var);
}


// The bivariate normal prior on the two group means
static double prior(const double x[2], double der[2]) {
    const double z0 = gsl_cdf_ugaussian_Pinv(x[0]);
    const double z1 = gsl_cdf_ugaussian_Pinv(x[1]);
    const double scale = 0.1 * PRIOR_SCALE * SQRT_2_PI;
    der[0] = scale * (z0 - PRIOR_RHO * z1) * exp(z0 * z0 / 2);
    der[1] = scale * (z1 - PRIOR_RHO * z0) * exp(z1 * z1 / 2);
    return 0.05 * PRIOR_SCALE * (z0 * z0 + z1 * z1 - 2 * PRIOR_RHO * z0 * z1);
}


static double means_objective(const double x[], double der[], const void *context) {
    const event_model *model = (const event_model*)context;
    double der0, der1, f;
    f = prior(x, der);
    f += distance_from_mean(&model->groups[0], x[0], &der0);
    f += distance_from_mean(&model->groups[1], x[1], &der1);
    der[0] += der0;
    der[1] += der1;
    return f;
}


// The marginal likelihood (Laplace approximation) of the group mean beta
ALWAYS_INLINE double marginal_objective(const double x[], double der[], const void *context) {
    const sample_group *group = (const sample_group*)context;
    const double beta = x[0];
    const double logit_beta = clipped_logit(beta);
    const double inv_2_var = 1 / (2 * group->var);
    const double inv_scale = 1 / (beta * (1 - beta) * group->var);
    double sum = 0, sum_der = 0;
    int i;
    for (i = 0; i < group->n; ++i) {
        const double diff = group->logit_psi[i] - logit_beta;
        const double der2 = group->der2_const[i] + group->der2_slope[i] * logit_beta;
        sum += 0.5 * log(fabs(der2) + 0.00001) + square(diff) * inv_2_var
            + group->marginal_const[i];
        sum_der += 0.5 * group->der3[i] / der2 - diff;
    }
    der[0] = sum_der * inv_scale;
    return sum;
}


// Both group means are tied: they differ by exactly the cutoff
typedef struct {
    const event_model *model;
    int first_is_higher;
} tied_context;


ALWAYS_INLINE void tied_means(const event_model *model, int first_is_higher,
                              double x, double means[2]) {
    means[0] = first_is_higher ? x + model->cutoff : x;
    means[1] = first_is_higher ? x : x + model->cutoff;
}


ALWAYS_INLINE double tied_means_objective(const double x[], double der[], const void *context) {
    const tied_context *c = (const tied_context*)context;
    double means[2], ders[2], f;
    tied_means(c->model, c->first_is_higher, x[0], means);
    f = means_objective(means, ders, c->model);
    der[0] = ders[0] + ders[1];
    return f;
}


ALWAYS_INLINE double tied_marginal_objective(const double x[], double der[], const void *context) {
    const tied_context *c = (const tied_context*)context;
    double means[2], der0, der1, f;
    tied_means(c->model, c->first_is_higher, x[0], means);
    f = marginal_objective(&means[0], &der0, &c->model->groups[0]);
    f += marginal_objective(&means[1], &der1, &c->model->groups[1]);
    der[0] = der0 + der1;
    return f;
}


/*
 * Steps of the alternating scheme
 */

static double group_mean(const sample_group *group) {
    return gsl_stats_mean(group->psi, 1, group->n);
}


// Set the inclusion levels and the variance from the counts
static void group_init(const event_model *model, sample_group *group) {
    const int n = group->n;
    double var;
    int i;
    for (i = 0; i < n; ++i) {
        const double inc = group->inc[i], skp = group->skp[i];
        if (inc + skp == 0) {
            group->psi[i] = 0.5;
        } else {
            group->psi[i] = inc / (inc + model->inclu_len * skp / model->skip_len);
        }
    }
    if (n == 1) {
        group->var = MIN_VARIANCE;
        return;
    }
    var = 10 * gsl_stats_variance(group->psi, 1, n) * (n - 1) / n;
    group->var = var <= MIN_VARIANCE ? MIN_VARIANCE : var;
}


static void group_update_logits(sample_group *group) {
    int i;
    for (i = 0; i < group->n; ++i) {
        group->logit_psi[i] = clipped_logit(group->psi[i]);
    }
}


// Compute what marginal_objective needs from the current inclusion levels
static void group_update_marginal(const event_model *model, sample_group *group) {
    const double inclu_len = model->inclu_len, skip_len = model->skip_len;
    int i;
    group_update_logits(group);
    for (i = 0; i < group->n; ++i) {
        const double x = group->psi[i], one_x = 1 - x;
        const double inc = group->inc[i], skp = group->skp[i];
        const double x_2 = square(x), one_x_2 = square(one_x);
        const double len = inclu_len * x + skip_len * one_x, len_2 = square(len);
        const double inc_ratio = inclu_len * x / len;
        const double inv = 1 / (x_2 * one_x_2);
        const double slope = (2 * x - 1) / group->var * inv;

        group->der2_slope[i] = slope;
        group->der2_const[i] = -slope * group->logit_psi[i] - (1 / group->var + 1) * inv
            - inc * skip_len * (2 * inclu_len * x + skip_len) / (x_2 * len_2)
            - skp * inclu_len * (inclu_len + 2 * skip_len * one_x) / (one_x_2 * len_2);
        group->der3[i] = (2 * x - 1) * inv;
        group->marginal_const[i] = log(x) + log(one_x)
            - (inc * log(inc_ratio) + skp * log(1 - inc_ratio));
    }
}


// Minimise over the inclusion level of each replicate given the group mean
static double update_replicates(const event_model *model, sample_group *group, double beta) {
    replicate_context context;
    double sum = 0;
    int i;
    context.inclu_len = model->inclu_len;
    context.skip_len = model->skip_len;
    context.logit_beta = clipped_logit(beta);
    context.var = group->var;
    for (i = 0; i < group->n; ++i) {
        context.inc = group->inc[i];
        context.skp = group->skp[i];
        sum += minimize_1d(&group->psi[i], PSI_LOWER, PSI_UPPER,
                           replicate_objective, &context);
    }
    return sum;
}


static void update_free_means(event_model *model, double means[2]) {
    group_update_logits(&model->groups[0]);
    group_update_logits(&model->groups[1]);
    means[0] = group_mean(&model->groups[0]);
    means[1] = group_mean(&model->groups[1]);
    minimize_l_bfgs_b(2, means, PSI_LOWER, PSI_UPPER, means_objective, model);
}


static void update_free_marginals(event_model *model, double means[2]) {
    int i;
    for (i = 0; i < 2; ++i) {
        group_update_marginal(model, &model->groups[i]);
        minimize_1d(&means[i], PSI_LOWER, PSI_UPPER, marginal_objective, &model->groups[i]);
    }
}


static void set_tied_means(const tied_context *context, double x, double means[2]) {
    x = max2(min2(x, 1 - context->model->cutoff), 0);
    tied_means(context->model, context->first_is_higher, x, means);
}


static void update_tied_means(event_model *model, double means[2]) {
    const double mean_0 = group_mean(&model->groups[0]);
    const double mean_1 = group_mean(&model->groups[1]);
    const tied_context context = {model, mean_0 > mean_1};
    double x = context.first_is_higher ? mean_1 : mean_0;

    group_update_logits(&model->groups[0]);
    group_update_logits(&model->groups[1]);
    minimize_1d(&x, TIED_LOWER, TIED_UPPER - model->cutoff, tied_means_objective, &context);
    set_tied_means(&context, x, means);
}


static void update_tied_marginals(event_model *model, double means[2]) {
    const tied_context context = {
        model, group_mean(&model->groups[0]) > group_mean(&model->groups[1])};
    double x = context.first_is_higher ? means[1] : means[0];

    group_update_marginal(model, &model->groups[0]);
    group_update_marginal(model, &model->groups[1]);
    minimize_1d(&x, TIED_LOWER, TIED_UPPER - model->cutoff, tied_marginal_objective, &context);
    set_tied_means(&context, x, means);
}


// Alternate between the group means and the replicates.
// Returns 0 if the sum did not converge.
static int alternate(event_model *model, void (*update_means)(event_model*, double[2]),
                     double means[2], double *sum) {
    double prev_sum = 0, change = 1;
    int count = 0;
    while (change > ITERATION_CUTOFF && count <= MAX_ITERATIONS) {
        ++count;
        update_means(model, means);
        *sum = update_replicates(model, &model->groups[0], means[0])
            + update_replicates(model, &model->groups[1], means[1]);
        if (count > 1) {
            change = fabs(prev_sum - *sum);
        }
        prev_sum = *sum;
    }
    return count <= MAX_ITERATIONS;
}


// Corresponds to MLE_marginal_iteration and MLE_marginal_iteration_constrain
static double fit(event_model *model, int is_tied, double means[2]) {
    double sum = 0;
    int converged;
    group_init(model, &model->groups[0]);
    group_init(model, &model->groups[1]);
    converged = alternate(model, is_tied ? update_tied_means : update_free_means,
                          means, &sum)
        && alternate(model, is_tied ? update_tied_marginals : update_free_marginals,
                     means, &sum);
    if (!converged) {
        means[0] = 0, means[1] = 0;
    }
    return sum;
}


double fast_likelihood_test(const double *inc1, const double *skp1, int n1,
                            const double *inc2, const double *skp2, int n2,
                            int inclu_len, int skip_len, double cutoff) {
    enum {ARRAYS_PER_GROUP = 6, STACK_REPLICATES = 64};
    double stack_buffer[ARRAYS_PER_GROUP * STACK_REPLICATES];
    double *buffer = stack_buffer, *next;
    double means[2] = {0, 0}, free_sum, tied_sum, p_value = 1;
    event_model model;
    int i;

    if (n1 + n2 > STACK_REPLICATES) {
        buffer = (double*)malloc(sizeof(double) * ARRAYS_PER_GROUP * ((size_t)n1 + n2));
        if (buffer == NULL) {
            fprintf(stderr, "Failed to allocate memory for %d replicates\n", n1 + n2);
            exit(EXIT_FAILURE);
        }
    }
    next = buffer;

    model.inclu_len = inclu_len, model.skip_len = skip_len;
    model.cutoff = cutoff;
    for (i = 0; i < 2; ++i) {
        sample_group *group = &model.groups[i];
        group->n = i == 0 ? n1 : n2;
        group->inc = i == 0 ? inc1 : inc2;
        group->skp = i == 0 ? skp1 : skp2;
        group->psi = next, next += group->n;
        group->logit_psi = next, next += group->n;
        group->marginal_const = next, next += group->n;
        group->der2_const = next, next += group->n;
        group->der2_slope = next, next += group->n;
        group->der3 = next, next += group->n;
    }

    free_sum = fit(&model, 0, means);
    if (fabs(means[0] - means[1]) > cutoff) {
        tied_sum = fit(&model, 1, means);
        p_value = gsl_cdf_chisq_Q(2 * fabs(tied_sum - free_sum), 1);
    }

    if (buffer != stack_buffer) {
        free(buffer);
    }
    return p_value;
}
