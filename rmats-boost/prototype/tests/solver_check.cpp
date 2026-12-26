// Compares the scalar minimiser with the reference L-BFGS-B on random conditional-psi subproblems:
// same number of objective evaluations (same path) and same minimiser?
#include "../src/stats.hpp"
using namespace stat_model;
static int NE;
template <class FG> double ref(double& x, double lo, double hi, FG fg, bool& odd) {
    int n = 1, m = 10, nbd = 2, iwa[3], isave[44], iprint = -1, maxls = 20; long ls[4]; double f = 0, g[2] = {0, 0}, fa = FACTR, pg = PGTOL, ds[29], wa[1300]; char task[61], cs[61]; memset(task, ' ', 60); memcpy(task, "START", 5); memset(cs, ' ', 60);
    for (;;) { setulb_(&n, &m, &x, &lo, &hi, &nbd, &f, g, &fa, &pg, wa, iwa, task, &iprint, cs, ls, isave, ds, &maxls); if (!strncmp(task, "FG", 2)) f = fg(x, g[0]); else if (strncmp(task, "NEW_X", 5)) break; }
    odd = strncmp(task, "CONV", 4) != 0; double q; return fg(x, q);
}
int main(int c, char** v) {
    uint64_t s = c > 1 ? atoi(v[1]) : 1; auto U = [&] { s += 0x9E3779B97F4A7C15ull; return ([](uint64_t z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); })(s) * (1.0 / 18446744073709551616.0); };
    long N = c > 2 ? atol(v[2]) : 200000, diffn = 0, big = 0, odd = 0; double worst = 0;
    for (long i = 0; i < N; i++) {
        double I = floor(exp(U() * 7) - 1), S = floor(exp(U() * 7) - 1); if (U() < .15) I = 0; if (U() < .15) S = 0; if (I + S == 0) I = 1; double li = 100 + floor(U() * 200), l2 = 100, beta = .01 + U() * .98, var = U() < .5 ? .01 : .01 + U() * 2, lb = logit(beta);
        auto fg = [&](double x, double& g) { NE++; double q = 1 - x, den = li * x + l2 * q, np = li * x / den, nq = 1 - np, lx = log(x / q), dp = li * l2 / (den * den); g = 1 / x + S / nq * dp + (lx - lb) / (var * x * q) - (1 / q + I / np * dp); return sq(lx - lb) / (2 * var) - (I * log(np) + S * log(nq) - log(x) - log(q)); };
        double x0 = U() < .5 ? I / (I + li * S / l2) : .01 + .98 * U(), a = x0, b = x0; bool o; NE = -1; double fa = ref(a, .01, .99, fg, o); int na = NE; NE = 0; double fb = minimise(b, .01, .99, fg); int nb = NE; odd += o;
        if (na != nb) { diffn++; if (diffn <= 12) printf("evals %d vs %d  x0 %.4g ref %.12g new %.12g df %.3g I %g S %g li %g beta %.3g var %.3g abnormal %d\n", na, nb, x0, a, b, fb - fa, I, S, li, beta, var, o); }
        double d = fabs(a - b); worst = std::max(worst, d); big += d > 1e-9;
    }
    printf("n %ld different_path %ld |dx|>1e-9 %ld worst_dx %.3g reference_abnormal %ld\n", N, diffn, big, worst, odd);
}
