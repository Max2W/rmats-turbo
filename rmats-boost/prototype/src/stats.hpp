// Unpaired rMATS likelihood-ratio test. Same likelihood, alternating scheme, L-BFGS-B
// iteration rules, line search and stopping constants as rMATS_C.
// For a single bounded variable every limited-memory BFGS matrix equals the last
// curvature y/s, so the L-BFGS-B Cauchy step + subspace step + line search reduce to a few scalars.
#pragma once
#include "common.hpp"
#include <gsl/gsl_cdf.h>
extern "C" {
void setulb_(int* n, int* m, double* x, double* l, double* u, int* nbd, double* f, double* g, double* factr, double* pgtol, double* wa, int* iwa, char* task, int* iprint, char* csave, long* lsave, int* isave, double* dsave, int* maxls);
double rmats_likelihood_test(const double* i1, const double* s1, int n1, const double* i2, const double* s2, int n2, int li, int ls, double cutoff);
}
namespace stat_model {
static const double FACTR = 1e7, PGTOL = 1e-5, EPS = 2.220446049250313e-16, RHO = 0.9;
static inline double sq(double x) { return x * x; }
static inline double logit(double p) { p = p < .01 ? .01 : p > .99 ? .99 : p; return log(p / (1 - p)); }

// More'-Thuente line search state (Minpack-2 dcsrch/dcstep, stpmin = 0)
struct LineSearch {
    bool brackt = false; int stage = 1; double finit, ginit, gtest, width, width1, stx = 0, fx, gx, sty = 0, fy, gy, stmin = 0, stmax, smax;
    LineSearch(double f, double g, double stp, double stpmax) : finit(f), ginit(g), gtest(1e-3 * g), width(stpmax), width1(2 * stpmax), fx(f), gx(g), fy(f), gy(g), stmax(stp + 4 * stp), smax(stpmax) {}
    static void step(double& stx, double& fx, double& dx, double& sty, double& fy, double& dy, double& stp, double fp, double dp, bool& brackt, double lo, double hi) {
        double sgnd = dp * (dx / fabs(dx)), stpf;
        auto cub = [&](double f0, double d0, double x0, double& th, double& s) { th = 3 * (f0 - fp) / (stp - x0) + d0 + dp; s = std::max({fabs(th), fabs(d0), fabs(dp)}); };
        double th, s, gam, p, q, r, c, k;
        if (fp > fx) {
            cub(fx, dx, stx, th, s); gam = s * sqrt(sq(th / s) - (dx / s) * (dp / s)); if (stp < stx) gam = -gam;
            p = (gam - dx) + th; q = ((gam - dx) + gam) + dp; r = p / q; c = stx + r * (stp - stx); k = stx + ((dx / ((fx - fp) / (stp - stx) + dx)) / 2) * (stp - stx);
            stpf = fabs(c - stx) < fabs(k - stx) ? c : c + (k - c) / 2; brackt = true;
        } else if (sgnd < 0) {
            cub(fx, dx, stx, th, s); gam = s * sqrt(sq(th / s) - (dx / s) * (dp / s)); if (stp > stx) gam = -gam;
            p = (gam - dp) + th; q = ((gam - dp) + gam) + dx; r = p / q; c = stp + r * (stx - stp); k = stp + (dp / (dp - dx)) * (stx - stp);
            stpf = fabs(c - stp) > fabs(k - stp) ? c : k; brackt = true;
        } else if (fabs(dp) < fabs(dx)) {
            cub(fx, dx, stx, th, s); gam = s * sqrt(std::max(0.0, sq(th / s) - (dx / s) * (dp / s))); if (stp > stx) gam = -gam;
            p = (gam - dp) + th; q = (gam + (dx - dp)) + gam; r = p / q; c = r < 0 && gam != 0 ? stp + r * (stx - stp) : stp > stx ? hi : lo; k = stp + (dp / (dp - dx)) * (stx - stp);
            if (brackt) { stpf = fabs(c - stp) < fabs(k - stp) ? c : k; stpf = stp > stx ? std::min(stp + .66 * (sty - stp), stpf) : std::max(stp + .66 * (sty - stp), stpf); }
            else { stpf = fabs(c - stp) > fabs(k - stp) ? c : k; stpf = std::max(lo, std::min(hi, stpf)); }
        } else if (brackt) {
            th = 3 * (fp - fy) / (sty - stp) + dy + dp; s = std::max({fabs(th), fabs(dy), fabs(dp)}); gam = s * sqrt(sq(th / s) - (dy / s) * (dp / s)); if (stp > sty) gam = -gam;
            p = (gam - dp) + th; q = ((gam - dp) + gam) + dy; r = p / q; stpf = stp + r * (sty - stp);
        } else stpf = stp > stx ? hi : lo;
        if (fp > fx) { sty = stp; fy = fp; dy = dp; } else { if (sgnd < 0) { sty = stx; fy = fx; dy = dx; } stx = stp; fx = fp; dx = dp; }
        stp = stpf;
    }
    bool done(double f, double g, double& stp) {   // true: accept stp; false: stp holds the next trial
        double ftest = finit + stp * gtest; if (stage == 1 && f <= ftest && g >= 0) stage = 2;
        if ((brackt && (stp <= stmin || stp >= stmax)) || (brackt && stmax - stmin <= .1 * stmax) || (stp == smax && f <= ftest && g <= gtest) || (stp == 0 && (f > ftest || g >= gtest)) || (f <= ftest && fabs(g) <= .9 * -ginit)) return true;
        if (stage == 1 && f <= fx && f > ftest) {
            double fm = f - stp * gtest, fxm = fx - stx * gtest, fym = fy - sty * gtest, gm = g - gtest, gxm = gx - gtest, gym = gy - gtest;
            step(stx, fxm, gxm, sty, fym, gym, stp, fm, gm, brackt, stmin, stmax); fx = fxm + stx * gtest; fy = fym + sty * gtest; gx = gxm + gtest; gy = gym + gtest;
        } else step(stx, fx, gx, sty, fy, gy, stp, f, g, brackt, stmin, stmax);
        if (brackt) { if (fabs(sty - stx) >= .66 * width1) stp = stx + .5 * (sty - stx); width1 = width; width = fabs(sty - stx); stmin = std::min(stx, sty); stmax = std::max(stx, sty); }
        else { stmin = stp + 1.1 * (stp - stx); stmax = stp + 4 * (stp - stx); }
        stp = std::min(std::max(stp, 0.0), smax);
        if (brackt && (stp <= stmin || stp >= stmax || stmax - stmin <= .1 * stmax)) stp = stx;
        return false;
    }
};
// minimise fg over [l,u] from x; returns the objective at the final x
template <class FG> double minimise(double& x, double l, double u, FG fg) {
    x = std::min(std::max(x, l), u); double g, f = fg(x, g), B = 1; bool mem = false; int iter = 0;
    auto pg = [&] { return fabs(g < 0 ? std::max(x - u, g) : std::min(x - l, g)); };
    if (pg() <= PGTOL) return f;
    for (int guard = 0; guard < 15000; guard++) {
        double step1 = 1 / B, tb = g > 0 ? (x - l) / g : (u - x) / -g, z = step1 < tb ? x - step1 * g : (g > 0 ? l : u);
        double d = z - x, t = x, r = g, fold = f, gd0 = g * d, stp = 1, smax = 1; bool ok = gd0 < 0;
        if (ok) {
            if (iter) { double a2 = d < 0 ? l - x : u - x; smax = 1e10; if (d < 0 ? d * smax < a2 : d * smax > a2) smax = a2 / d; }
            LineSearch ls(f, gd0, stp, smax); int n = 0;
            for (;;) { if (++n > 20) { ok = false; break; } x = stp == 1 ? z : stp * d + t; f = fg(x, g); if (ls.done(f, g * d, stp)) break; }
        }
        if (!ok) { x = t; g = r; f = fold; if (!mem) return f; mem = false; B = 1; continue; }
        iter++; if (pg() <= PGTOL || fold - f <= FACTR * EPS * std::max({fabs(fold), fabs(f), 1.0})) return f;
        double y = g - r, dr = (g * d - gd0) * stp; if (dr > EPS * -gd0 * stp) { B = y * y / dr; mem = true; }
    }
    return f;
}
struct Group { vector<double> I, S, psi, lpsi; double var;
    void init(const int* i, const int* s, int n, int li, int ls) {
        I.assign(i, i + n); S.assign(s, s + n); psi.resize(n); lpsi.resize(n); double m = 0;
        for (int k = 0; k < n; k++) { psi[k] = I[k] + S[k] == 0 ? .5 : I[k] / (I[k] + li * S[k] / ls); m += (psi[k] - m) / (k + 1); }
        long double v = 0; for (int k = 0; k < n; k++) { double d = psi[k] - m; v += (d * d - v) / (k + 1); }   // population variance, GSL's recurrence
        var = n == 1 ? .01 : 10 * (double)(v * ((double)n / (n - 1))) * (n - 1) / n; if (!(var > .01)) var = .01;
    }
    double mean() const { long double m = 0; for (size_t k = 0; k < psi.size(); k++) m += (psi[k] - m) / (k + 1); return m; }
    void logits() { for (size_t k = 0; k < psi.size(); k++) lpsi[k] = logit(psi[k]); } };
struct Test {
    Group a, b; double li, ls, cut;
    double individuals(Group& G, double beta, double sum) {   // conditional optimum of every replicate's psi
        const double lb = logit(beta);
        for (size_t k = 0; k < G.psi.size(); k++) {
            const double I = G.I[k], S = G.S[k], v = G.var, L1 = li, L2 = ls;
            sum += minimise(G.psi[k], .01, .99, [=](double x, double& g) {
                double q = 1 - x, den = L1 * x + L2 * q, np = L1 * x / den, nq = 1 - np, lx = log(x / q), dp = L1 * L2 / (den * den);
                g = 1 / x + S / nq * dp + (lx - lb) / (v * x * q) - (1 / q + I / np * dp);
                return sq(lx - lb) / (2 * v) - (I * log(np) + S * log(nq) - log(x) - log(q)); });
        }
        return sum;
    }
    // prior term shared by both means: value and derivatives of 0.05 rho^2/(1-rho^2) (z0^2 + z1^2 - 2 rho z0 z1)
    static double prior(double x0, double x1, double& g0, double& g1) {
        const double t = RHO * RHO / (1 - RHO * RHO), z0 = gsl_cdf_ugaussian_Pinv(x0), z1 = gsl_cdf_ugaussian_Pinv(x1), k = 2.5066282746310002;
        g0 = t * .1 * (z0 - RHO * z1) * k * exp(z0 * z0 / 2); g1 = t * .1 * (z1 - RHO * z0) * k * exp(z1 * z1 / 2); return .05 * t * (z0 * z0 + z1 * z1 - 2 * RHO * z0 * z1);
    }
    static double spread(const Group& G, double x, double& g) { double lx = logit(x), s = 0, h = 0; for (double l : G.lpsi) { s += sq(l - lx); h += 2 * (l - lx) / (x * x - x); } g = h / (2 * G.var); return s / (2 * G.var); }
    double pair_fg(const double* x, double* g) const { double p0, p1, h0, h1, f = spread(a, x[0], h0) + spread(b, x[1], h1); f += prior(x[0], x[1], p0, p1); g[0] = h0 + p0; g[1] = h1 + p1; return f; }
    void minimise2(double* x) const {   // the one two-variable problem still uses the reference L-BFGS-B
        int n = 2, m = 10, nbd[2] = {2, 2}, iwa[6], isave[44], iprint = -1, maxls = 20; long lsave[4]; double l[2] = {.01, .01}, u[2] = {.99, .99}, f = 0, g[2] = {0, 0}, factr = FACTR, pgtol = PGTOL, dsave[29], wa[2 * 10 * 2 + 5 * 2 + 11 * 100 + 80];
        char task[61], cs[61]; memset(task, ' ', 60); memcpy(task, "START", 5); memset(cs, ' ', 60);
        for (int i = 0; i < 30000; i++) { setulb_(&n, &m, x, l, u, nbd, &f, g, &factr, &pgtol, wa, iwa, task, &iprint, cs, lsave, isave, dsave, &maxls); if (!strncmp(task, "FG", 2)) f = pair_fg(x, g); else if (strncmp(task, "NEW_X", 5)) break; }
    }
    double laplace(const Group& G, double beta, double& g) const {   // marginal likelihood (Laplace) of one group's mean
        const double lb = logit(beta), v = G.var; double f = 0, h = 0;
        for (size_t k = 0; k < G.psi.size(); k++) {
            const double x = G.psi[k], q = 1 - x, lx = G.lpsi[k], I = G.I[k], S = G.S[k], den = li * x + ls * q, np = li * x / den, x2 = x * x, q2 = q * q, d2 = den * den;
            double c2 = (((2 * x - 1) * (lb - lx) - 1) / v - 1) / (x2 * q2) - I * ls * (2 * li * x + ls) / (x2 * d2) - S * li * (li + 2 * ls * q) / (q2 * d2);
            f += .5 * log(fabs(c2) + .00001) - (I * log(np) + S * log(1 - np) - sq(lx - lb) / (2 * v) - log(x) - log(q));
            h += .5 * ((2 * x - 1) / (x2 * q2 * beta * (1 - beta) * v)) / c2 - (lx - lb) / (beta * (1 - beta) * v);
        }
        g = h; return f;
    }
    template <class Means> bool alternate(Means step, double& b0, double& b1, double& sum) {
        double prev = 0, diff = 1; int n = 0;
        while (diff > .01 && n <= 100) { n++; a.logits(); b.logits(); step(b0, b1); sum = individuals(b, b1, individuals(a, b0, 0)); if (n > 1) diff = fabs(prev - sum); prev = sum; }
        return n <= 100;
    }
    double fit(bool constrained, double& b0, double& b1, const int* i1, const int* s1, int n1, const int* i2, const int* s2, int n2) {
        a.init(i1, s1, n1, li, ls); b.init(i2, s2, n2, li, ls); double sum = 0; const double c = cut, lo = .001, hi = .999 - c; bool ok;
        auto tie = [&](double& p, double& q, bool first_higher, auto fg) { double x = first_higher ? q : p; minimise(x, lo, hi, fg); x = std::max(std::min(x, 1 - c), 0.0); p = first_higher ? x + c : x; q = first_higher ? x : x + c; };
        if (!constrained) {
            ok = alternate([&](double& p, double& q) { double x[2] = {a.mean(), b.mean()}; minimise2(x); p = x[0]; q = x[1]; }, b0, b1, sum) &&
                 alternate([&](double& p, double& q) { minimise(p, .01, .99, [&](double x, double& g) { return laplace(a, x, g); }); minimise(q, .01, .99, [&](double x, double& g) { return laplace(b, x, g); }); }, b0, b1, sum);
        } else {
            ok = alternate([&](double& p, double& q) { p = a.mean(); q = b.mean(); bool up = p > q; tie(p, q, up, [&, up](double x, double& g) { double g0, g1, h0, h1, x0 = up ? x + c : x, x1 = up ? x : x + c, f = spread(a, x0, h0) + spread(b, x1, h1); f += prior(x0, x1, g0, g1); g = (h0 + g0) + (h1 + g1); return f; }); }, b0, b1, sum) &&
                 alternate([&](double& p, double& q) { bool up = a.mean() > b.mean(); tie(p, q, up, [&, up](double x, double& g) { double h0, h1, f = laplace(a, up ? x + c : x, h0) + laplace(b, up ? x : x + c, h1); g = h0 + h1; return f; }); }, b0, b1, sum);
        }
        if (!ok) b0 = b1 = 0; return sum;
    }
    double pvalue(const int* i1, const int* s1, int n1, const int* i2, const int* s2, int n2) {
        double b0 = 0, b1 = 0, free = fit(false, b0, b1, i1, s1, n1, i2, s2, n2); if (fabs(b0 - b1) <= cut) return 1;
        double tied = fit(true, b0, b1, i1, s1, n1, i2, s2, n2); return gsl_cdf_chisq_Q(2 * fabs(tied - free), 1);
    }
};
}
inline double p_value(const Options& o, const int* i1, const int* s1, int n1, const int* i2, const int* s2, int n2, int li, int ls) {
    for (int k = 0; k < n1; k++) if (i1[k] + s1[k] == 0) return 1; for (int k = 0; k < n2; k++) if (i2[k] + s2[k] == 0) return 1;
    if (o.solver == "legacy") { vector<double> a(i1, i1 + n1), b(s1, s1 + n1), c(i2, i2 + n2), d(s2, s2 + n2); return rmats_likelihood_test(a.data(), b.data(), n1, c.data(), d.data(), n2, li, ls, o.cutoff); }
    stat_model::Test t; t.li = li; t.ls = ls; t.cut = o.cutoff; return t.pvalue(i1, s1, n1, i2, s2, n2);
}
