// Read-to-gene geometry. locate_exon and locate_novel are transcriptions of the
// upstream functions (rmatspipeline.pyx); every other file only sees their results.
#pragma once
#include "common.hpp"
inline Tetrad locate_exon(long mc, long mec, int a, const vector<Span>& ex) {  // a = anchor length
    Tetrad t{-1, -1, -1, -1};
    for (const Span& x : ex) {
        long i = x.first - 1, j = x.second;
        if (mec > i) {
            if (mc > i) {
                if (mc > j) { if (t.first < j + 1) t.first = j + 1; }
                else if (mc < j) {
                    if (t.first < i + 1) t.first = i + 1;
                    if (t.second > j - 1 || t.second == -1) t.second = j - 1;
                    if (t.second > j - a) { if (mc == j - a + 1) t.first = t.second = j - a + 1; else if (mc < j - a + 1) t.second = j - a; }
                } else t.first = t.second = j;
            } else if (mc < i) {
                if (t.second > i - 1 || t.second == -1) t.second = i - 1;
                if (t.second > i - a) { if (mc == i - a + 1) t.first = t.second = i - a + 1; else if (mc < i - a + 1) t.second = i - a; }
            } else t.first = t.second = i;
            if (mec < j) {
                if (t.fourth > j - 1 || t.fourth == -1) t.fourth = j - 1;
                if (t.third < i + 1) t.third = i + 1;
                if (t.third < i + a) { if (mec == i + a) t.third = t.fourth = i + a; else if (mec > i + a) t.third = i + a + 1; }
            } else if (mec > j) {
                if (t.third < j + 1) t.third = j + 1;
                if (t.third < j + a) { if (mec == j + a) t.third = t.fourth = j + a; else if (mec > j + a) t.third = j + a + 1; }
            } else t.third = t.fourth = j;
        } else if (mec < i) {
            if (t.fourth > i - 1 || t.fourth == -1) t.fourth = i - 1;
            if (t.second > i - 1 || t.second == -1) t.second = i - 1;
            if (t.second > i - a) { if (mc == i - a + 1) t.first = t.second = i - a + 1; else if (mc < i - a + 1) t.second = i - a; }
            break;
        } else t.third = t.fourth = i;
    }
    return t;
}
// All coordinates at which locate_exon can change its answer, for the start and the end of a block.
// Between two consecutive breakpoints the result is constant, so (start cell, end cell) is a lossless key.
struct Cells {
    vector<int> s, e;
    void build(const vector<Span>& ex, int a) {
        for (auto& x : ex) for (long v : {x.first - 1, x.second}) for (long d : {0L, 1L}) { s.push_back(v + d); s.push_back(v - a + 1 + d); e.push_back(v + d); e.push_back(v + a + d); }
        for (auto* v : {&s, &e}) { std::sort(v->begin(), v->end()); v->erase(std::unique(v->begin(), v->end()), v->end()); v->shrink_to_fit(); }
    }
    static uint32_t cell(const vector<int>& v, long x) { return std::upper_bound(v.begin(), v.end(), x) - v.begin(); }
};
inline bool locate_novel(long jS, long jE, vector<Triad>& out, const Gene& g, bool novelSS, long mil) {
    out.clear(); bool connected = false;
    for (auto& kv : g.trans) {
        const vector<Span>& x = kv.second; long ui = -1, di = -1;
        for (long i = x.size() - 1; i >= 0; i--) { if (ui < 0 && x[i].second == jS) ui = i; if (di < 0 && x[i].first == jE + 1) di = i; }
        if (ui < 0 || di < 0) continue;
        if (di - ui == 1) { out.clear(); connected = true; break; }
        if (di - ui > 1) {
            connected = true; long l = g.index_of(x[ui]), r = g.index_of(x[di]);
            out.push_back({l, l, r});
            if (ui > 0) out.push_back({g.index_of(x[ui - 1]), l, r});
            if (di < (long)x.size() - 1) out.push_back({l, r, g.index_of(x[di + 1])});
        }
    }
    if (!connected) {
        long L = -1, R = -1;
        for (size_t i = 0; i < g.ex.size(); i++) { if (g.ex[i].second == jS) L = i; else if (g.ex[i].first == jE + 1) R = i; }
        if (L != -1 && R != -1) { connected = true; out.push_back({L, L, R}); }
        else if (novelSS && L != -1 && jE - jS >= mil) { connected = true; out.push_back({L, L, -(jE + 1)}); }
        else if (novelSS && R != -1 && jE - jS >= mil) { connected = true; out.push_back({-jS, -jS, R}); }
    }
    std::sort(out.begin(), out.end()); out.erase(std::unique(out.begin(), out.end()), out.end());
    return connected;
}
