// Evidence x event counting. For one gene, the distinct evidence keys of all samples form one
// dictionary; each (event, key) pair is classified once and the key's per-sample count row is added.
#pragma once
#include "evidence.hpp"
struct Hit { uint8_t parts = 0; int8_t jc_inc = 0, jc_skp = 0, ec_inc = 0, ec_skp = 0; explicit operator bool() const { return parts; } };
static inline Hit inc(int parts) { return Hit{(uint8_t)parts, 1, 0, 1, 0}; } static inline Hit skp(int parts) { return Hit{(uint8_t)parts, 0, 1, 0, 1}; }
// bit i of parts = i-th column of individualCounts.<class>.txt
static inline Hit cassette(const Junction& r, size_t i, long ts, long te, long ue, long ds, int first_part, bool is_inc) {
    const size_t z = r.size() - 2; int p = 0;
    if (i == 1 && r[1].first == te && r[1].second == ds && r[0].second >= ts) p = 2;
    else if (i == z && r[i].first == ue && r[i].second == ts && r[z + 1].first != -1 && r[z + 1].first <= te) p = 1;
    else if (i < z && r[i].first == ue && r[i].second == ts && r[i + 1].first == te && r[i + 1].second == ds) p = 3;
    return p ? (is_inc ? inc(p << first_part) : skp(p << first_part)) : Hit();
}
inline Hit classify(int cls, const Event& e, const Junction& r, int a) {
    const long* c = e.c; const size_t z = r.size() - 2;
    for (size_t i = 1; i <= z; i++) {
        const long d = r[i].first, s = r[i].second; Hit h;
        if (cls == SE) { if ((h = cassette(r, i, c[0], c[1], c[3], c[4], 0, true))) return h; if (d == c[3] && s == c[4]) return skp(8); }
        else if (cls == MXE) { if ((h = cassette(r, i, c[0], c[1], c[5], c[6], 0, true))) return h; if ((h = cassette(r, i, c[2], c[3], c[5], c[6], 3, false))) return h; }
        else if (cls == RI) {
            if (d == c[3] && s == c[4]) return skp(8);
            if (i == 1 && r[0].second != -1 && r[0].second <= c[4] - a && d >= c[4] + a) return inc(2);
            if (i == z && s != -1 && s <= c[3] - a && r[z + 1].first >= c[3] + a) return inc(1);
        } else if (c[4] > c[1]) {   // flanking exon to the right
            if (d == c[1] && s == c[4]) return inc(2); if (d == c[3] && s == c[4]) return skp(8);
            if (i == z && s != -1 && s <= c[3] - a && r[z + 1].first >= c[3] + a && r[z + 1].first <= c[1]) return inc(1);
        } else {
            if (d == c[5] && s == c[0]) return inc(2); if (d == c[5] && s == c[2]) return skp(8);
            if (i == 1 && r[0].second >= c[0] && r[0].second <= c[2] - a && d >= c[2] + a) return inc(1);
        }
    }
    return Hit();
}
inline Hit classify(int cls, const Event& e, const Tetrad& q, int a) {
    const long* c = e.c; Hit h; auto inside = [&](long s, long t) { return q.first > s && q.fourth != -1 && q.fourth <= t; };
    auto across = [&](long b) { return q.second != -1 && q.second <= b - a + 1 && q.third >= b + a; };
    if (cls == SE) { if (inside(c[0], c[1])) { h.parts = 4; h.ec_inc = 1; } }
    else if (cls == MXE) { if (inside(c[0], c[1])) { h.parts = 4; h.ec_inc = 1; } else if (inside(c[2], c[3])) { h.parts = 32; h.ec_skp = 1; } }
    else if (cls == RI) {
        if (across(c[3])) h = inc(1); if (across(c[4])) { if (h) h.parts |= 2; else h = inc(2); }
        if (inside(c[3], c[4])) { h.parts |= 4; h.ec_inc++; }
    } else if (c[4] > c[1]) { if (across(c[3]) && q.fourth != -1 && q.fourth <= c[1]) h = inc(1); if (inside(c[3], c[1])) { h.parts |= 4; h.ec_inc++; } }
    else { if (across(c[2]) && q.first > c[0]) h = inc(1); if (inside(c[0], c[2])) { h.parts |= 4; h.ec_inc++; } }
    return h;
}
struct Counts { size_t n; vector<int> v; int* row(size_t ev, int col) { return &v[(ev * 10 + col) * n]; } };  // cols: jc inc,skp, jcec inc,skp, parts 0..5
struct CountStats { long keys = 0, sample_keys = 0, pairs = 0, hits = 0; };
struct GeneIndex {   // evidence dictionary of one gene plus the lookup structures used by "index" mode
    vector<Junction> jk; vector<Tetrad> ek; vector<int> jc, ec; size_t n;
    vector<std::tuple<long, long, int>> by_pair; vector<int> by_start, by_end; vector<pair<long, int>> tail, head; int jspan = 0;
    template <class K> static void join(const vector<GeneEvidence>& S, vector<pair<K, int>> GeneEvidence::*m, vector<K>& keys, vector<int>& cnt) {
        size_t n = S.size(); if (n == 1) { for (auto& x : S[0].*m) { keys.push_back(x.first); cnt.push_back(x.second); } return; }
        vector<size_t> p(n, 0);   // k-way merge of sorted lists
        for (;;) { const K* best = nullptr; for (size_t i = 0; i < n; i++) { auto& l = S[i].*m; if (p[i] < l.size() && (!best || l[p[i]].first < *best)) best = &l[p[i]].first; } if (!best) break;
            K k = *best; size_t b = cnt.size(); cnt.resize(b + n, 0); for (size_t i = 0; i < n; i++) { auto& l = S[i].*m; if (p[i] < l.size() && !(k < l[p[i]].first)) cnt[b + i] = l[p[i]++].second; } keys.push_back(std::move(k)); }
    }
    GeneIndex(const vector<Sample>& S, int g, bool index) : n(S.size()) {
        { vector<GeneEvidence> L; for (auto& s : S) L.push_back(decode(s, g)); join(L, &GeneEvidence::junc, jk, jc); join(L, &GeneEvidence::exon, ek, ec); } if (!index) return;
        for (size_t k = 0; k < jk.size(); k++) { auto& r = jk[k]; size_t z = r.size() - 2; for (size_t i = 1; i <= z; i++) by_pair.push_back({r[i].first, r[i].second, k}); tail.push_back({r[z].second, k}); head.push_back({r[0].second, k}); }
        std::sort(by_pair.begin(), by_pair.end()); std::sort(tail.begin(), tail.end()); std::sort(head.begin(), head.end());
        for (size_t k = 0; k < ek.size(); k++) { by_start.push_back(k); by_end.push_back(k); }
        std::sort(by_end.begin(), by_end.end(), [&](int a, int b) { return ek[a].fourth < ek[b].fourth; });
    }
    void candidates(int cls, const Event& e, int a, vector<int>& J, vector<int>& X) const {
        J.clear(); X.clear(); const long* c = e.c;
        auto pr = [&](long d, long s) { for (auto i = std::lower_bound(by_pair.begin(), by_pair.end(), std::make_tuple(d, s, -1)); i != by_pair.end() && std::get<0>(*i) == d && std::get<1>(*i) == s; ++i) J.push_back(std::get<2>(*i)); };
        auto rg = [](const vector<pair<long, int>>& v, long lo, long hi, vector<int>& out) { for (auto i = std::lower_bound(v.begin(), v.end(), std::make_pair(lo, -1)); i != v.end() && i->first <= hi; ++i) out.push_back(i->second); };
        auto starts = [&](long lo, long hi) { auto i = std::upper_bound(ek.begin(), ek.end(), lo, [](long v, const Tetrad& t) { return v < t.first; }); for (; i != ek.end() && i->first <= hi; ++i) X.push_back(i - ek.begin()); };
        auto ends = [&](long lo, long hi) { auto i = std::lower_bound(by_end.begin(), by_end.end(), lo, [&](int k, long v) { return ek[k].fourth < v; }); for (; i != by_end.end() && ek[*i].fourth <= hi; ++i) X.push_back(*i); };
        if (cls == SE) { pr(c[1], c[4]); pr(c[3], c[0]); pr(c[3], c[4]); starts(c[0], c[1]); }
        else if (cls == MXE) { pr(c[1], c[6]); pr(c[5], c[0]); pr(c[3], c[6]); pr(c[5], c[2]); starts(c[0], c[1]); starts(c[2], c[3]); }
        else if (cls == RI) { pr(c[3], c[4]); rg(head, 0, c[4] - a, J); rg(tail, 0, c[3] - a, J); for (size_t k = 0; k < ek.size(); k++) X.push_back(k); }
        else if (c[4] > c[1]) { pr(c[1], c[4]); pr(c[3], c[4]); rg(tail, 0, c[3] - a, J); ends(c[3], c[1]); }
        else { pr(c[5], c[0]); pr(c[5], c[2]); rg(head, c[0], c[2] - a, J); starts(c[0], c[2]); }
        for (auto* v : {&J, &X}) { std::sort(v->begin(), v->end()); v->erase(std::unique(v->begin(), v->end()), v->end()); }
    }
};
inline void count_events(const EventSet& E, const vector<Sample>& S, const Options& o, Counts out[N_CLASS], CountStats* cs = nullptr) {
    const size_t N = S.size(); const bool index = o.count_mode == "index"; std::map<int, vector<pair<int, int>>> by;
    for (int c = 0; c < N_CLASS; c++) { out[c].n = N; out[c].v.assign(E.ev[c].size() * 10 * N, 0); for (size_t i = 0; i < E.ev[c].size(); i++) if (E.ev[c][i].gene >= 0) by[E.ev[c][i].gene].push_back({c, (int)i}); }
    vector<const pair<const int, vector<pair<int, int>>>*> job; for (auto& kv : by) job.push_back(&kv); long K = 0, SK = 0, P = 0, H = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+ : K, SK, P, H)
    for (size_t j = 0; j < job.size(); j++) {
        GeneIndex G(S, job[j]->first, index); vector<int> J, X; K += G.jk.size() + G.ek.size(); for (int v : G.jc) SK += v > 0; for (int v : G.ec) SK += v > 0;
        for (auto& ci : job[j]->second) {
            int c = ci.first; const Event& e = E.ev[c][ci.second]; int* R[10]; for (int k = 0; k < 10; k++) R[k] = out[c].row(ci.second, k);
            auto add = [&](const Hit& h, const int* n) { H++; const int m[4] = {h.jc_inc, h.jc_skp, h.ec_inc, h.ec_skp}; for (int k = 0; k < 4; k++) if (m[k]) for (size_t s = 0; s < N; s++) R[k][s] += m[k] * n[s]; for (int k = 0; k < 6; k++) if (h.parts >> k & 1) for (size_t s = 0; s < N; s++) R[4 + k][s] += n[s]; };
            if (index) {
                G.candidates(c, e, o.anchor, J, X); P += J.size() + X.size();
                for (int k : J) if (Hit h = classify(c, e, G.jk[k], o.anchor)) add(h, &G.jc[k * N]); for (int k : X) if (Hit h = classify(c, e, G.ek[k], o.anchor)) add(h, &G.ec[k * N]);
            } else {
                P += G.jk.size() + G.ek.size();
                for (size_t k = 0; k < G.jk.size(); k++) if (Hit h = classify(c, e, G.jk[k], o.anchor)) add(h, &G.jc[k * N]);
                for (size_t k = 0; k < G.ek.size(); k++) if (Hit h = classify(c, e, G.ek[k], o.anchor)) add(h, &G.ec[k * N]);
            }
        }
    }
    if (cs) *cs = {K, SK, P, H};
}
