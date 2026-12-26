// Splice graph per gene and enumeration of the five event classes.
#pragma once
#include "evidence.hpp"
#include "common.hpp"
#include <sstream>
typedef std::set<pair<long, bool>> Prev;                     // exon before the edge's left exon; true = seen only in reads
struct Graph {
    std::map<pair<long, long>, Prev> edge; vector<vector<pair<long, const Prev*>>> pred, succ;
    void add(long prev, long a, long b, bool novel) { edge[{a, b}].insert({prev, novel}); }
    void index(size_t n) { pred.assign(n, {}); succ.assign(n, {}); for (auto& kv : edge) if (kv.first.first < kv.first.second) { succ[kv.first.first].push_back({kv.first.second, &kv.second}); pred[kv.first.second].push_back({kv.first.first, &kv.second}); } }
    const Prev* get(long a, long b) const { auto i = edge.find({a, b}); return i == edge.end() ? nullptr : &i->second; }
};
inline bool all_novel(const Prev& p) { for (auto& x : p) if (!x.second) return false; return true; }
typedef std::array<long, 7> Key;
struct KeyHash { size_t operator()(const Key& k) const { uint64_t h = 1; for (long x : k) { h = (h ^ (uint64_t)x) * 0x9E3779B97F4A7C15ull; h ^= h >> 29; } return h; } };
struct Merger {   // first sight fixes the ID; annotated beats novel, then the longer inclusion form, then the first
    std::unordered_map<Key, int, KeyHash> at; vector<pair<Key, Event>> list;
    void add(const Key& k, const Event& e) {
        auto r = at.emplace(k, list.size()); if (r.second) { list.push_back({k, e}); return; }
        Event& x = list[r.first->second].second; bool longer = e.inc > x.inc || (e.inc == x.inc && e.skp > x.skp);
        if (!(e.novel_site && !x.novel_site) && ((!e.novel_junction && x.novel_junction) || (longer && e.novel_junction == x.novel_junction))) x = e;
    }
};
struct Lengths { int rl, w; Lengths(const Options& o) : rl(o.read_length), w(o.read_length - 2 * o.anchor + 1) {}
    // JC length: one junction window plus the part of the alternative region readable from junctions; JCEC adds reads inside it
    void form(long alt, int& jc, int& jcec) const { jc = w + (int)std::min<long>(alt, w); jcec = jc + (int)std::max<long>(0, alt - rl + 1); } };
inline void set_lengths(Event& e, int cls, char strand, const Lengths& L) {
    const long* c = e.c; e.skp = e.skpx = L.w;
    if (cls == SE) L.form(c[1] - c[0], e.inc, e.incx);
    else if (cls == RI) L.form(c[4] - c[3], e.inc, e.incx);
    else if (cls == MXE) { bool m = strand == '-'; L.form(m ? c[3] - c[2] : c[1] - c[0], e.inc, e.incx); L.form(m ? c[1] - c[0] : c[3] - c[2], e.skp, e.skpx); }
    else L.form((c[1] - c[0]) - (c[3] - c[2]), e.inc, e.incx);
}
inline void enumerate(int gi, const Gene& g, const vector<Span>& ex, Graph& G, const Lengths& L, bool site, Merger out[N_CLASS]) {
    const long n = ex.size(); G.index(n);
    auto put = [&](int cls, Key k, std::initializer_list<long> c, bool novel) { Event e{}; e.gene = gi; std::copy(c.begin(), c.end(), e.c); e.novel_site = site; e.novel_junction = novel && !site; set_lengths(e, cls, g.strand, L); k[6] = 0; out[cls].add(k, e); };
    for (long x = 0; x < n; x++) {
        const long s = ex[x].first, e = ex[x].second; const auto &P = G.pred[x], &S = G.succ[x];
        for (auto& l : P) for (auto& r : S) {
            const Span &u = ex[l.first], &d = ex[r.first]; const Prev* skip = nullptr;
            for (long a = 0; a < x && !skip; a++) if (ex[a].second == u.second) for (auto& b : G.succ[a]) if (b.first > x && ex[b.first].first == d.first) { skip = b.second; break; }
            if (skip) put(SE, {u.second, d.first, s, e}, {s - 1, e, u.first - 1, u.second, d.first - 1, d.second}, all_novel(*l.second) || all_novel(*r.second) || all_novel(*skip));
            bool xg = r.second->count({l.first, false}), xb = r.second->count({l.first, true}); if (!xg && !xb) continue;
            for (auto& m : G.pred[r.first]) {   // second exon of the mutually exclusive pair, same flanks
                const Span& q = ex[m.first]; if (m.first < x || q.first <= e) continue;
                bool mg = m.second->count({l.first, false}), mb = m.second->count({l.first, true}); if (!mg && !mb) continue;
                put(MXE, {q.first, q.second, u.second, d.first, s, e}, {s - 1, e, q.first - 1, q.second, u.first - 1, u.second, d.first - 1, d.second}, mb || xb);
            }
        }
        const bool plus = g.strand == '+', minus = g.strand == '-';
        if (plus || minus) {
            for (size_t i = 0; i < P.size(); i++) for (size_t j = i + 1; j < P.size(); j++) { const Span &a = ex[P[i].first], &b = ex[P[j].first]; if (a.first != b.first) continue;
                put(plus ? A5SS : A3SS, {a.second, b.second, s - 1}, {a.first - 1, b.second, a.first - 1, a.second, s - 1, e}, all_novel(*P[i].second) || all_novel(*P[j].second)); }
            for (size_t i = 0; i < S.size(); i++) for (size_t j = i + 1; j < S.size(); j++) { const Span &a = ex[S[i].first], &b = ex[S[j].first]; if (a.second != b.second) continue;
                put(plus ? A3SS : A5SS, {e, a.first - 1, b.first - 1}, {a.first - 1, a.second, b.first - 1, a.second, s - 1, e}, all_novel(*S[i].second) || all_novel(*S[j].second)); }
        }
        for (auto& l : P) { const Span& u = ex[l.first]; if (std::binary_search(ex.begin(), ex.end(), Span(u.first, e)))
            put(RI, {u.second, s - 1}, {u.first - 1, e, u.first - 1, u.second, s - 1, e}, all_novel(*l.second)); }
    }
}
inline string cat(std::initializer_list<long> v) { string s; for (long x : v) s += std::to_string(x); return s; }  // upstream concatenates without a separator
// Gene state shared by the two passes; ex/trans are copies that --novelSS extends.
struct Work { vector<Span> ex; std::unordered_map<string, vector<Span>> trans; Graph G; };
inline void build_graph(const Gene& g, Work& w, const vector<const GeneEvidence*>& ev, bool novelSS) {
    w.G.edge.clear(); auto at = [&](const Span& s) { return std::lower_bound(w.ex.begin(), w.ex.end(), s) - w.ex.begin(); };
    for (auto& kv : w.trans) { auto& t = kv.second; if (t.size() >= 2) w.G.add(at(t[0]), at(t[0]), at(t[1]), false); for (size_t i = 0; i + 2 < t.size(); i++) w.G.add(at(t[i]), at(t[i + 1]), at(t[i + 2]), false); }
    for (auto* e : ev) for (auto& q : e->novel) {
        if (q.left < 0 || q.mid < 0 || q.right < 0) continue;
        if (novelSS) { if (q.left == q.mid) w.trans[g.id + "_novel_" + cat({q.left, q.right})] = {w.ex[q.left], w.ex[q.right]}; else w.trans[g.id + "_novel_" + cat({q.left, q.mid, q.right})] = {w.ex[q.left], w.ex[q.mid], w.ex[q.right]}; }
        w.G.add(q.left, q.mid, q.right, true);
    }
}
// Adds exons implied by junctions with one unannotated end (transcription of upstream expand_graph).
inline void expand_graph(Work& w, const vector<const GeneEvidence*>& ev, long mel) {
    typedef pair<long, long> LR; vector<Triad> LA, RA; std::map<Triad, vector<LR>> cand; std::map<long, std::set<Span>> bucket; vector<std::array<long, 4>> both;
    auto idx = [&](const Span& s) { return (long)(std::lower_bound(w.ex.begin(), w.ex.end(), s) - w.ex.begin()); };
    auto fresh = [&](const Span& s) { long j = idx(s); if (j == (long)w.ex.size() || w.ex[j] != s) bucket[j].insert(s); };
    for (auto* e : ev) for (auto& q : e->novel) { if (q.left < -1) RA.push_back(q); else if (q.right < -1) LA.push_back(q); }
    for (auto& kv : w.trans) { auto& t = kv.second; for (size_t i = 0; i < t.size(); i++) {
        for (auto& q : LA) { long len = t[i].second + q.right + 1; if (len > 0 && len < mel) { cand[q].push_back({idx(t[i]), i + 1 < t.size() ? idx(t[i + 1]) : -1}); fresh({-q.right, t[i].second}); } }
        for (auto& q : RA) { long len = -q.left - t[i].first + 1; if (len > 0 && len < mel) { cand[q].push_back({i > 0 ? idx(t[i - 1]) : -1, idx(t[i])}); fresh({t[i].first, -q.left}); } }
    } }
    for (auto& a : LA) for (auto& b : RA) { long len = -b.left + a.right; if (len > 0 && len < mel) { both.push_back({a.left, -a.right, -b.left, b.right}); fresh({-a.right, -b.left}); } }
    vector<LR> off; long cur = 0; for (auto& kv : bucket) { cur += kv.second.size(); off.push_back({kv.first, cur}); }
    auto mv = [&](long i) { for (auto r = off.rbegin(); r != off.rend(); ++r) if (i >= r->first) return i + r->second; return i; };
    for (auto r = bucket.rbegin(); r != bucket.rend(); ++r) w.ex.insert(w.ex.begin() + r->first, r->second.begin(), r->second.end());
    std::map<LR, Prev> moved; for (auto& kv : w.G.edge) { Prev p; for (auto& x : kv.second) p.insert({mv(x.first), x.second}); moved[{mv(kv.first.first), mv(kv.first.second)}] = p; } w.G.edge.swap(moved);
    for (auto& kv : cand) {
        const Triad& q = kv.first;
        if (q.right < 0) { long left = mv(q.left); for (auto& c : kv.second) { long mid = idx({-q.right, w.ex[mv(c.first)].second}), right; if (c.second == -1) { right = mid; mid = left; } else { right = mv(c.second); w.G.add(left, left, mid, true); } w.G.add(left, mid, right, true); } }
        else if (q.left < 0) { long right = mv(q.right); for (auto& c : kv.second) { long mid = idx({w.ex[mv(c.second)].first, -q.left}), left; if (c.first == -1) left = mid; else { left = mv(c.first); w.G.add(left, left, mid, true); } w.G.add(left, mid, right, true); } }
    }
    for (auto& b : both) { long left = mv(b[0]), mid = idx({b[1], b[2]}), right = mv(b[3]); w.G.add(left, left, mid, true); w.G.add(left, mid, right, true); }
}
inline EventSet find_events(const Annotation& A, const vector<Sample>& S, const Options& o) {
    Lengths L(o); EventSet E; Merger all[N_CLASS]; size_t n = A.order.size(); vector<Work> work(o.novelSS ? n : 0);
    for (int pass = 0; pass <= (int)o.novelSS; pass++) {
        const size_t B = 512;   // genes run in parallel; their proposals are merged in upstream's visiting order
        for (size_t b = 0; b < n; b += B) {
            size_t e = std::min(n, b + B); vector<std::array<Merger, N_CLASS>> out(e - b);
            #pragma omp parallel for schedule(dynamic, 4)
            for (size_t i = b; i < e; i++) {
                int gi = A.order[i]; const Gene& g = A.genes[gi]; vector<GeneEvidence> own; for (auto& s : S) own.push_back(decode(s, gi, true)); vector<const GeneEvidence*> ev; for (auto& x : own) ev.push_back(&x);
                Work local; Work& w = o.novelSS ? work[i] : local; if (!pass) { w.ex = g.ex; w.trans = g.trans; }
                build_graph(g, w, ev, o.novelSS); if (pass) expand_graph(w, ev, o.mel);
                enumerate(gi, g, w.ex, w.G, L, pass, out[i - b].data()); if (pass) w = Work();
            }
            for (size_t i = b; i < e; i++) for (int c = 0; c < N_CLASS; c++) for (auto& kv : out[i - b][c].list) { Key k = kv.first; k[6] = A.genes[A.order[i]].chrom; all[c].add(k, kv.second); }
        }
    }
    for (int c = 0; c < N_CLASS; c++) for (auto& kv : all[c].list) E.ev[c].push_back(kv.second);
    return E;
}
