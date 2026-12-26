// Compact per-sample evidence: one varint-coded record per gene, addressed by offset, decoded on demand.
#pragma once
#include "common.hpp"
struct Writer {
    string b; long last = 0;
    void u(uint64_t v) { while (v > 127) { b.push_back((char)(v | 128)); v >>= 7; } b.push_back((char)v); }
    void pos(long v) { if (v == -1) { u(0); return; } long d = v - last; last = v; u((((uint64_t)d << 1) ^ (uint64_t)(d >> 63)) + 1); }   // -1 means "no such coordinate"
};
struct Reader {
    const char *p, *e; long last = 0;
    uint64_t u() { uint64_t v = 0; for (int k = 0; k < 64; k += 7) { if (p >= e) break; unsigned char c = *p++; v |= (uint64_t)(c & 127) << k; if (c < 128) return v; } die("evidence record ends early"); }
    long pos() { uint64_t v = u(); if (!v) return -1; v--; return last += (long)(v >> 1) ^ -(long)(v & 1); }
    size_t count() { uint64_t n = u(); if (n > (uint64_t)(e - p)) die("evidence record has an impossible length"); return n; }
};
inline void encode(const GeneEvidence& E, string& out) {
    if (E.exon.empty() && E.junc.empty() && E.novel.empty()) return;
    Writer w; w.b.swap(out); w.u(E.novel.size()); w.u(E.exon.size()); w.u(E.junc.size());
    for (auto& t : E.novel) for (long v : {t.left, t.mid, t.right}) w.u(((uint64_t)v << 1) ^ (uint64_t)(v >> 63));
    for (auto& t : E.exon) { for (long v : {t.first.first, t.first.second, t.first.third, t.first.fourth}) w.pos(v); w.u(t.second); }
    for (auto& j : E.junc) { w.u(j.first.size()); for (auto& s : j.first) { w.pos(s.first); w.pos(s.second); } w.u(j.second); }
    w.b.swap(out);
}
inline GeneEvidence decode(const Sample& S, int g, bool novel_only = false) {
    GeneEvidence E; Reader r{S.blob.data() + S.off[g], S.blob.data() + S.off[g + 1]}; if (r.p == r.e) return E;
    size_t n = r.count(), x = r.count(), j = r.count(); auto z = [&] { uint64_t v = r.u(); return (long)(v >> 1) ^ -(long)(v & 1); };
    E.novel.resize(n); for (auto& t : E.novel) { t.left = z(); t.mid = z(); t.right = z(); } if (novel_only) return E;
    E.exon.resize(x); for (auto& t : E.exon) { t.first.first = r.pos(); t.first.second = r.pos(); t.first.third = r.pos(); t.first.fourth = r.pos(); t.second = r.u(); }
    E.junc.resize(j); for (auto& t : E.junc) { t.first.resize(r.count()); for (auto& s : t.first) { s.first = r.pos(); s.second = r.pos(); } t.second = r.u(); }
    if (r.p != r.e) die("evidence record is longer than its content"); return E;
}
