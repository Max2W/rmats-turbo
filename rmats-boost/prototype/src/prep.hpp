// BAM -> per-gene splicing evidence. Only the fixed fields, CIGAR and NH tag of each record are touched.
#pragma once
#include "locate.hpp"
#include "annotation.hpp"
#include "evidence.hpp"
#include <condition_variable>
#include <libdeflate.h>
#include <memory>
#include <mutex>
#include <sys/stat.h>
struct Cig { int len; char op; };
struct EvidenceTable {   // open addressing: (gene, start cell, end cell) -> count
    struct Slot { uint64_t k; uint32_t gene, n : 31, ok : 1; }; vector<Slot> t; size_t used = 0;
    EvidenceTable() : t(1 << 12, Slot{0, 0, 0, 0}) {}
    static uint64_t mix(uint64_t x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; return x ^ (x >> 29); }
    static uint64_t hash(uint32_t g, uint64_t k) { return mix(k * 31 + g); }
    Slot* find(uint32_t g, uint64_t k, bool& fresh) {
        if (used * 10 > t.size() * 6) { vector<Slot> o(t.size() * 2, Slot{0, 0, 0, 0}); o.swap(t); for (auto& s : o) if (s.n) { size_t i = hash(s.gene, s.k) & (t.size() - 1); while (t[i].n) i = (i + 1) & (t.size() - 1); t[i] = s; } }
        size_t i = hash(g, k) & (t.size() - 1);
        while (t[i].n) { if (t[i].k == k && t[i].gene == g) { fresh = false; return &t[i]; } i = (i + 1) & (t.size() - 1); }
        used++; fresh = true; t[i].k = k; t[i].gene = g; return &t[i];
    }
};
// Threads count in small tables of their own and empty them here when full. In a position-sorted BAM each region is then held about once, not once per thread.
struct SharedTable {
    static const int N = 32; std::mutex mu[N]; EvidenceTable part[N];
    void take(EvidenceTable& e) {
        vector<vector<EvidenceTable::Slot>> v(N); for (auto& s : e.t) if (s.n) { v[EvidenceTable::hash(s.gene, s.k) >> 59].push_back(s); s.n = 0; } e.used = 0;
        for (int i = 0; i < N; i++) { std::lock_guard<std::mutex> l(mu[i]); for (auto& s : v[i]) { bool fresh; auto* d = part[i].find(s.gene, s.k, fresh); d->ok = s.ok; d->n += s.n; } }
    }
};
struct VecHash { size_t operator()(const vector<int>& v) const { uint64_t h = 7; for (int x : v) h = EvidenceTable::mix(h * 1000003 + x); return h; } };
struct JuncEntry { int n = 0; bool ok = false; };
struct PrepThread {
    EvidenceTable exon; SharedTable* shared; std::unordered_map<vector<int>, JuncEntry, VecHash> junc; int64_t outcome[N_OUTCOME] = {0};
    vector<Cig> cig; vector<int> key, seen; Junction junction; vector<Triad> novel;
};
class Prep {
    const Annotation& A; const Options& o; vector<Cells> cells;
  public:
    Prep(const Annotation& a, const Options& op) : A(a), o(op), cells(a.genes.size()) {
        #pragma omp parallel for schedule(dynamic, 256)
        for (size_t g = 0; g < A.genes.size(); g++) cells[g].build(A.genes[g].ex, o.anchor);
    }
    // A BAM is read in chunks that move through read -> inflate -> walk -> parse. Reading and walking (finding record starts) are serial
    // by nature, so they overlap with the parallel steps of neighbouring chunks. Counts are sums, so the order of work never shows.
    Sample run(const string& path) const {
        FILE* f = fopen(path.c_str(), "rb"); if (!f) die("cannot open BAM " + path); setvbuf(f, nullptr, _IONBF, 0);
        Sample S; S.bam = path; struct stat st; stat(path.c_str(), &st); S.size = st.st_size; S.mtime = st.st_mtime;
        const int T = omp_get_max_threads(), R = 4; const size_t CH = 1 << 20, HEAD = 1 << 16; vector<PrepThread> th(T); std::unique_ptr<SharedTable> shared(new SharedTable); for (auto& t : th) t.shared = shared.get();
        struct Blk { size_t in, clen, out, ulen; uint32_t crc; }; enum State { FREE, BUSY, INFLATE, INFLATED, PARSE };
        struct Slot { State st = FREE; vector<uint8_t> in, out; vector<Blk> bl; vector<size_t> cut; size_t end = 0, next = 0, done = 0; }; vector<Slot> slot(R);
        std::mutex mu; std::condition_variable cv; string err; size_t n_read = 0, n_walked = 0; bool eof = false, reading = false, walking = false, header = false, saw_eof_block = false; vector<uint8_t> tail, carry; vector<int> ref2chrom;
        auto read_chunk = [&](Slot& s) -> const char* {
            size_t p = 0, u = HEAD, have = tail.size(); if (s.in.size() < have + CH) s.in.resize(have + CH); std::copy(tail.begin(), tail.end(), s.in.begin());
            size_t n = fread(&s.in[have], 1, CH, f); have += n; bool last = n < CH; s.bl.clear();
            while (p + 18 <= have) {
                const uint8_t* h = &s.in[p]; if (h[0] != 31 || h[1] != 139) return "not a BGZF block in ";
                size_t xlen = h[10] | h[11] << 8, bs = 0; if (p + 12 + xlen > have) break;
                for (size_t q = 12; q + 4 <= 12 + xlen;) { size_t sl = h[q + 2] | h[q + 3] << 8; if (h[q] == 'B' && h[q + 1] == 'C' && sl == 2) bs = (h[q + 4] | h[q + 5] << 8) + 1; q += 4 + sl; }
                if (!bs) return "BGZF block without BSIZE in "; if (bs < 20 + xlen) return "corrupt BGZF block in "; if (p + bs > have) break;
                uint32_t crc, isz; memcpy(&crc, h + bs - 8, 4); memcpy(&isz, h + bs - 4, 4); if (isz > 1 << 16) return "corrupt BGZF block in ";
                s.bl.push_back({p + 12 + xlen, bs - 20 - xlen, u, isz, crc}); u += isz; p += bs; saw_eof_block = isz == 0;
            }
            if (last && p != have) return "truncated BAM "; tail.assign(s.in.begin() + p, s.in.begin() + have); if (s.out.size() < u) s.out.resize(u); s.end = u; eof = last; return nullptr;
        };
        auto walk_chunk = [&](Slot& s) -> const char* {
            size_t r = HEAD, c = carry.size(); if (c <= HEAD) { r -= c; std::copy(carry.begin(), carry.end(), s.out.begin() + r); } else { s.out.insert(s.out.begin() + HEAD, carry.begin(), carry.end()); s.end += c; }
            s.cut.clear(); if (!header) { size_t h = parse_header(&s.out[r], s.end - r, ref2chrom); if (!h) { carry.assign(s.out.begin() + r, s.out.begin() + s.end); return nullptr; } header = true; r += h; }
            const uint8_t* b = s.out.data(); size_t mark = r; const size_t step = 1 << 18;
            while (r + 4 <= s.end) { int32_t len; memcpy(&len, b + r, 4); if (len < 32) return "corrupt BAM record in "; if (r + 4 + len > s.end) break; if (r >= mark) { s.cut.push_back(r); mark = r + step; } r += 4 + len; }
            s.cut.push_back(r); carry.assign(s.out.begin() + r, s.out.begin() + s.end); return nullptr;
        };
        #pragma omp parallel num_threads(T)
        {
            PrepThread& me = th[omp_get_thread_num()]; auto* dz = libdeflate_alloc_decompressor(); std::unique_lock<std::mutex> lk(mu); auto fail = [&](const char* m) { if (m && err.empty()) err = m + path; };
            while (err.empty()) {
                Slot& w = slot[n_walked % R]; Slot& r = slot[n_read % R]; Slot* s = nullptr;
                if (!walking && w.st == INFLATED) { walking = true; w.st = BUSY; lk.unlock(); const char* m = walk_chunk(w); lk.lock(); fail(m); walking = false; n_walked++; w.next = w.done = 0; w.st = w.cut.size() > 1 ? PARSE : FREE; cv.notify_all(); continue; }
                if (!reading && !eof && r.st == FREE) { reading = true; r.st = BUSY; lk.unlock(); const char* m = read_chunk(r); lk.lock(); fail(m); reading = false; n_read++; r.next = r.done = 0; r.st = r.bl.empty() ? INFLATED : INFLATE; cv.notify_all(); continue; }
                for (int k = 0; k < R && !s; k++) { Slot& x = slot[(n_walked + k) % R]; if (x.st == PARSE && x.next + 1 < x.cut.size()) s = &x; }
                if (s) {
                    size_t i = s->next++; lk.unlock(); const uint8_t* b = s->out.data(); for (size_t q = s->cut[i], e = s->cut[i + 1]; q < e;) { int32_t len; memcpy(&len, b + q, 4); read(b + q + 4, len, ref2chrom, me); q += 4 + len; }
                    lk.lock(); if (++s->done + 1 == s->cut.size()) { s->st = FREE; cv.notify_all(); } continue;
                }
                for (int k = 0; k < R && !s; k++) { Slot& x = slot[(n_walked + k) % R]; if (x.st == INFLATE && x.next < x.bl.size()) s = &x; }
                if (s) {
                    size_t i = s->next, e = std::min(i + 4, s->bl.size()); s->next = e; lk.unlock(); bool ok = true;
                    for (size_t j = i; j < e; j++) { const Blk& k = s->bl[j]; if (k.ulen && (libdeflate_deflate_decompress(dz, &s->in[k.in], k.clen, &s->out[k.out], k.ulen, nullptr) != LIBDEFLATE_SUCCESS || libdeflate_crc32(0, &s->out[k.out], k.ulen) != k.crc)) ok = false; }
                    lk.lock(); if (!ok) fail("corrupt BGZF block in "); s->done += e - i; if (s->done == s->bl.size()) { s->st = INFLATED; cv.notify_all(); } continue;
                }
                if (eof && n_walked == n_read && !reading) break;   // whatever is still being parsed belongs to the threads that hold it
                cv.wait(lk);
            }
            cv.notify_all(); lk.unlock(); libdeflate_free_decompressor(dz);
        }
        fclose(f); if (!err.empty()) die(err); if (!header) die("no BAM header in " + path); if (!carry.empty()) die("truncated BAM " + path); if (!saw_eof_block) die("BAM has no end-of-file marker (truncated?): " + path);
        collect(th, *shared, S); return S;
    }
  private:
    size_t parse_header(const uint8_t* b, size_t n, vector<int>& ref) const {
        if (n < 12) return 0; if (memcmp(b, "BAM\1", 4)) die("not a BAM file");
        int32_t lt, nr; memcpy(&lt, b + 4, 4); if (n < 12 + (size_t)lt) return 0; memcpy(&nr, b + 8 + lt, 4); size_t p = 12 + lt; vector<int> r;
        for (int i = 0; i < nr; i++) { int32_t ln; if (p + 4 > n) return 0; memcpy(&ln, b + p, 4); if (p + 8 + ln > n) return 0; auto it = A.chrom_id.find(with_chr((const char*)b + p + 4)); r.push_back(it == A.chrom_id.end() ? -1 : it->second); p += 8 + ln; }
        ref = r; return p;
    }
    static bool nh_is_1(const uint8_t* p, const uint8_t* e) {
        while (p + 3 <= e) {
            char ty = p[2]; const uint8_t* v = p + 3; long val = 1; size_t sz = 0;
            switch (ty) {
                case 'A': sz = 1; break; case 'c': val = *(int8_t*)v; sz = 1; break; case 'C': val = *v; sz = 1; break;
                case 's': { int16_t x; memcpy(&x, v, 2); val = x; sz = 2; break; } case 'S': { uint16_t x; memcpy(&x, v, 2); val = x; sz = 2; break; }
                case 'i': { int32_t x; memcpy(&x, v, 4); val = x; sz = 4; break; } case 'I': { uint32_t x; memcpy(&x, v, 4); val = x; sz = 4; break; }
                case 'f': { float x; memcpy(&x, v, 4); val = x == 1; sz = 4; break; }
                case 'Z': case 'H': sz = strlen((const char*)v) + 1; break;
                case 'B': { int32_t n; memcpy(&n, v + 1, 4); sz = 5 + (size_t)n * (strchr("cCA", *v) ? 1 : strchr("sS", *v) ? 2 : 4); break; }
                default: return false;
            }
            if (p[0] == 'N' && p[1] == 'H') return val == 1; p = v + sz;
        }
        return false;
    }
    char read_strand(int flag) const {
        bool rev = flag & 16; if (!o.lib) return '.';
        if (!o.paired) return (o.lib == 1) == rev ? '+' : '-';
        bool mrev = flag & 32, first = flag & 64, second = flag & 128; if (rev == mrev || first == second) return '.';
        bool plus = first == rev; if (o.lib == 2) plus = !plus; return plus ? '+' : '-';
    }
    void read(const uint8_t* b, int len, const vector<int>& ref2chrom, PrepThread& t) const {
        int32_t rid, pos, lseq; uint16_t nc, flag; memcpy(&rid, b, 4); memcpy(&pos, b + 4, 4); memcpy(&nc, b + 12, 2); memcpy(&flag, b + 14, 2); memcpy(&lseq, b + 16, 4);
        const uint8_t* cp = b + 32 + b[8]; int clipped = 0; size_t i = 0; t.cig.clear();
        auto op = [&](size_t k) { uint32_t v; memcpy(&v, cp + 4 * k, 4); return Cig{(int)(v >> 4), "MIDNSHP=X???????"[v & 15]}; };
        auto isclip = [](char c) { return c == 'S' || c == 'H'; };
        for (; i < nc && isclip(op(i).op); i++) clipped += op(i).len;
        for (; i < nc && !isclip(op(i).op); i++) t.cig.push_back(op(i));
        for (; i < nc; i++) { if (!isclip(op(i).op)) { t.outcome[NOT_EXPECTED_CIGAR]++; return; } clipped += op(i).len; }
        const vector<Cig>& c = t.cig;
        if (c.size() != nc && !o.clip) { t.outcome[CLIPPED]++; return; }
        if (o.paired && !(flag & 2)) { t.outcome[NOT_PAIRED]++; return; }
        if (!nh_is_1(cp + 4 * nc + (lseq + 1) / 2 + lseq, b + len)) { t.outcome[NOT_NH_1]++; return; }
        char strand = read_strand(flag); if (o.lib && strand == '.') { t.outcome[NOT_EXPECTED_STRAND]++; return; }
        bool shape = c.size() % 2 == 1; int rl = clipped; for (size_t k = 0; k < c.size() && shape; k++) { if (c[k].op != (k % 2 ? 'N' : 'M')) shape = false; else if (k % 2 == 0) rl += c[k].len; }
        if (!shape) { t.outcome[NOT_EXPECTED_CIGAR]++; return; }
        if (!o.varlen && rl != o.read_length) { t.outcome[NOT_EXPECTED_READ_LENGTH]++; return; }
        int chrom = rid < 0 || rid >= (int)ref2chrom.size() ? -1 : ref2chrom[rid]; bool hit = false; t.seen.clear();
        if (chrom >= 0) {
            const auto& bins = A.bins[chrom]; long s = pos, e;
            for (size_t k = 0; k < c.size(); k += 2) {
                e = s + c[k].len; long lo = (c.size() == 1 ? s + 1 : s) / 1000, hi = std::min<long>(e / 1000, (long)bins.size() - 1);
                for (long j = lo; j <= hi; j++) for (uint32_t q = bins.off[j]; q < bins.off[j + 1]; q++) { const int g = bins.gene[q];
                    if (j != std::max(lo, A.genes[g].binlo) || (o.lib && A.genes[g].strand != strand)) continue;
                    if (c.size() > 1) { if (std::find(t.seen.begin(), t.seen.end(), g) != t.seen.end()) continue; t.seen.push_back(g); }
                    hit |= c.size() == 1 ? exon_read(g, pos + 1, e, t) : junction_read(g, pos, t);
                }
                if (k + 1 < c.size()) s = e + c[k + 1].len;
            }
        }
        t.outcome[hit ? USED : c.size() == 1 ? EXON_NOT_MATCHED : JUNCTION_NOT_MATCHED]++;
    }
    static bool usable(const Tetrad& q) { return (q.first != -1 && q.second != -1) || (q.third != -1 && q.fourth != -1); }
    bool exon_read(int g, long mc, long mec, PrepThread& t) const {
        const Cells& C = cells[g]; uint64_t k = (uint64_t)Cells::cell(C.s, mc) << 32 | Cells::cell(C.e, mec); if (t.exon.used > 1 << 15) t.shared->take(t.exon); bool fresh; auto* s = t.exon.find(g, k, fresh);
        if (fresh) s->ok = usable(locate_exon(mc, mec, o.anchor, A.genes[g].ex)); s->n++; return s->ok;
    }
    // Key of a spliced read: gene and anchor flag, cells of the first block, exact junctions, cells of the last block (exact outer ends with --novelSS).
    bool junction_read(int g, long pos, PrepThread& t) const {
        const vector<Cig>& c = t.cig; const Cells& C = cells[g]; auto& k = t.key; k.clear(); k.push_back(g << 1 | (std::min(c.front().len, c.back().len) >= o.anchor)); long s = pos, e = 0;
        auto outer = [&](long exact) { if (o.novelSS) k.push_back(exact); else { k.push_back(Cells::cell(C.s, s)); k.push_back(Cells::cell(C.e, e)); } };
        for (size_t i = 0; i < c.size(); i += 2) { e = s + c[i].len; if (i == 0) outer(s); if (i + 1 < c.size()) { k.push_back(e); s = e + c[i + 1].len; k.push_back(s); } else outer(e); }
        auto ins = t.junc.try_emplace(k); JuncEntry& J = ins.first->second; if (ins.second) J.ok = build(k, t.junction, t.novel) || !t.novel.empty(); J.n++; return J.ok;
    }
    static long point(const vector<int>& v, int cell) { return cell ? v[cell - 1] : v[0] - 1; }   // any point of a cell stands for all of it
    bool build(const vector<int>& k, Junction& J, vector<Triad>& novel) const {   // returns whether the read counts as evidence; also lists the exon links it supports
        const int g = k[0] >> 1; const Gene& G = A.genes[g]; const Cells& C = cells[g]; const size_t w = o.novelSS ? 1 : 2, m = k.size() - w; bool any = false; vector<Triad> t; J.clear(); novel.clear();
        auto end = [&](size_t i, bool last) { long v = k[i]; if (!o.novelSS) { Tetrad q = locate_exon(point(C.s, k[i]), point(C.e, k[i + 1]), o.anchor, G.ex); v = last ? q.fourth : q.first; } J.push_back({v, v}); };
        end(1, false); for (size_t i = 1 + w; i < m; i += 2) { bool con = locate_novel(k[i], k[i + 1], t, G, o.novelSS, o.mil); novel.insert(novel.end(), t.begin(), t.end()); any |= con; J.push_back(con ? Span(k[i], k[i + 1]) : Span(-1, -1)); } end(m, true);
        return (k[0] & 1) && any;
    }
    void collect(vector<PrepThread>& th, SharedTable& all, Sample& S) const {
        vector<GeneEvidence> genes(A.genes.size()); for (auto& t : th) for (int i = 0; i < N_OUTCOME; i++) S.outcome[i] += t.outcome[i];
        for (auto& t : th) { all.take(t.exon); vector<EvidenceTable::Slot>().swap(t.exon.t); }
        for (auto& p : all.part) {
            for (auto& s : p.t) if (s.n && s.ok) {  // any point of the cell pair gives the cell's tetrad
                const Cells& C = cells[s.gene]; uint32_t cs = s.k >> 32, ce = (uint32_t)s.k; long mc = cs ? C.s[cs - 1] : C.s[0] - 1, me = ce ? C.e[ce - 1] : C.e[0] - 1;
                genes[s.gene].exon.push_back({locate_exon(mc, me, o.anchor, A.genes[s.gene].ex), (int)s.n});
            }
            vector<EvidenceTable::Slot>().swap(p.t);
        }
        for (auto& t : th) {
            for (auto& kv : t.junc) if (kv.second.ok) { GeneEvidence& E = genes[kv.first[0] >> 1]; if (build(kv.first, t.junction, t.novel)) E.junc.push_back({t.junction, kv.second.n}); E.novel.insert(E.novel.end(), t.novel.begin(), t.novel.end()); }
            t.junc.clear();
        }
        #pragma omp parallel for schedule(dynamic, 256)
        for (size_t g = 0; g < genes.size(); g++) { GeneEvidence& E = genes[g]; merge(E.exon); merge(E.junc); std::sort(E.novel.begin(), E.novel.end()); E.novel.erase(std::unique(E.novel.begin(), E.novel.end()), E.novel.end()); }
        S.off.assign(1, 0); for (auto& E : genes) { encode(E, S.blob); S.off.push_back(S.blob.size()); GeneEvidence().exon.swap(E.exon); GeneEvidence().junc.swap(E.junc); } S.blob.shrink_to_fit();
    }
    template <class K> static void merge(vector<pair<K, int>>& v) {
        std::sort(v.begin(), v.end(), [](const pair<K, int>& a, const pair<K, int>& b) { return a.first < b.first; }); size_t w = 0;
        for (size_t i = 0; i < v.size(); i++) if (w && !(v[w - 1].first < v[i].first)) v[w - 1].second += v[i].second; else { if (w != i) v[w] = std::move(v[i]); w++; }
        v.resize(w);
    }
};
