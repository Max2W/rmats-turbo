// BAM -> per-gene splicing evidence. Only the fixed fields, CIGAR and NH tag of each record are touched.
#pragma once
#include "locate.hpp"
#include "annotation.hpp"
#include "evidence.hpp"
#include <libdeflate.h>
#include <sys/stat.h>
struct Cig { int len; char op; };
struct EvidenceTable {   // open addressing: (gene, start cell, end cell) -> count
    struct Slot { uint64_t k; uint32_t gene; int n; bool ok; }; vector<Slot> t; size_t used = 0;
    EvidenceTable() : t(1 << 12, Slot{0, 0, 0, false}) {}
    static uint64_t mix(uint64_t x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; return x ^ (x >> 29); }
    Slot* find(uint32_t g, uint64_t k, bool& fresh) {
        if (used * 2 > t.size()) { vector<Slot> o(t.size() * 2, Slot{0, 0, 0, false}); o.swap(t); for (auto& s : o) if (s.n) { size_t i = mix(s.k * 31 + s.gene) & (t.size() - 1); while (t[i].n) i = (i + 1) & (t.size() - 1); t[i] = s; } }
        size_t i = mix(k * 31 + g) & (t.size() - 1);
        while (t[i].n) { if (t[i].k == k && t[i].gene == g) { fresh = false; return &t[i]; } i = (i + 1) & (t.size() - 1); }
        used++; fresh = true; t[i].k = k; t[i].gene = g; return &t[i];
    }
};
struct VecHash { size_t operator()(const vector<long>& v) const { uint64_t h = 7; for (long x : v) h = EvidenceTable::mix(h * 1000003 + x); return h; } };
struct JuncEntry { int n = 0; bool multi = false; Junction key; vector<Triad> novel; };
struct PrepThread {
    EvidenceTable exon; std::unordered_map<vector<long>, JuncEntry, VecHash> junc; int64_t outcome[N_OUTCOME] = {0};
    vector<Cig> cig; vector<long> key; vector<int> seen; vector<Triad> tmp;
};
class Prep {
    const Annotation& A; const Options& o; vector<Cells> cells;
  public:
    Prep(const Annotation& a, const Options& op) : A(a), o(op), cells(a.genes.size()) {
        #pragma omp parallel for schedule(dynamic, 256)
        for (size_t g = 0; g < A.genes.size(); g++) cells[g].build(A.genes[g].ex, o.anchor);
    }
    Sample run(const string& path) const {
        FILE* f = fopen(path.c_str(), "rb"); if (!f) die("cannot open BAM " + path);
        Sample S; S.bam = path; struct stat st; stat(path.c_str(), &st); S.size = st.st_size; S.mtime = st.st_mtime;
        const int T = omp_get_max_threads(); vector<PrepThread> th(T); vector<libdeflate_decompressor*> dz(T); for (auto& d : dz) d = libdeflate_alloc_decompressor();
        const size_t CH = 2 << 20; vector<uint8_t> in; vector<uint8_t> out; size_t in_len = 0, carry = 0; bool eof = false, header = false, saw_eof_block = false; vector<int> ref2chrom;
        struct Blk { size_t in, clen, out, ulen; uint32_t crc; };
        while (!eof) {
            in.resize(in_len + CH); size_t n = fread(in.data() + in_len, 1, CH, f); in_len += n; eof = n < CH;
            vector<Blk> bl; size_t p = 0, u = carry;
            while (p + 18 <= in_len) {
                const uint8_t* h = &in[p]; if (h[0] != 31 || h[1] != 139) die("not a BGZF block in " + path);
                size_t xlen = h[10] | h[11] << 8, bs = 0; if (p + 12 + xlen > in_len) break;
                for (size_t q = 12; q + 4 <= 12 + xlen;) { size_t sl = h[q + 2] | h[q + 3] << 8; if (h[q] == 'B' && h[q + 1] == 'C' && sl == 2) bs = (h[q + 4] | h[q + 5] << 8) + 1; q += 4 + sl; }
                if (!bs) die("BGZF block without BSIZE in " + path); if (p + bs > in_len) break;
                uint32_t crc, isz; memcpy(&crc, h + bs - 8, 4); memcpy(&isz, h + bs - 4, 4);
                bl.push_back({p + 12 + xlen, bs - 20 - xlen, u, isz, crc}); u += isz; p += bs; saw_eof_block = isz == 0;
            }
            if (eof && p != in_len) die("truncated BAM " + path);
            if (out.size() < u) out.resize(u);
            bool bad = false;
            #pragma omp parallel for schedule(dynamic, 1)
            for (size_t i = 0; i < bl.size(); i++) { if (!bl[i].ulen) continue; if (libdeflate_deflate_decompress(dz[omp_get_thread_num()], &in[bl[i].in], bl[i].clen, &out[bl[i].out], bl[i].ulen, nullptr) != LIBDEFLATE_SUCCESS || libdeflate_crc32(0, &out[bl[i].out], bl[i].ulen) != bl[i].crc) bad = true; }
            if (bad) die("corrupt BGZF block in " + path);
            memmove(in.data(), in.data() + p, in_len - p); in_len -= p;
            size_t r = 0;
            if (!header) { r = parse_header(out.data(), u, ref2chrom); if (!r) { if (eof) die("no BAM header in " + path); carry = u; continue; } header = true; }
            vector<size_t> cut; size_t next = r; const size_t step = std::max<size_t>(1 << 16, (u - r) / (T * 8) + 1);
            while (r + 4 <= u) { int32_t len; memcpy(&len, &out[r], 4); if (len < 32) die("corrupt BAM record in " + path); if (r + 4 + len > u) break; if (r >= next) { cut.push_back(r); next = r + step; } r += 4 + len; }
            cut.push_back(r);
            #pragma omp parallel for schedule(dynamic, 1)
            for (size_t i = 0; i < cut.size() - 1; i++) for (size_t q = cut[i]; q < cut[i + 1];) { int32_t len; memcpy(&len, &out[q], 4); read(&out[q + 4], len, ref2chrom, th[omp_get_thread_num()]); q += 4 + len; }
            carry = u - r; memmove(out.data(), out.data() + r, carry);
        }
        fclose(f); for (auto d : dz) libdeflate_free_decompressor(d);
        if (carry) die("truncated BAM " + path); if (!saw_eof_block) die("BAM has no end-of-file marker (truncated?): " + path);
        collect(th, S); return S;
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
        const Cells& C = cells[g]; uint64_t k = (uint64_t)Cells::cell(C.s, mc) << 32 | Cells::cell(C.e, mec); bool fresh; auto* s = t.exon.find(g, k, fresh);
        if (fresh) s->ok = usable(locate_exon(mc, mec, o.anchor, A.genes[g].ex)); s->n++; return s->ok;
    }
    bool junction_read(int g, long pos, PrepThread& t) const {
        const vector<Cig>& c = t.cig; const Gene& G = A.genes[g]; const Cells& C = cells[g]; bool valid = std::min(c.front().len, c.back().len) >= o.anchor;
        auto& k = t.key; k.clear(); k.push_back((long)g << 1 | valid); long s = pos, e = 0;
        for (size_t i = 0; i < c.size(); i += 2) {
            e = s + c[i].len;
            if (i == 0) { if (o.novelSS) k.push_back(s); else { k.push_back(Cells::cell(C.s, s)); k.push_back(Cells::cell(C.e, e)); } }
            if (i + 1 < c.size()) { k.push_back(e); long r = e + c[i + 1].len; k.push_back(r); s = r; }
            else if (o.novelSS) k.push_back(e); else { k.push_back(Cells::cell(C.s, s)); k.push_back(Cells::cell(C.e, e)); }
        }
        auto ins = t.junc.try_emplace(k); JuncEntry& J = ins.first->second;
        if (ins.second) {
            bool any = false; s = pos;
            for (size_t i = 0; i < c.size(); i += 2) {
                e = s + c[i].len;
                if (i == 0) { long v = o.novelSS ? s : locate_exon(s, e, o.anchor, G.ex).first; J.key.push_back({v, v}); }
                if (i + 1 < c.size()) { long r = e + c[i + 1].len; bool con = locate_novel(e, r, t.tmp, G, o.novelSS, o.mil); J.novel.insert(J.novel.end(), t.tmp.begin(), t.tmp.end()); if (con) { any = true; J.key.push_back({e, r}); } else J.key.push_back({-1, -1}); s = r; }
                else { long v = o.novelSS ? e : locate_exon(s, e, o.anchor, G.ex).fourth; J.key.push_back({v, v}); }
            }
            J.multi = valid && any;
        }
        J.n++; return J.multi || !J.novel.empty();
    }
    void collect(vector<PrepThread>& th, Sample& S) const {
        vector<GeneEvidence> genes(A.genes.size()); for (auto& t : th) for (int i = 0; i < N_OUTCOME; i++) S.outcome[i] += t.outcome[i];
        for (auto& t : th) {
            for (auto& s : t.exon.t) if (s.n && s.ok) {  // any point of the cell pair gives the cell's tetrad
                const Cells& C = cells[s.gene]; uint32_t cs = s.k >> 32, ce = (uint32_t)s.k; long mc = cs ? C.s[cs - 1] : C.s[0] - 1, me = ce ? C.e[ce - 1] : C.e[0] - 1;
                genes[s.gene].exon.push_back({locate_exon(mc, me, o.anchor, A.genes[s.gene].ex), s.n});
            }
            vector<EvidenceTable::Slot>().swap(t.exon.t);
            for (auto& kv : t.junc) { GeneEvidence& E = genes[kv.first[0] >> 1]; JuncEntry& J = kv.second; if (J.multi) E.junc.push_back({std::move(J.key), J.n}); E.novel.insert(E.novel.end(), J.novel.begin(), J.novel.end()); }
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
