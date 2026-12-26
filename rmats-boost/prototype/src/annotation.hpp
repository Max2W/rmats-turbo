#pragma once
#include "common.hpp"
inline uint64_t fnv(const char* p, size_t n, uint64_t h = 1469598103934665603ull) { for (size_t i = 0; i < n; i++) { h ^= (unsigned char)p[i]; h *= 1099511628211ull; } return h; }
inline uint64_t digest(const char* p, size_t n, uint64_t h) {   // 8 bytes at a time: the annotation is over 1 GB of text for human
    h ^= n; for (; n >= 8; p += 8, n -= 8) { uint64_t w; memcpy(&w, p, 8); h = (h ^ w) * 0x9E3779B97F4A7C15ull; h ^= h >> 32; } uint64_t w = 0; memcpy(&w, p, n); h = (h ^ w) * 0x9E3779B97F4A7C15ull; return h ^ (h >> 29);
}
inline string slurp(const string& path) {
    FILE* f = fopen(path.c_str(), "rb"); if (!f) die("cannot open " + path);
    string s; char buf[1 << 16]; size_t n; while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n);
    fclose(f); return s;
}
inline string with_chr(const string& c) { return c.compare(0, 3, "chr") == 0 ? c : "chr" + c; }

inline Annotation read_gtf(const string& path) {
    Annotation A; FILE* in = fopen(path.c_str(), "rb"); if (!in) die("cannot open " + path); char* line = nullptr; size_t cap = 0, lineno = 0; ssize_t len; A.digest = 1;
    std::unordered_map<string, int> idx;   // same container, hash and insertion order as upstream: fixes event IDs
    while ((len = getline(&line, &cap, in)) >= 0) {
        A.digest = digest(line, len, A.digest); const char *a = line, *b = line + len; lineno++;
        while (a < b && isspace((unsigned char)*a)) a++; while (b > a && isspace((unsigned char)b[-1])) b--;
        if (a == b) die("blank line " + std::to_string(lineno) + " in gtf " + path);
        if (*a == '#') continue;
        const char* f[10]; int n = 0; f[n++] = a; for (const char* q = a; q < b && n < 10; q++) if (*q == '\t') f[n++] = q + 1;
        if (n < 9) die("fewer than 9 columns on line " + std::to_string(lineno) + " of gtf " + path);
        const char* attr_end = n > 9 ? f[9] - 1 : b;
        if (f[3] - f[2] - 1 != 4 || memcmp(f[2], "exon", 4)) continue;
        string gid, tid, name = "NA";
        for (const char* q = f[8]; q < attr_end;) {
            const char* s = (const char*)memchr(q, ';', attr_end - q); if (!s) s = attr_end;
            const char *x = q, *y = s; q = s + 1;
            while (x < y && isspace((unsigned char)*x)) x++; while (y > x && isspace((unsigned char)y[-1])) y--;
            const char* sp = (const char*)memchr(x, ' ', y - x); if (y - x < 2 || !sp) continue;
            const char* v = sp + 1; const char* w = (const char*)memchr(v, ' ', y - v); if (!w) w = y;
            size_t kl = sp - x;
            if (kl == 7 && !strncasecmp(x, "gene_id", 7)) gid.assign(v, w);
            else if (kl == 13 && !strncasecmp(x, "transcript_id", 13)) tid.assign(v, w);
            else if (kl == 9 && !strncasecmp(x, "gene_name", 9)) name.assign(v, w);
        }
        if (gid.empty() || tid.empty()) continue;
        Span s(atol(f[3]), atol(f[4]));
        auto it = idx.find(gid); int g;
        if (it == idx.end()) {
            g = A.genes.size(); idx[gid] = g; A.genes.emplace_back(); Gene& G = A.genes.back(); G.id = gid; G.name = name; G.strand = *f[6];
            string c = with_chr(string(f[0], f[1] - 1)); auto ci = A.chrom_id.emplace(c, A.chroms.size()); if (ci.second) A.chroms.push_back(c); G.chrom = ci.first->second;
        } else g = it->second;
        A.genes[g].trans[tid].push_back(s);
    }
    free(line); if (ferror(in)) die("cannot read " + path); fclose(in);
    for (auto& kv : idx) A.order.push_back(kv.second);
    A.bins.resize(A.chroms.size());
    #pragma omp parallel for schedule(dynamic, 256)
    for (size_t g = 0; g < A.genes.size(); g++) {
        Gene& G = A.genes[g];
        for (auto& t : G.trans) { std::sort(t.second.begin(), t.second.end()); G.ex.insert(G.ex.end(), t.second.begin(), t.second.end()); }
        std::sort(G.ex.begin(), G.ex.end()); G.ex.erase(std::unique(G.ex.begin(), G.ex.end()), G.ex.end());
        G.binlo = G.ex.front().first / 1000; G.binhi = G.ex.back().second / 1000;  // upstream uses the last exon's end, not the largest end
    }
    for (int pass = 0; pass < 2; pass++) {   // count, then fill
        for (size_t g = 0; g < A.genes.size(); g++) {
            Gene& G = A.genes[g]; auto& B = A.bins[G.chrom]; if (!pass && (long)B.off.size() < G.binhi + 2) B.off.resize(G.binhi + 2, 0);
            for (long b = G.binlo; b <= G.binhi; b++) { if (pass) B.gene[B.off[b]++] = g; else B.off[b + 1]++; }
        }
        for (auto& B : A.bins) if (!pass) { for (size_t b = 1; b < B.off.size(); b++) B.off[b] += B.off[b - 1]; B.gene.resize(B.off.back()); } else { for (size_t b = B.off.size() - 1; b; b--) B.off[b] = B.off[b - 1]; B.off[0] = 0; }
    }
    return A;
}
