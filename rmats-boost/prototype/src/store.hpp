// Versioned per-sample evidence store: text manifest + compressed payload (evidence.hpp records) + checksums.
#pragma once
#include "annotation.hpp"
#include "evidence.hpp"
#include <dirent.h>
#include <libdeflate.h>
#include <sys/stat.h>
static const char* const STORE_MAGIC = "RMXSTORE\t2\n";
inline string prep_settings(const Options& o) {
    char x[200]; snprintf(x, 200, "len=%d,anchor=%d,paired=%d,lib=%d,varlen=%d,clip=%d,novelSS=%d,mil=%ld", o.read_length, o.anchor, o.paired, o.lib, o.varlen, o.clip, o.novelSS, o.novelSS ? o.mil : 0); return x;
}
inline void save_store(const string& path, const Sample& S, const Annotation& A, const Options& o) {
    Writer w; for (size_t g = 0; g + 1 < S.off.size(); g++) w.u(S.off[g + 1] - S.off[g]); w.b += S.blob;
    libdeflate_compressor* c = libdeflate_alloc_compressor(3); string z(libdeflate_deflate_compress_bound(c, w.b.size()), 0);
    z.resize(libdeflate_deflate_compress(c, w.b.data(), w.b.size(), &z[0], z.size())); libdeflate_free_compressor(c);
    string h = STORE_MAGIC; auto put = [&](const char* k, const string& v) { h += string(k) + "\t" + v + "\n"; };
    put("bam", S.bam); put("bam_size", std::to_string(S.size)); put("bam_mtime", std::to_string(S.mtime)); put("annotation", std::to_string(A.digest)); put("settings", prep_settings(o));
    string oc; for (int i = 0; i < N_OUTCOME; i++) oc += (i ? "," : "") + std::to_string(S.outcome[i]); put("outcomes", oc);
    put("payload", std::to_string(w.b.size()) + "\t" + std::to_string(z.size()) + "\t" + std::to_string(libdeflate_crc32(0, z.data(), z.size()))); put("manifest_crc", std::to_string(libdeflate_crc32(0, h.data(), h.size())));
    h += "\n" + z; string t = path + ".partial"; FILE* f = fopen(t.c_str(), "wb");
    if (!f || fwrite(h.data(), 1, h.size(), f) != h.size() || fclose(f)) die("cannot write " + path); if (rename(t.c_str(), path.c_str())) die("cannot rename " + t);
}
inline Sample load_store(const string& path, const Annotation& A, const Options& o) {
    string d = slurp(path); size_t e = d.find("\n\n"), cl = d.rfind("manifest_crc\t", e); if (d.compare(0, strlen(STORE_MAGIC), STORE_MAGIC) || e == string::npos) die("not a version 2 evidence store: " + path);
    if (cl == string::npos || strtoul(&d[cl + 13], 0, 10) != libdeflate_crc32(0, d.data(), cl)) die("damaged manifest: " + path);
    std::map<string, string> m; for (size_t p = 0; p < cl;) { size_t q = d.find('\n', p), t = d.find('\t', p); m[d.substr(p, t - p)] = d.substr(t + 1, q - t - 1); p = q + 1; }
    if (m["annotation"] != std::to_string(A.digest)) die(path + " was prepared with a different GTF");
    if (m["settings"] != prep_settings(o)) die(path + " was prepared with other settings: " + m["settings"] + " (now " + prep_settings(o) + ")");
    size_t rn = 0, zn = 0; unsigned long crc = 0; sscanf(m["payload"].c_str(), "%zu\t%zu\t%lu", &rn, &zn, &crc);
    if (d.size() - e - 2 != zn || libdeflate_crc32(0, &d[e + 2], zn) != crc) die("damaged or truncated payload: " + path);
    string b(rn, 0); auto* dz = libdeflate_alloc_decompressor(); if (libdeflate_deflate_decompress(dz, &d[e + 2], zn, &b[0], rn, nullptr)) die("damaged payload: " + path); libdeflate_free_decompressor(dz);
    Sample S; S.bam = m["bam"]; S.size = atol(m["bam_size"].c_str()); S.mtime = atol(m["bam_mtime"].c_str()); const char* p = m["outcomes"].c_str(); for (int i = 0; i < N_OUTCOME; i++) { S.outcome[i] = strtoll(p, (char**)&p, 10); p++; }
    struct stat st; if (!stat(S.bam.c_str(), &st) && ((long)st.st_size != S.size || (long)st.st_mtime != S.mtime)) die("BAM changed since its evidence store was written: " + S.bam);   // the BAM may be absent on a post node
    Reader r{b.data(), b.data() + b.size()}; S.off.assign(1, 0); for (size_t g = 0; g < A.genes.size(); g++) S.off.push_back(S.off.back() + r.u());
    if (S.off.back() != (size_t)(r.e - r.p)) die("gene index does not match the payload: " + path); S.blob.assign(r.p, r.e); return S;
}
inline vector<string> list_stores(const string& dir) {
    vector<string> v; DIR* d = opendir(dir.c_str()); if (!d) die("cannot read " + dir);
    while (dirent* e = readdir(d)) { string n = e->d_name; if (n.size() > 4 && n.compare(n.size() - 4, 4, ".rmx") == 0) v.push_back(dir + "/" + n); } closedir(d); std::sort(v.begin(), v.end()); return v;
}
