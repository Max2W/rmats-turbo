// The parts that stay in other programs: STAR for FASTQ input, and upstream's R scripts for the paired and DARTS models.
#pragma once
#include "tables.hpp"
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#ifndef R_SCRIPTS
#define R_SCRIPTS "rMATS_R"
#endif
inline string absolute(const string& p) { char* r = realpath(p.c_str(), nullptr); if (!r) die("no such path: " + p); string s = r; free(r); return s; }
inline void run_program(const vector<string>& a, const string& cwd, const string& log) {   // no shell, so file names need no quoting; any failure stops the run
    fflush(nullptr); pid_t c = fork(); if (c < 0) die("cannot start " + a[0]);
    if (!c) { vector<char*> v; for (auto& x : a) v.push_back(const_cast<char*>(x.c_str())); v.push_back(nullptr); int f = open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666); if (f < 0 || dup2(f, 1) < 0 || dup2(f, 2) < 0 || (!cwd.empty() && chdir(cwd.c_str()))) _exit(126); execvp(v[0], v.data()); _exit(127); }
    int st; if (waitpid(c, &st, 0) != c || !WIFEXITED(st) || WEXITSTATUS(st)) die(a[0] + (WIFEXITED(st) && WEXITSTATUS(st) == 127 ? " was not found" : " failed; see " + log));
}
// Same STAR options as rmats.py doSTARMapping. Fills o.bams.
inline void align(Options& o) {
    for (size_t i = 0; i < o.fastq.size(); i++) {
        string d = o.tmp + "/star_" + std::to_string(i < o.n1 ? 1 : 2) + "_" + std::to_string((i < o.n1 ? i : i - o.n1) + 1); if (mkdir(d.c_str(), 0777)) die("cannot create " + d + " (left from an earlier run?)");
        vector<string> a = {"STAR", "--chimSegmentMin", "2", "--outFilterMismatchNmax", "3", "--twopassMode", "Basic"}; if (!o.clip) { a.push_back("--alignEndsType"); a.push_back("EndToEnd"); }
        for (const string& x : {string("--runThreadN"), std::to_string(std::max(4, o.nthread)), string("--outSAMstrandField"), string("intronMotif"), string("--outSAMtype"), string("BAM"), string("SortedByCoordinate"), string("--alignSJDBoverhangMin"), std::to_string(o.star_anchor), string("--alignIntronMax"), string("299999"), string("--genomeDir"), o.star_index, string("--sjdbGTFfile"), o.gtf, string("--outFileNamePrefix"), d + "/", string("--readFilesIn")}) a.push_back(x);
        const string& q = o.fastq[i]; size_t c = q.find(':'); a.push_back(q.substr(0, c)); if (c != string::npos) a.push_back(q.substr(c + 1)); const string& r1 = a[a.size() - (c == string::npos ? 1 : 2)]; if (r1.size() > 3 && !r1.compare(r1.size() - 3, 3, ".gz")) { a.push_back("--readFilesCommand"); a.push_back("zcat"); }
        run_program(a, "", d + "/rmx_star.log"); o.bams.push_back(d + "/Aligned.sortedByCoord.out.bam");
    }
}
// Runs one count table through upstream's R script. Returns PValue and FDR as text, one pair per row.
inline vector<pair<string, string>> r_model(const Options& o, const string& counts, const vector<Row>& rows, size_t n1, size_t n2, const string& work) {
    vector<pair<string, string>> out(rows.size(), {"NA", "NA"}); if (rows.empty()) return out; bool darts = o.model == "darts"; const char* e = getenv("RMATS_R"); string scripts = e ? e : R_SCRIPTS, res = work + "/result.txt"; mkdir(work.c_str(), 0777); unlink(res.c_str()); string dir = absolute(work); res = dir + "/result.txt";
    char cut[40]; snprintf(cut, 40, "%.15g", o.darts_cutoff); string in = absolute(counts), t = std::to_string(o.tstat);
    if (darts) run_program({"Rscript", scripts + "/darts_model.R", in, res, t, cut, n1 > 1 || n2 > 1 ? "true" : "false"}, dir, dir + "/log.txt"); else run_program({"Rscript", scripts + "/paired_model.R", in, t, res}, dir, dir + "/log.txt");
    FILE* f = fopen(res.c_str(), "rb"); if (!f) die("no result from the R model; see " + dir + "/log.txt"); string s; char b[65536]; size_t n; while ((n = fread(b, 1, sizeof b, f)) > 0) s.append(b, n); fclose(f);
    std::unordered_map<string, size_t> at; for (size_t i = 0; i < rows.size(); i++) at[rows[i].id] = i; size_t p = 0, seen = 0; int ci = -1, cp = -1, cf = -1; bool head = true;
    while (p < s.size()) { size_t q = s.find('\n', p); if (q == string::npos) die("truncated result: " + res); vector<string> v; for (size_t a = p;;) { size_t z = std::min(s.find('\t', a), q); v.push_back(s.substr(a, z - a)); if (z == q) break; a = z + 1; } p = q + 1;
        if (head) { for (size_t k = 0; k < v.size(); k++) { if (v[k] == "ID") ci = k; if (v[k] == (darts ? "post_pr" : "PValue")) cp = k; if (v[k] == "FDR" && !darts) cf = k; } if (ci < 0 || cp < 0 || (!darts && cf < 0)) die("unexpected columns in " + res); head = false; continue; }
        if ((int)v.size() <= std::max({ci, cp, cf})) die("short row in " + res); auto w = at.find(v[ci]); if (w == at.end()) die("unknown event in " + res); out[w->second] = {v[cp], darts ? "NA" : v[cf]}; seen++; }
    if (!darts && seen != rows.size()) die("the paired model returned " + std::to_string(seen) + " of " + std::to_string(rows.size()) + " rows"); return out;
}
