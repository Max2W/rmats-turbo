// Output tables, text-compatible with upstream (including Python's float formatting).
#pragma once
#include "stats.hpp"
#include "annotation.hpp"
#include <charconv>
#include <sys/stat.h>
static const char* const COORDS[N_CLASS] = {"exonStart_0base\texonEnd\tupstreamES\tupstreamEE\tdownstreamES\tdownstreamEE", "1stExonStart_0base\t1stExonEnd\t2ndExonStart_0base\t2ndExonEnd\tupstreamES\tupstreamEE\tdownstreamES\tdownstreamEE",
    "longExonStart_0base\tlongExonEnd\tshortES\tshortEE\tflankingES\tflankingEE", "longExonStart_0base\tlongExonEnd\tshortES\tshortEE\tflankingES\tflankingEE", "riExonStart_0base\triExonEnd\tupstreamES\tupstreamEE\tdownstreamES\tdownstreamEE"};
static const char* const PARTS[N_CLASS] = {"upstream_to_target_count\ttarget_to_downstream_count\ttarget_count\tupstream_to_downstream_count", "upstream_to_first_count\tfirst_to_downstream_count\tfirst_count\tupstream_to_second_count\tsecond_to_downstream_count\tsecond_count",
    "across_short_boundary_count\tlong_to_flanking_count\texclusive_to_long_count\tshort_to_flanking_count", "across_short_boundary_count\tlong_to_flanking_count\texclusive_to_long_count\tshort_to_flanking_count", "upstream_to_intron_count\tintron_to_downstream_count\tintron_count\tupstream_to_downstream_count"};
static const string BASE = "ID\tGeneID\tgeneSymbol\tchr\tstrand\t", RAW = "ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen";
inline void write_file(const string& p, const string& s) { FILE* f = fopen(p.c_str(), "wb"); if (!f || fwrite(s.data(), 1, s.size(), f) != s.size() || fclose(f)) die("cannot write " + p); }
inline string py_float(double x) {   // repr(float)
    char b[40]; auto r = std::to_chars(b, b + 40, x, std::chars_format::scientific); string s(b, r.ptr); size_t e = s.find('e'); int ex = atoi(&s[e + 1]); if (ex < -4 || ex >= 16) return s;
    r = std::to_chars(b, b + 40, x, std::chars_format::fixed); s.assign(b, r.ptr); if (s.find('.') == string::npos) s += ".0"; return s;
}
inline double round3(double x) { char b[64]; snprintf(b, 64, "%.3f", x); return strtod(b, nullptr); }
struct Row { string id; const int *i1, *s1, *i2, *s2; int li, ls; };   // one line of <JC|JCEC>.raw.input
inline void join(string& o, const int* v, size_t n) { char b[16]; for (size_t i = 0; i < n; i++) { if (i) o += ','; o.append(b, std::to_chars(b, b + 16, v[i]).ptr); } }
inline string raw_text(const Row& r, size_t n1, size_t n2) { string o = r.id + "\t"; join(o, r.i1, n1); o += '\t'; join(o, r.s1, n1); o += '\t'; join(o, r.i2, n2); o += '\t'; join(o, r.s2, n2); o += "\t" + std::to_string(r.li) + "\t" + std::to_string(r.ls); return o; }
inline bool testable(const Row& r, size_t n1, size_t n2) { long a = 0, b = 0, c = 0, d = 0; for (size_t k = 0; k < n1; k++) { a += r.i1[k]; b += r.s1[k]; } for (size_t k = 0; k < n2; k++) { c += r.i2[k]; d += r.s2[k]; } return a + b > 0 && c + d > 0 && (a || c) && (b || d) && r.li && r.ls; }
inline string levels(const int* i, const int* s, size_t n, int li, int ls, double& sum, int& cnt) { string o; sum = 0; cnt = 0; for (size_t k = 0; k < n; k++) { if (k) o += ','; if (i[k] + s[k] == 0) { o += "NA"; continue; } double v = round3((double)i[k] / li / ((double)i[k] / li + (double)s[k] / ls)); o += py_float(v); sum += v; cnt++; } return o; }
// --imbalance-ratio: drop events whose two junctions into the same exon form have very different totals (a zero counts as imbalanced)
inline bool imbalanced(const string& part, int c, double ratio) {
    if (ratio == 0) return false; double v[6] = {0}; int k = 0; const char* p = part.c_str(); while (k < N_PART[c]) { char* e; v[k] += strtod(p, &e); if (*e == '\t') k++; else if (*e != ',') break; p = e + 1; }
    auto off = [&](double a, double b) { double r = a == 0 || b == 0 ? 0 : a / b; return r > ratio || r < 1 / ratio; }; return off(v[0], v[1]) || (c == MXE && off(v[3], v[4]));
}
struct Tested { vector<string> p, fdr, il1, il2, diff; long total = 0, sig = 0, up = 0, down = 0; };
struct Job { const vector<Row>* rows; vector<double> p; };
// All tables of the run are tested in one parallel loop; rows with identical input are fitted once.
inline void run_tests(vector<Job>& jobs, size_t n1, size_t n2, const Options& o, long& fits) {
    struct Ref { int j; size_t r; }; vector<Ref> uniq; std::unordered_map<string, size_t> seen; vector<vector<size_t>> slot(jobs.size());
    for (size_t j = 0; j < jobs.size(); j++) for (size_t r = 0; r < jobs[j].rows->size(); r++) { const Row& w = (*jobs[j].rows)[r]; string k; for (auto& x : {pair<const int*, size_t>{w.i1, n1}, {w.s1, n1}, {w.i2, n2}, {w.s2, n2}, {&w.li, 1}, {&w.ls, 1}}) k.append((const char*)x.first, x.second * 4); auto it = seen.emplace(k, uniq.size()); if (it.second) uniq.push_back({(int)j, r}); slot[j].push_back(it.first->second); }
    vector<double> p(uniq.size());
    #pragma omp parallel for schedule(dynamic, 32) num_threads(o.tstat)
    for (size_t i = 0; i < uniq.size(); i++) { const Row& w = (*jobs[uniq[i].j].rows)[uniq[i].r]; p[i] = p_value(o, w.i1, w.s1, n1, w.i2, w.s2, n2, w.li, w.ls); }
    fits = uniq.size(); for (size_t j = 0; j < jobs.size(); j++) for (size_t s : slot[j]) jobs[j].p.push_back(p[s]);
}
typedef vector<pair<string, string>> TextStats;
inline Tested finish(const vector<Row>& rows, const vector<double>* pv, const TextStats* ext, size_t n1, size_t n2) {
    Tested T; size_t n = rows.size(); T.total = n; vector<double> p(n), q(n);
    if (pv) {
        for (size_t i = 0; i < n; i++) { char b[40]; snprintf(b, 40, "%.12g", (*pv)[i]); T.p.push_back(b); p[i] = strtod(b, nullptr); }   // FDR is computed from the printed value
        vector<size_t> ord(n); for (size_t i = 0; i < n; i++) ord[i] = i; std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return p[a] > p[b]; });
        double m = 0; for (size_t i = 0; i < n; i++) { double v = p[ord[i]] * (double)n / (double)(n - i); m = i && m < v ? m : v; q[ord[i]] = std::min(m, 1.0); }
        for (double x : q) T.fdr.push_back(py_float(x));
    } else if (ext) { for (size_t i = 0; i < n; i++) { T.p.push_back((*ext)[i].first); T.fdr.push_back((*ext)[i].second); char* e; q[i] = strtod(T.fdr[i].c_str(), &e); if (T.fdr[i] == "NA") q[i] = NAN; } }
    else { T.p.assign(n, "NA"); T.fdr.assign(n, "NA"); }
    for (size_t i = 0; i < n; i++) { const Row& r = rows[i]; double a, b; int ca, cb; T.il1.push_back(levels(r.i1, r.s1, n1, r.li, r.ls, a, ca)); T.il2.push_back(levels(r.i2, r.s2, n2, r.li, r.ls, b, cb)); double d = 0; if (ca && cb) { d = round3(a / ca - b / cb); T.diff.push_back(py_float(d)); } else T.diff.push_back("NA");
        if ((pv || ext) && ca && cb && q[i] <= .05) { T.sig++; (d > 0 ? T.up : T.down)++; } }
    return T;
}
// def[id] = fromGTF line; part[id] = individual count columns (or null)
struct ClassTables { vector<Row> rows[2]; std::unordered_map<string, string> def, part; bool has_parts = false; };
inline void write_results(vector<ClassTables>& C, size_t n1, size_t n2, const Options& o, bool stat, const vector<TextStats>* ext, long& fits, double& t_fit) {
    vector<Job> jobs; for (auto& c : C) for (auto& r : c.rows) jobs.push_back({&r, {}}); double t0 = now(); if (stat && !ext) run_tests(jobs, n1, n2, o, fits); t_fit = now() - t0; Tested T[N_CLASS][2];
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < 2 * N_CLASS; k++) {
        int c = k / 2, j = k % 2; auto& R = C[c].rows[j]; Tested& t = T[c][j]; t = finish(R, stat && !ext ? &jobs[k].p : nullptr, stat && ext ? &(*ext)[k] : nullptr, n1, n2);
        string s = BASE + COORDS[c] + "\t" + RAW + "\tPValue\tFDR\tIncLevel1\tIncLevel2\tIncLevelDifference"; if (C[c].has_parts) s += string("\t") + PARTS[c]; s += '\n';
        for (size_t i = 0; i < R.size(); i++) { auto d = C[c].def.find(R[i].id); if (d == C[c].def.end()) die("event " + R[i].id + " has counts but no definition"); s += d->second; for (const string& x : {raw_text(R[i], n1, n2), t.p[i], t.fdr[i], t.il1[i], t.il2[i], t.diff[i]}) { s += '\t'; s += x; } if (C[c].has_parts) { s += '\t'; s += C[c].part.at(R[i].id); } s += '\n'; }
        write_file(o.od + "/" + CLASS_NAME[c] + ".MATS." + (j ? "JCEC" : "JC") + ".txt", s);
    }
    string s = "EventType\tEventTypeDescription\tTotalEventsJC\tTotalEventsJCEC\tSignificantEventsJC\tSigEventsJCSample1HigherInclusion\tSigEventsJCSample2HigherInclusion\tSignificantEventsJCEC\tSigEventsJCECSample1HigherInclusion\tSigEventsJCECSample2HigherInclusion\n";
    const pair<int, const char*> D[] = {{SE, "skipped exon"}, {A5SS, "alternative 5' splice sites"}, {A3SS, "alternative 3' splice sites"}, {MXE, "mutually exclusive exons"}, {RI, "retained intron"}};
    for (auto& d : D) { s += string(CLASS_NAME[d.first]) + "\t" + d.second + "\t" + std::to_string(T[d.first][0].total) + "\t" + std::to_string(T[d.first][1].total); for (auto& t : T[d.first]) s += "\t" + std::to_string(t.sig) + "\t" + std::to_string(t.up) + "\t" + std::to_string(t.down); s += '\n'; }
    write_file(o.od + "/summary.txt", s);
}
