// rmx: research prototype of a single-process rMATS-turbo (unpaired model). Not for production use.
#include <unistd.h>
#include "prep.hpp"
#include "events.hpp"
#include "count.hpp"
#include "store.hpp"
#include "external.hpp"
static vector<string> split(const string& s, char d) { vector<string> v; size_t p = 0; for (;;) { size_t q = s.find(d, p); v.push_back(s.substr(p, q - p)); if (q == string::npos) return v; p = q + 1; } }
static string strip(string s) { while (!s.empty() && isspace((unsigned char)s.back())) s.pop_back(); size_t i = 0; while (i < s.size() && isspace((unsigned char)s[i])) i++; return s.substr(i); }
static Options parse(int c, char** v) {
    Options o; string b1, b2, s1, s2; std::map<string, string*> S = {{"--b1", &b1}, {"--b2", &b2}, {"--s1", &s1}, {"--s2", &s2}, {"--bi", &o.star_index}, {"--gtf", &o.gtf}, {"--od", &o.od}, {"--tmp", &o.tmp}, {"--task", &o.task}, {"--fixed-event-set", &o.fixed_events}, {"--count-mode", &o.count_mode}, {"--solver", &o.solver}};
    std::map<string, bool*> B = {{"--variable-read-length", &o.varlen}, {"--novelSS", &o.novelSS}, {"--allow-clipping", &o.clip}, {"--individual-counts", &o.individual}, {"--keep-store", &o.keep_store}}; std::map<string, int*> I = {{"--readLength", &o.read_length}, {"--anchorLength", &o.anchor}, {"--nthread", &o.nthread}, {"--tstat", &o.tstat}, {"--tophatAnchor", &o.star_anchor}};
    for (int i = 1; i < c; i++) { string a = v[i]; if (a == "--statoff") { o.stat = false; continue; } if (a == "--paired-stats" || (a == "--darts-model" && o.model != "paired")) { o.model = a == "--darts-model" ? "darts" : "paired"; continue; } if (a == "--darts-model") continue;   // upstream lets the paired model win
        if (B.count(a)) { *B[a] = true; continue; } if (++i >= c) die("missing value for " + a); string x = v[i];
        if (S.count(a)) *S[a] = x; else if (I.count(a)) *I[a] = atoi(x.c_str()); else if (a == "-t") o.paired = x == "paired"; else if (a == "--libType") o.lib = x == "fr-unstranded" ? 0 : x == "fr-firststrand" ? 1 : x == "fr-secondstrand" ? 2 : (die("bad --libType"), 0); else if (a == "--mil") o.mil = atol(x.c_str()); else if (a == "--mel") o.mel = atol(x.c_str()); else if (a == "--darts-cutoff") o.darts_cutoff = atof(x.c_str()); else if (a == "--imbalance-ratio") { o.imbalance = atof(x.c_str()); if (!(o.imbalance > 0)) die("--imbalance-ratio must be above 0"); } else if (a == "--cstat") o.cutoff = atof(x.c_str()); else die("unknown option " + a); }
    if (o.od.empty() || o.tmp.empty()) die("--od and --tmp are required"); if (!o.tstat) o.tstat = o.nthread;
    if (o.imbalance && !o.individual) die("--imbalance-ratio requires --individual-counts");
    if ((!b1.empty() && !s1.empty()) || (!b2.empty() && !s2.empty())) die("give BAM or FASTQ files for a group, not both"); bool fq = b1.empty() && b2.empty() && !(s1.empty() && s2.empty()); if (!fq && !(s1.empty() && s2.empty())) die("mixing BAM and FASTQ groups is not supported"); if (fq) { if (o.star_index.empty()) die("--bi is required with FASTQ input"); b1 = s1; b2 = s2; }
    for (int k = 0; k < 2; k++) { const string& f = k ? b2 : b1; if (!f.empty()) { string s = strip(slurp(f)); while (!s.empty() && s.back() == ',') s.pop_back(); if (!s.empty()) for (auto& x : split(s, ',')) o.bams.push_back(x); } if (!k) o.n1 = o.bams.size(); }
    if (fq) o.fastq.swap(o.bams); if (o.task != "stat") { if ((o.bams.empty() && o.fastq.empty()) || o.gtf.empty() || o.read_length <= 0) die("--b1/--b2, --gtf and --readLength are required"); std::set<string> u(o.bams.begin(), o.bams.end()); if (u.size() != o.bams.size()) die("a BAM is listed twice"); }
    return o;
}
static vector<vector<int>> pool;   // integer storage referenced by Row
static std::array<const int*, 4> keep(const vector<int>& a) { pool.push_back(a); const int* p = pool.back().data(); return {p, p, p, p}; }
int main(int argc, char** argv) {
    Options o = parse(argc, argv); omp_set_num_threads(o.nthread); mkdir(o.od.c_str(), 0777); mkdir(o.tmp.c_str(), 0777); if (!o.fastq.empty()) { double a = now(); align(o); printf("align: %.4f\n", now() - a); } double t0 = now(), t = t0, first = t0;
    auto lap = [&](const char* n) { double x = now(); printf("%s: %.4f\n", n, x - t); malloc_trim(0); t = x; };
    vector<ClassTables> C(N_CLASS); size_t n1 = o.n1, n2 = o.bams.size() - o.n1; Counts K[N_CLASS]; bool stat = o.stat;
    if (o.task != "stat") {
        Annotation A = read_gtf(o.gtf); lap("gtf"); vector<Sample> S(o.bams.size());
        if (o.task == "prep" || o.task == "both") {
            Prep P(A, o); lap("cells"); string out;
            for (size_t i = 0; i < S.size(); i++) {
                S[i] = P.run(o.bams[i]); if (o.task == "prep" || o.keep_store) { char n[32]; snprintf(n, 32, "/%016lx.rmx", fnv(o.bams[i].data(), o.bams[i].size())); save_store(o.tmp + n, S[i], A, o); } if (o.task == "prep") { S[i].off.clear(); string().swap(S[i].blob); } malloc_trim(0);
                out += o.bams[i] + "\n"; long tot = 0; for (int k = 0; k < N_OUTCOME; k++) { out += string(OUTCOME_NAME[k]) + ": " + std::to_string(S[i].outcome[k]) + "\n"; tot += S[i].outcome[k]; } out += "TOTAL_FOR_BAM: " + std::to_string(tot) + "\n";
            }
            write_file(o.tmp + "/read_outcomes_by_bam.txt", out); lap("prep"); if (o.task == "prep") return 0;
        } else {
            vector<string> f = list_stores(o.tmp); std::map<string, int> want; for (size_t i = 0; i < o.bams.size(); i++) want[o.bams[i]] = i; vector<Sample> L(f.size()); vector<int> got(S.size());
            #pragma omp parallel for schedule(dynamic, 1)
            for (size_t i = 0; i < f.size(); i++) L[i] = load_store(f[i], A, o);
            for (auto& s : L) { auto w = want.find(s.bam); if (w == want.end()) die("store for a BAM that is not in the input: " + s.bam); if (got[w->second]++) die("two stores for " + s.bam); S[w->second] = std::move(s); }
            for (size_t i = 0; i < S.size(); i++) if (!got[i]) die("no evidence store for " + o.bams[i]); lap("load");
        }
        EventSet E; Lengths Ln(o);
        if (o.fixed_events.empty()) E = find_events(A, S, o);
        else { std::unordered_map<string, int> gi; for (size_t g = 0; g < A.genes.size(); g++) gi[A.genes[g].id] = g;
            for (int c = 0; c < N_CLASS; c++) { auto ln = split(slurp(o.fixed_events + "/fromGTF." + CLASS_NAME[c] + ".txt"), '\n'); if (ln[0] != BASE + COORDS[c]) die("unexpected header in fixed event set"); for (size_t i = 1; i < ln.size(); i++) { if (ln[i].empty()) continue; auto f = split(ln[i], '\t'); if ((int)f.size() != 5 + N_COORD[c]) die("bad row in fixed event set"); Event e{}; auto g = gi.find(f[1]); e.gene = g == gi.end() ? -1 : g->second; for (int k = 0; k < N_COORD[c]; k++) e.c[k] = atol(f[5 + k].c_str()); set_lengths(e, c, f[4][0], Ln); E.ev[c].push_back(e); E.orig_id[c].push_back(ln[i]); } } }
        lap("events"); CountStats cs; count_events(E, S, o, K, &cs); printf("evidence_keys: %ld\nsample_evidence_keys: %ld\nevent_key_pairs: %ld\nevent_key_hits: %ld\n", cs.keys, cs.sample_keys, cs.pairs, cs.hits); lap("count");
        if (getenv("RMX_KEYS")) { long ex = 0, ju = 0, no = 0, by = S[0].blob.size(); for (size_t g = 0; g < A.genes.size(); g++) { auto E = decode(S[0], g); ex += E.exon.size(); ju += E.junc.size(); no += E.novel.size(); } printf("sample0_keys: exon %ld junction %ld novel %ld bytes %ld used_reads %ld\n", ex, ju, no, by, (long)S[0].outcome[USED]); }
        S.clear(); bool filter = stat && n1 && n2; if (stat && !filter) stat = false;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int c = 0; c < N_CLASS; c++) {
            const string cn = CLASS_NAME[c]; string all = BASE + COORDS[c] + "\n", nj = all, ns = all, raw[2] = {RAW + "\n", RAW + "\n"}, parts = string("ID\t") + PARTS[c] + "\n"; C[c].has_parts = o.individual;
            for (size_t i = 0; i < E.ev[c].size(); i++) {
                const Event& e = E.ev[c][i]; string id = std::to_string(i), line; char strand;
                if (o.fixed_events.empty()) { const Gene& g = A.genes[e.gene]; strand = g.strand; line = id + "\t" + g.id + "\t" + g.name + "\t" + A.chroms[g.chrom] + "\t" + strand; for (int k = 0; k < N_COORD[c]; k++) line += "\t" + std::to_string(e.c[k]); }
                else { line = E.orig_id[c][i]; auto f = split(line, '\t'); id = f[0]; strand = f[4][0]; }
                all += line + "\n"; if (e.novel_site) ns += line + "\n"; else if (e.novel_junction) nj += line + "\n"; C[c].def[id] = line;
                bool sw = c == MXE && strand != '+'; const int in[4] = {e.inc, e.skp, e.incx, e.skpx};   // minus-strand MXE reports the downstream-in-genome exon as the first form
                string p; if (o.individual) { for (int k = 0; k < N_PART[c]; k++) { if (k) p += '\t'; join(p, K[c].row(i, 4 + (sw ? (k + 3) % 6 : k)), n1 + n2); } parts += id + "\t" + p + "\n"; C[c].part[id] = p; } bool drop = o.imbalance && imbalanced(p, c, o.imbalance);
                for (int j = 0; j < 2; j++) { const int *I = K[c].row(i, 2 * j + sw), *Sk = K[c].row(i, 2 * j + !sw); Row r{id, I, Sk, I + n1, Sk + n1, in[2 * j], in[2 * j + 1]}; if (drop || (filter && !testable(r, n1, n2))) continue; raw[j] += raw_text(r, n1, n2) + "\n"; C[c].rows[j].push_back(r); }
            }
            write_file(o.od + "/fromGTF." + cn + ".txt", all); if (o.fixed_events.empty()) { write_file(o.od + "/fromGTF.novelJunction." + cn + ".txt", nj); write_file(o.od + "/fromGTF.novelSpliceSite." + cn + ".txt", ns); }
            write_file(o.od + "/JC.raw.input." + cn + ".txt", raw[0]); write_file(o.od + "/JCEC.raw.input." + cn + ".txt", raw[1]); if (o.individual) write_file(o.od + "/individualCounts." + cn + ".txt", parts);
        }
        lap("write");
    } else {   // statistics on existing count files
        n1 = n2 = 0; size_t nr = 0; vector<vector<string>> L(2 * N_CLASS); for (int k = 0; k < 2 * N_CLASS; k++) { L[k] = split(slurp(o.od + "/" + (k % 2 ? "JCEC" : "JC") + ".raw.input." + CLASS_NAME[k / 2] + ".txt"), '\n'); nr += L[k].size(); } pool.reserve(nr * 4);
        for (int c = 0; c < N_CLASS; c++) { string f = o.od + "/individualCounts." + CLASS_NAME[c] + ".txt"; if (access(f.c_str(), R_OK)) continue; C[c].has_parts = true; auto d = split(slurp(f), '\n'); for (size_t i = 1; i < d.size(); i++) if (!d[i].empty()) { size_t t = d[i].find('\t'); C[c].part[d[i].substr(0, t)] = d[i].substr(t + 1); } }
        if (o.imbalance) for (auto& c : C) if (!c.has_parts) die("--imbalance-ratio needs the individualCounts files");
        auto ints = [&](const string& s) { vector<int> v; if (!s.empty()) for (auto& x : split(s, ',')) v.push_back(atoi(x.c_str())); return v; };
        for (int k = 0; k < 2 * N_CLASS; k++) for (size_t i = 1; i < L[k].size(); i++) { if (L[k][i].empty()) continue; auto f = split(L[k][i], '\t'); if (f.size() != 7) die("corrupted read count file"); vector<int> a = ints(f[1]), b = ints(f[2]), c = ints(f[3]), d = ints(f[4]); if (n1 + n2 == 0) { n1 = a.size(); n2 = c.size(); } if (a.size() != n1 || b.size() != n1 || c.size() != n2 || d.size() != n2) die("rows with different replicate numbers"); Row r{f[0], keep(a)[0], keep(b)[0], keep(c)[0], keep(d)[0], atoi(f[5].c_str()), atoi(f[6].c_str())}; if ((!n1 || !n2 || !o.stat || testable(r, n1, n2)) && !(o.imbalance && imbalanced(C[k / 2].part.at(r.id), k / 2, o.imbalance))) C[k / 2].rows[k % 2].push_back(r); }
        if (!n1 || !n2) stat = false;
        for (int k = 0; k < 2 * N_CLASS; k++) if (C[k / 2].rows[k % 2].size() + 1 < L[k].size() - (L[k].back().empty() ? 1 : 0)) {   // upstream also leaves only testable rows in its count files
            string f = o.od + "/" + (k % 2 ? "JCEC" : "JC") + ".raw.input." + CLASS_NAME[k / 2] + ".txt", s = L[k][0] + "\n"; for (auto& r : C[k / 2].rows[k % 2]) s += raw_text(r, n1, n2) + "\n"; write_file(f + ".partial", s); if (rename((f + ".partial").c_str(), f.c_str())) die("cannot rename " + f);
        }
        for (int c = 0; c < N_CLASS; c++) { auto d = split(slurp(o.od + "/fromGTF." + CLASS_NAME[c] + ".txt"), '\n'); for (size_t i = 1; i < d.size(); i++) if (!d[i].empty()) C[c].def[d[i].substr(0, d[i].find('\t'))] = d[i]; }
        lap("read_counts");
    }
    long fits = 0; double tf = 0; vector<TextStats> ext; bool use_r = stat && o.model != "unpaired";
    if (use_r) { if (o.model == "paired" && n1 != n2) die("the paired model needs the same number of samples in both groups"); for (int k = 0; k < 2 * N_CLASS; k++) ext.push_back(r_model(o, o.od + "/" + (k % 2 ? "JCEC" : "JC") + ".raw.input." + CLASS_NAME[k / 2] + ".txt", C[k / 2].rows[k % 2], n1, n2, o.tmp + "/r_" + CLASS_NAME[k / 2] + (k % 2 ? "_JCEC" : "_JC"))); lap("r_model"); }
    write_results(C, n1, n2, o, stat, use_r ? &ext : nullptr, fits, tf); long rows = 0; for (auto& c : C) rows += c.rows[0].size() + c.rows[1].size(); printf("tested_rows: %ld\ndistinct_fits: %ld\nfit: %.4f\n", rows, fits, tf); lap("stat_and_tables"); printf("total: %.4f\n", now() - first); return 0;
}
