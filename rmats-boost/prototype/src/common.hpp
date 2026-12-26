// Shared types. "exon index" always means position in the gene's sorted unique exon list.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <malloc.h>
#include <omp.h>
using std::string; using std::vector; using std::pair;
typedef pair<long, long> Span;
struct Triad { long left, mid, right; bool operator<(const Triad& t) const { return std::tie(left, mid, right) < std::tie(t.left, t.mid, t.right); } bool operator==(const Triad& t) const { return left == t.left && mid == t.mid && right == t.right; } };
struct Tetrad { long first, second, third, fourth; bool operator<(const Tetrad& t) const { return std::tie(first, second, third, fourth) < std::tie(t.first, t.second, t.third, t.fourth); } bool operator==(const Tetrad& t) const { return !(*this < t) && !(t < *this); } };
[[noreturn]] inline void die(const string& m) { fprintf(stderr, "ERROR: %s\n", m.c_str()); exit(1); }
inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Options {
    vector<string> bams; size_t n1 = 0;
    string gtf, od, tmp, task = "both", fixed_events, count_mode = "matrix", solver = "scalar";
    bool paired = true, varlen = false, novelSS = false, clip = false, stat = true, individual = false, keep_store = false;
    string model = "unpaired", star_index; double darts_cutoff = .05, imbalance = 0; int star_anchor = 1; vector<string> fastq;   // fastq: "r1" or "r1:r2" per sample, group 1 first
    int read_length = 0, anchor = 1, lib = 0, nthread = 1, tstat = 0; long mil = 50, mel = 500; double cutoff = 1e-4;
};

struct Gene {
    string id, name; int chrom; char strand;
    std::unordered_map<string, vector<Span>> trans;   // iteration order matters only for --novelSS
    vector<Span> ex;                                  // sorted unique exons
    long binlo, binhi;                                // 1 kb bins the gene is findable from
    long index_of(const Span& s) const { auto i = std::lower_bound(ex.begin(), ex.end(), s); return i != ex.end() && *i == s ? i - ex.begin() : -1; }
};
struct Annotation {
    vector<Gene> genes;                   // in order of first appearance
    vector<int> order;                    // gene visiting order used for event IDs (hash order, as upstream)
    vector<string> chroms; std::unordered_map<string, int> chrom_id;
    struct Bins { vector<uint32_t> off; vector<int> gene; size_t size() const { return off.size() - 1; } }; vector<Bins> bins;   // per chromosome: 1 kb bin -> genes
    uint64_t digest = 0;
};
typedef vector<Span> Junction;            // (start,start), (donor,acceptor)..., (end,end)
struct GeneEvidence { vector<pair<Tetrad, int>> exon; vector<pair<Junction, int>> junc; vector<Triad> novel; };
enum { USED, NOT_PAIRED, NOT_NH_1, NOT_EXPECTED_CIGAR, NOT_EXPECTED_READ_LENGTH, NOT_EXPECTED_STRAND, EXON_NOT_MATCHED, JUNCTION_NOT_MATCHED, CLIPPED, N_OUTCOME };
static const char* const OUTCOME_NAME[N_OUTCOME] = {"USED", "NOT_PAIRED", "NOT_NH_1", "NOT_EXPECTED_CIGAR", "NOT_EXPECTED_READ_LENGTH", "NOT_EXPECTED_STRAND", "EXON_NOT_MATCHED_TO_ANNOTATION", "JUNCTION_NOT_MATCHED_TO_ANNOTATION", "CLIPPED"};
struct Sample { string bam; long size = 0, mtime = 0; vector<size_t> off; string blob; int64_t outcome[N_OUTCOME] = {0}; };   // blob[off[g], off[g+1]) holds gene g, see evidence.hpp

enum { SE, MXE, A3SS, A5SS, RI, N_CLASS };
static const char* const CLASS_NAME[N_CLASS] = {"SE", "MXE", "A3SS", "A5SS", "RI"};
static const int N_COORD[N_CLASS] = {6, 8, 6, 6, 6};
static const int N_PART[N_CLASS] = {4, 6, 4, 4, 4};
struct Event { int gene; long c[8]; int inc, skp, incx, skpx; bool novel_junction, novel_site; };
struct EventSet { vector<Event> ev[N_CLASS]; vector<string> orig_id[N_CLASS]; };
