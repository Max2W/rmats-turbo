// Multithreaded extraction of splicing evidence from a BAM file.
//
// This produces exactly what parse_bam() in rmatspipeline.pyx produces, but
// faster:
//  * All threads work on the same BAM. The file is processed in chunks and
//    each chunk moves through the steps read -> inflate -> split -> count.
//    Reading and splitting (finding where records start) are serial, so they
//    overlap with the parallel steps of the neighboring chunks.
//  * Only the fields that are needed are decoded from each BAM record.
//  * locate_exon() and locate_multi() are called once per distinct piece of
//    evidence rather than once per read (see Breakpoints).
//  * Damaged files are reported as errors instead of being silently cut short.
//
// The rules for matching reads to genes are not repeated here. They stay in
// rmatspipeline.pyx and are passed in as function pointers.
#ifndef RMATS_BAM_READER
#define RMATS_BAM_READER

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <map>
#include <memory>
#include <mutex>
#include <new>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <zlib.h>
#ifdef RMATS_USE_LIBDEFLATE
#include <libdeflate.h>
#endif

#include "api/BamAux.h"
#include "tcx.h"

namespace rmats {

// The order must match the READ_* values in rmatspipeline.pyx
enum ReadOutcome {
    OUTCOME_USED,
    OUTCOME_NOT_PAIRED,
    OUTCOME_NOT_NH_1,
    OUTCOME_NOT_EXPECTED_CIGAR,
    OUTCOME_NOT_EXPECTED_READ_LENGTH,
    OUTCOME_NOT_EXPECTED_STRAND,
    OUTCOME_EXON_NOT_MATCHED,
    OUTCOME_JUNCTION_NOT_MATCHED,
    OUTCOME_CLIPPED,
    OUTCOME_COUNT
};

typedef std::unordered_map<std::string, Gene> GenesById;
typedef std::unordered_map<std::string, SupInfo> SupInfoById;
typedef std::unordered_map<std::string, std::vector<Triad> > NovelJunctions;
typedef std::unordered_map<std::string, std::map<Tetrad, int> > ExonCounts;
typedef std::unordered_map<std::string, std::map<std::string, int> > MultiCounts;

typedef bool (*LocateExonFunc)(long mc, long mec, int& rl_jl, Tetrad& tetrad,
                               Gene& gene);
typedef void (*LocateMultiFunc)(long& mc, std::vector<BamTools::CigarOp>& cigars,
                                int& rl_jl, std::set<Triad>& ntx,
                                std::string& multiread, Gene& gene, char* numstr,
                                bool& valid, bool& novel_ss, long& mil, long& mel);

struct BamReaderOptions {
    bool is_paired;
    int anchor_length;
    int read_length;
    bool variable_read_length;
    int library_type;  // 0: unstranded, 1: fr-firststrand, 2: fr-secondstrand
    bool novel_ss;
    long min_intron_length;
    long max_exon_length;
    bool allow_clipping;
    LocateExonFunc locate_exon;
    LocateMultiFunc locate_multi;
};

namespace bam_reader_detail {

template <class T>
inline T load(const uint8_t* p) {
    T value;
    std::memcpy(&value, p, sizeof(T));
    return value;
}

inline uint64_t mix_bits(uint64_t x) {
    x ^= x >> 31;
    x *= 0x9E3779B97F4A7C15ull;
    return x ^ (x >> 29);
}

// Decompresses single BGZF blocks. libdeflate is used if it was found by
// setup.py. It is about twice as fast as zlib.
class Inflater {
public:
#ifdef RMATS_USE_LIBDEFLATE
    Inflater() : state_(libdeflate_alloc_decompressor()) {
        if (!state_) {
            throw std::bad_alloc();
        }
    }
    ~Inflater() { libdeflate_free_decompressor(state_); }

    bool inflate_block(const uint8_t* in, size_t in_size, uint8_t* out,
                       size_t out_size, uint32_t crc) {
        // Requires that the output is exactly out_size
        return (libdeflate_deflate_decompress(state_, in, in_size, out, out_size,
                                              NULL) == LIBDEFLATE_SUCCESS)
               && libdeflate_crc32(0, out, out_size) == crc;
    }

private:
    libdeflate_decompressor* state_;
#else
    Inflater() {
        std::memset(&state_, 0, sizeof(state_));
        if (inflateInit2(&state_, -15) != Z_OK) {
            throw std::bad_alloc();
        }
    }
    ~Inflater() { inflateEnd(&state_); }

    bool inflate_block(const uint8_t* in, size_t in_size, uint8_t* out,
                       size_t out_size, uint32_t crc) {
        if (inflateReset(&state_) != Z_OK) {
            return false;
        }
        state_.next_in = const_cast<Bytef*>(in);
        state_.avail_in = in_size;
        state_.next_out = out;
        state_.avail_out = out_size;
        return inflate(&state_, Z_FINISH) == Z_STREAM_END
               && state_.total_out == out_size
               && crc32(crc32(0, NULL, 0), out, out_size) == crc;
    }

private:
    z_stream state_;
#endif
    Inflater(const Inflater&);
    Inflater& operator=(const Inflater&);
};

// All the coordinates where the result of locate_exon() can change as the
// start or the end of an aligned block moves. locate_exon() only compares the
// start (and separately the end) with values derived from the exon
// boundaries. For two blocks where no breakpoint separates the starts and no
// breakpoint separates the ends, all of those comparisons have the same
// outcome and locate_exon() has the same result. That makes the pair of
// interval indices a lossless key for counting reads.
struct Breakpoints {
    std::vector<int> starts;
    std::vector<int> ends;

    void build(const std::vector<std::pair<long, long> >& exons, int anchor) {
        for (size_t i = 0; i < exons.size(); ++i) {
            const long boundaries[2] = {exons[i].first - 1, exons[i].second};
            for (int b = 0; b < 2; ++b) {
                // Each compared value v splits the line into <v, ==v, >v
                for (int offset = 0; offset < 2; ++offset) {
                    const long v = boundaries[b] + offset;
                    starts.push_back(v);
                    starts.push_back(v - anchor + 1);
                    ends.push_back(v);
                    ends.push_back(v + anchor);
                }
            }
        }
        sort_unique(&starts);
        sort_unique(&ends);
    }

    static uint32_t interval(const std::vector<int>& points, long coord) {
        return std::upper_bound(points.begin(), points.end(), coord)
               - points.begin();
    }

    // Any coordinate in the interval can stand for all the others.
    static long coord_in_interval(const std::vector<int>& points,
                                  uint32_t interval) {
        return interval == 0 ? static_cast<long>(points[0]) - 1
                             : points[interval - 1];
    }

private:
    static void sort_unique(std::vector<int>* v) {
        std::sort(v->begin(), v->end());
        v->erase(std::unique(v->begin(), v->end()), v->end());
        v->shrink_to_fit();
    }
};

// Hash table from (gene, start interval, end interval) to a read count.
class ExonTable {
public:
    struct Slot {
        uint64_t intervals;
        uint32_t gene;
        uint32_t is_match : 1;
        uint32_t count : 31;  // 0 for an empty slot
    };

    ExonTable() : slots_(1 << 12, empty_slot()), used_(0) {}

    static uint64_t hash(uint32_t gene, uint64_t intervals) {
        return mix_bits(intervals * 31 + gene);
    }

    // A new slot has count 0. The caller must increase it.
    Slot& find_or_insert(uint32_t gene, uint64_t intervals) {
        if (used_ * 10 > slots_.size() * 6) {
            grow();
        }
        const size_t mask = slots_.size() - 1;
        size_t i = hash(gene, intervals) & mask;
        for (; slots_[i].count; i = (i + 1) & mask) {
            if (slots_[i].intervals == intervals && slots_[i].gene == gene) {
                return slots_[i];
            }
        }
        ++used_;
        slots_[i].intervals = intervals;
        slots_[i].gene = gene;
        return slots_[i];
    }

    size_t used() const { return used_; }
    const std::vector<Slot>& slots() const { return slots_; }

    void clear() {
        std::fill(slots_.begin(), slots_.end(), empty_slot());
        used_ = 0;
    }

    void release() {
        std::vector<Slot>().swap(slots_);
        used_ = 0;
    }

private:
    static Slot empty_slot() {
        Slot slot;
        std::memset(&slot, 0, sizeof(slot));
        return slot;
    }

    void grow() {
        std::vector<Slot> old(slots_.size() * 2, empty_slot());
        old.swap(slots_);
        const size_t mask = slots_.size() - 1;
        for (size_t o = 0; o < old.size(); ++o) {
            if (old[o].count) {
                size_t i = hash(old[o].gene, old[o].intervals) & mask;
                while (slots_[i].count) {
                    i = (i + 1) & mask;
                }
                slots_[i] = old[o];
            }
        }
    }

    std::vector<Slot> slots_;
    size_t used_;
};

// Genes are divided into parts so that threads can work on different parts.
const int NUM_PARTS = 32;

inline int part_for_gene(uint32_t gene) {
    return (gene * 2654435769u) >> 27;
}

// Each thread counts in a small table of its own and moves the counts here
// when that is full. In a BAM sorted by position each region is then held
// about once rather than once per thread.
class SharedExonTable {
public:
    void take(ExonTable* from) {
        std::vector<ExonTable::Slot> by_part[NUM_PARTS];
        const std::vector<ExonTable::Slot>& slots = from->slots();
        for (size_t i = 0; i < slots.size(); ++i) {
            if (slots[i].count) {
                by_part[part_for_gene(slots[i].gene)].push_back(slots[i]);
            }
        }
        from->clear();
        for (int p = 0; p < NUM_PARTS; ++p) {
            std::lock_guard<std::mutex> lock(mutexes_[p]);
            for (size_t i = 0; i < by_part[p].size(); ++i) {
                const ExonTable::Slot& slot = by_part[p][i];
                ExonTable::Slot& to = parts_[p].find_or_insert(slot.gene,
                                                               slot.intervals);
                to.is_match = slot.is_match;
                to.count += slot.count;
            }
        }
    }

    ExonTable& part(int p) { return parts_[p]; }

private:
    std::mutex mutexes_[NUM_PARTS];
    ExonTable parts_[NUM_PARTS];
};

// The key for a spliced read has the gene, whether the anchors are long
// enough, the start, the exact junctions, and the end. The start and end are
// interval indices, or exact coordinates with --novelSS since they are part of
// the evidence in that case.
typedef std::vector<int> JunctionKey;

struct JunctionKeyHash {
    size_t operator()(const JunctionKey& key) const {
        uint64_t h = 7;
        for (size_t i = 0; i < key.size(); ++i) {
            h = mix_bits(h * 1000003 + static_cast<uint32_t>(key[i]));
        }
        return h;
    }
};

// The evidence itself is not stored since there can be millions of entries and
// it can be found again from the key.
struct JunctionEntry {
    uint32_t count : 30;
    uint32_t has_multiread : 1;
    uint32_t has_novel : 1;

    JunctionEntry() : count(0), has_multiread(0), has_novel(0) {}
};

typedef std::unordered_map<JunctionKey, JunctionEntry, JunctionKeyHash>
    JunctionTable;

const uint64_t NOT_SEEN = UINT64_MAX;

// When a gene first got each kind of evidence.
//
// parse_bam() adds genes to its hash tables in the order that reads are seen
// and .rmats files are written in hash table order. Keeping the order allows
// the .rmats files to be the same for any number of threads.
struct FirstSeen {
    uint64_t exon;
    uint64_t multi;
    uint64_t novel;

    FirstSeen() : exon(NOT_SEEN), multi(NOT_SEEN), novel(NOT_SEEN) {}

    void merge(const FirstSeen& other) {
        exon = std::min(exon, other.exon);
        multi = std::min(multi, other.multi);
        novel = std::min(novel, other.novel);
    }
};

struct ThreadState {
    ExonTable exon_table;
    JunctionTable junction_tables[NUM_PARTS];
    std::vector<FirstSeen> first_seen;  // by gene
    int64_t outcomes[OUTCOME_COUNT];

    // Reused for each read to avoid allocation
    std::vector<BamTools::CigarOp> cigar;
    JunctionKey key;
    std::vector<int> visited;
    std::set<Triad> novel;
    std::string multiread;

    explicit ThreadState(size_t num_genes) : first_seen(num_genes) {
        std::fill(outcomes, outcomes + OUTCOME_COUNT, 0);
    }
};

struct GeneRef {
    std::string id;
    Gene* gene;
    int chrom;
    char strand;
    long first_bin;
    Breakpoints breakpoints;
};

// The genes on one chromosome that overlap each bin, ordered by gene ID. The
// genes for bin b are genes[offsets[b]] up to genes[offsets[b + 1]].
struct ChromosomeBins {
    std::vector<uint32_t> offsets;
    std::vector<int> genes;

    long size() const { return static_cast<long>(offsets.size()) - 1; }
};

// A compressed BGZF block and where to put its data
struct Block {
    size_t in_offset;
    size_t in_size;
    size_t out_offset;
    size_t out_size;
    uint32_t crc;
};

// A part of the BAM that goes through the steps in order and is then reused
struct Chunk {
    enum Step { READ, INFLATE, SPLIT, COUNT };

    Step step;  // what to do next
    size_t num_tasks;
    size_t next_task;
    size_t tasks_done;

    std::vector<uint8_t> in;
    std::vector<uint8_t> out;
    size_t out_end;
    std::vector<Block> blocks;
    std::vector<size_t> cuts;  // record boundaries that separate COUNT tasks
    uint64_t stream_offset;    // position of out[0] in the uncompressed BAM

    Chunk() : step(READ), num_tasks(0), next_task(0), tasks_done(0),
              out_end(0), stream_offset(0) {}
};

struct FileCloser {
    void operator()(FILE* f) const { std::fclose(f); }
};

// Calls run(i) for each i in [0, num_tasks) using up to num_threads threads.
// An exception stops the remaining tasks and is rethrown to the caller.
template <class Function>
void parallel_for(int num_threads, size_t num_tasks, Function run) {
    std::atomic<size_t> next(0);
    std::mutex mutex;
    std::exception_ptr error;
    const auto work = [&]() {
        try {
            for (size_t i = next++; i < num_tasks; i = next++) {
                run(i);
            }
        } catch (...) {
            next = num_tasks;
            std::lock_guard<std::mutex> lock(mutex);
            if (!error) {
                error = std::current_exception();
            }
        }
    };

    std::vector<std::thread> threads;
    const size_t max_threads = std::min<size_t>(std::max(num_threads, 1),
                                                num_tasks);
    threads.reserve(max_threads);
    try {
        while (threads.size() + 1 < max_threads) {
            threads.push_back(std::thread(work));
        }
    } catch (const std::system_error&) {
        // The system has a limit on threads. Continue with fewer.
    }
    work();
    for (size_t i = 0; i < threads.size(); ++i) {
        threads[i].join();
    }
    if (error) {
        std::rethrow_exception(error);
    }
}

}  // namespace bam_reader_detail

// Holds the annotation in a form that allows fast lookup. It is created once
// and used for any number of BAMs. process() can be called from different
// threads at the same time.
class BamEvidenceReader {
public:
    BamEvidenceReader(GenesById& genes, const SupInfoById& sup_infos,
                      const BamReaderOptions& options)
        : options_(options) {
        using namespace bam_reader_detail;

        // parse_bam() visits the genes that overlap a read in order of ID
        std::map<std::string, Gene*> sorted_genes;
        for (GenesById::iterator it = genes.begin(); it != genes.end(); ++it) {
            sorted_genes[it->first] = &it->second;
        }

        std::vector<long> last_bins;
        genes_.reserve(sorted_genes.size());
        for (std::map<std::string, Gene*>::iterator it = sorted_genes.begin();
             it != sorted_genes.end(); ++it) {
            const std::vector<std::pair<long, long> >& exons =
                it->second->idx_exon;
            const SupInfo& info = sup_infos.at(it->first);
            // The same range as in parse_gtf()
            const long first_bin = exons.front().first / BIN_SIZE;
            const long last_bin = exons.back().second / BIN_SIZE;

            genes_.push_back(GeneRef());
            GeneRef& ref = genes_.back();
            ref.id = it->first;
            ref.gene = it->second;
            ref.strand = info.strand;
            ref.first_bin = first_bin;
            ref.chrom = chrom_ids_.insert(std::make_pair(
                info.chrom, static_cast<int>(chrom_ids_.size()))).first->second;
            ref.breakpoints.build(exons, options_.anchor_length);
            last_bins.push_back(last_bin);
        }

        // First count the genes per bin and then fill in the genes
        bins_.resize(chrom_ids_.size());
        for (size_t g = 0; g < genes_.size(); ++g) {
            std::vector<uint32_t>& offsets = bins_[genes_[g].chrom].offsets;
            if (static_cast<long>(offsets.size()) < last_bins[g] + 2) {
                offsets.resize(last_bins[g] + 2, 0);
            }
            for (long b = genes_[g].first_bin; b <= last_bins[g]; ++b) {
                ++offsets[b + 1];
            }
        }
        std::vector<std::vector<uint32_t> > next(bins_.size());
        for (size_t c = 0; c < bins_.size(); ++c) {
            std::vector<uint32_t>& offsets = bins_[c].offsets;
            for (size_t b = 1; b < offsets.size(); ++b) {
                offsets[b] += offsets[b - 1];
            }
            bins_[c].genes.resize(offsets.back());
            next[c] = offsets;
        }
        for (size_t g = 0; g < genes_.size(); ++g) {
            const int c = genes_[g].chrom;
            for (long b = genes_[g].first_bin; b <= last_bins[g]; ++b) {
                bins_[c].genes[next[c][b]++] = g;
            }
        }
    }

    // Adds the evidence in the BAM to the (empty) output parameters.
    // Returns an empty string or a description of the error.
    std::string process(const std::string& path, int num_threads,
                        NovelJunctions& novel_junctions, ExonCounts& exons,
                        MultiCounts& multis,
                        std::vector<int64_t>& outcomes) const;

private:
    typedef bam_reader_detail::ThreadState ThreadState;
    typedef bam_reader_detail::SharedExonTable SharedExonTable;
    typedef std::vector<std::unique_ptr<ThreadState> > ThreadStates;

    // Must match refer_len in rmatspipeline.pyx
    static const int BIN_SIZE = 1000;
    static const size_t MAX_THREAD_EXON_SLOTS = 1 << 15;
    static const size_t RECORD_CORE_SIZE = 32;

    class BamFile;

    // record does not include the 4 bytes that have the record size.
    // position is where the record is in the uncompressed BAM.
    void count_record(const uint8_t* record, size_t size, uint64_t position,
                      const std::vector<int>& chrom_by_ref,
                      SharedExonTable* shared, ThreadState* state) const {
        using bam_reader_detail::load;
        const int32_t ref_id = load<int32_t>(record);
        const long pos = load<int32_t>(record + 4);
        const size_t name_size = record[8];
        const size_t num_cigar = load<uint16_t>(record + 12);
        const int flag = load<uint16_t>(record + 14);
        const int64_t seq_size = load<int32_t>(record + 16);
        const uint8_t* cigar_data = record + RECORD_CORE_SIZE + name_size;
        const int64_t tag_offset = RECORD_CORE_SIZE + name_size + 4 * num_cigar
                                   + (seq_size + 1) / 2 + seq_size;
        // The position is -1 for unmapped reads
        if (pos < -1 || seq_size < 0 || tag_offset > static_cast<int64_t>(size)) {
            throw std::runtime_error("it has a corrupt alignment record");
        }

        // The checks are in the same order as in parse_bam() since the first
        // one that fails is reported
        int num_clipped = 0;
        std::vector<BamTools::CigarOp>& cigar = state->cigar;
        if (!read_cigar(cigar_data, num_cigar, &cigar, &num_clipped)) {
            ++state->outcomes[OUTCOME_NOT_EXPECTED_CIGAR];
            return;
        }
        if (cigar.size() != num_cigar && !options_.allow_clipping) {
            ++state->outcomes[OUTCOME_CLIPPED];
            return;
        }
        if (options_.is_paired && !(flag & FLAG_PROPER_PAIR)) {
            ++state->outcomes[OUTCOME_NOT_PAIRED];
            return;
        }
        if (!has_nh_tag_1(record + tag_offset, record + size)) {
            ++state->outcomes[OUTCOME_NOT_NH_1];
            return;
        }
        const char strand = read_strand(flag);
        if (options_.library_type != 0 && strand == '.') {
            ++state->outcomes[OUTCOME_NOT_EXPECTED_STRAND];
            return;
        }

        // Expect M or MNM or MNMNM ...
        bool is_expected_cigar = cigar.size() % 2 == 1;
        int length = num_clipped;
        for (size_t i = 0; i < cigar.size() && is_expected_cigar; ++i) {
            is_expected_cigar = cigar[i].Type == (i % 2 == 0 ? 'M' : 'N');
            if (i % 2 == 0) {
                length += cigar[i].Length;
            }
        }
        if (!is_expected_cigar) {
            ++state->outcomes[OUTCOME_NOT_EXPECTED_CIGAR];
            return;
        }
        if (!options_.variable_read_length && length != options_.read_length) {
            ++state->outcomes[OUTCOME_NOT_EXPECTED_READ_LENGTH];
            return;
        }

        const bool is_exon_read = cigar.size() == 1;
        const bool is_used = count_for_genes(ref_id, pos, strand, position,
                                             chrom_by_ref, shared, state);
        ++state->outcomes[is_used ? OUTCOME_USED
                                  : is_exon_read ? OUTCOME_EXON_NOT_MATCHED
                                                 : OUTCOME_JUNCTION_NOT_MATCHED];
    }

    bool count_for_genes(int ref_id, long pos, char strand, uint64_t position,
                         const std::vector<int>& chrom_by_ref,
                         SharedExonTable* shared, ThreadState* state) const {
        if (ref_id < 0 || ref_id >= static_cast<int>(chrom_by_ref.size())
            || chrom_by_ref[ref_id] < 0) {
            return false;
        }

        const bam_reader_detail::ChromosomeBins& bins =
            bins_[chrom_by_ref[ref_id]];
        const std::vector<BamTools::CigarOp>& cigar = state->cigar;
        const bool is_exon_read = cigar.size() == 1;
        bool is_used = false;
        uint64_t num_visited = 0;
        state->visited.clear();
        long start = pos;  // 0-based
        for (size_t i = 0; i < cigar.size(); i += 2) {
            const long end = start + cigar[i].Length;  // 1-based
            // parse_bam() uses the 1-based start for exon reads and the
            // 0-based start for junction reads
            const long first_bin = (is_exon_read ? start + 1 : start) / BIN_SIZE;
            const long last_bin = std::min(end / BIN_SIZE, bins.size() - 1);
            for (long b = first_bin; b <= last_bin; ++b) {
                for (uint32_t j = bins.offsets[b]; j < bins.offsets[b + 1]; ++j) {
                    const int gene = bins.genes[j];
                    const bam_reader_detail::GeneRef& ref = genes_[gene];
                    // Visit each gene only in the first bin it shares with
                    // this block ...
                    if (b != std::max(first_bin, ref.first_bin)
                        || (options_.library_type != 0
                            && ref.strand != strand)) {
                        continue;
                    }
                    // ... and only for the first block
                    if (!is_exon_read) {
                        if (std::find(state->visited.begin(),
                                      state->visited.end(), gene)
                            != state->visited.end()) {
                            continue;
                        }
                        state->visited.push_back(gene);
                    }

                    // Orders by read and then by when the gene was visited
                    const uint64_t order =
                        (position << 16) + std::min<uint64_t>(num_visited, 0xffff);
                    ++num_visited;
                    if (is_exon_read
                            ? count_exon_read(gene, pos + 1, end, order, shared,
                                              state)
                            : count_junction_read(gene, pos, order, state)) {
                        is_used = true;
                    }
                }
            }
            if (i + 1 < cigar.size()) {
                start = end + cigar[i + 1].Length;
            }
        }
        return is_used;
    }

    // Removes clipping at the ends. Returns false if there is anything after
    // the trailing clipping.
    static bool read_cigar(const uint8_t* data, size_t size,
                           std::vector<BamTools::CigarOp>* cigar,
                           int* num_clipped) {
        static const char TYPES[] = "MIDNSHP=X???????";
        cigar->clear();
        *num_clipped = 0;
        bool is_trailing = false;
        for (size_t i = 0; i < size; ++i) {
            const uint32_t value = bam_reader_detail::load<uint32_t>(data + 4 * i);
            const BamTools::CigarOp op(TYPES[value & 0xf], value >> 4);
            if (op.Type == 'S' || op.Type == 'H') {
                *num_clipped += op.Length;
                is_trailing = !cigar->empty();
            } else if (is_trailing) {
                return false;
            } else {
                cigar->push_back(op);
            }
        }
        return true;
    }

    // Gives the same result as read_has_nh_tag_1() in rmatspipeline.pyx,
    // where a tag that is not a number counts as 1.
    static bool has_nh_tag_1(const uint8_t* p, const uint8_t* end) {
        using bam_reader_detail::load;
        while (end - p > 3) {
            const bool is_nh = p[0] == 'N' && p[1] == 'H';
            const char type = p[2];
            p += 3;
            int64_t size = 0;
            switch (type) {
                case 'A': case 'c': case 'C': size = 1; break;
                case 's': case 'S': size = 2; break;
                case 'i': case 'I': case 'f': size = 4; break;
                case 'Z': case 'H': {
                    const void* nul = std::memchr(p, 0, end - p);
                    if (!nul) {
                        return false;
                    }
                    size = static_cast<const uint8_t*>(nul) - p + 1;
                    break;
                }
                case 'B': {
                    if (end - p < 5) {
                        return false;
                    }
                    const char element = p[0];
                    const int64_t count = load<uint32_t>(p + 1);
                    const int element_size =
                        std::strchr("cC", element) ? 1
                        : std::strchr("sS", element) ? 2 : 4;
                    size = 5 + count * element_size;
                    break;
                }
                default: return false;
            }
            if (size > end - p) {
                return false;
            }
            if (is_nh) {
                switch (type) {
                    case 'c': return load<int8_t>(p) == 1;
                    case 'C': return load<uint8_t>(p) == 1;
                    case 's': return load<int16_t>(p) == 1;
                    case 'S': return load<uint16_t>(p) == 1;
                    case 'i': return load<int32_t>(p) == 1;
                    case 'I': return load<uint32_t>(p) == 1;
                    case 'f': return load<float>(p) == 1;
                    default: return true;
                }
            }
            p += size;
        }
        return false;
    }

    // Gives the same result as check_strand() in rmatspipeline.pyx
    char read_strand(int flag) const {
        if (options_.library_type == 0) {
            return '.';
        }
        const bool is_reverse = flag & FLAG_REVERSE;
        bool is_plus = is_reverse;
        if (options_.is_paired) {
            const bool is_mate_reverse = flag & FLAG_MATE_REVERSE;
            const bool is_first = flag & FLAG_FIRST_MATE;
            const bool is_second = flag & FLAG_SECOND_MATE;
            if (is_reverse == is_mate_reverse || is_first == is_second) {
                return '.';
            }
            is_plus = is_first == is_reverse;
        }
        if (options_.library_type == 2) {
            is_plus = !is_plus;
        }
        return is_plus ? '+' : '-';
    }

    // Returns whether the read is evidence for the gene
    bool count_exon_read(int gene, long start, long end, uint64_t order,
                         SharedExonTable* shared, ThreadState* state) const {
        using namespace bam_reader_detail;
        const Breakpoints& breakpoints = genes_[gene].breakpoints;
        const uint64_t start_interval =
            Breakpoints::interval(breakpoints.starts, start);
        const uint64_t end_interval =
            Breakpoints::interval(breakpoints.ends, end);

        if (state->exon_table.used() > MAX_THREAD_EXON_SLOTS) {
            shared->take(&state->exon_table);
        }
        ExonTable::Slot& slot = state->exon_table.find_or_insert(
            gene, start_interval << 32 | end_interval);
        if (slot.count == 0) {
            Tetrad tetrad;
            slot.is_match = locate_exon(gene, start, end, &tetrad);
        }
        ++slot.count;
        if (slot.is_match) {
            uint64_t& first = state->first_seen[gene].exon;
            first = std::min(first, order);
        }
        return slot.is_match;
    }

    bool locate_exon(int gene, long start, long end, Tetrad* tetrad) const {
        int anchor_length = options_.anchor_length;
        options_.locate_exon(start, end, anchor_length, *tetrad,
                             *genes_[gene].gene);
        return (tetrad->first != -1 && tetrad->second != -1)
               || (tetrad->third != -1 && tetrad->fourth != -1);
    }

    // Returns whether the read is evidence for the gene
    bool count_junction_read(int gene, long pos, uint64_t order,
                             ThreadState* state) const {
        using namespace bam_reader_detail;
        std::vector<BamTools::CigarOp>& cigar = state->cigar;
        const Breakpoints& breakpoints = genes_[gene].breakpoints;
        const int min_anchor = std::min<int>(cigar.front().Length,
                                             cigar.back().Length);
        const bool has_anchors = min_anchor >= options_.anchor_length;

        JunctionKey& key = state->key;
        key.clear();
        key.push_back(gene);
        key.push_back(has_anchors);
        key.push_back(options_.novel_ss
                          ? pos
                          : Breakpoints::interval(breakpoints.starts, pos));
        long coord = pos;
        for (size_t i = 0; i + 1 < cigar.size(); ++i) {
            coord += cigar[i].Length;
            key.push_back(coord);
        }
        coord += cigar.back().Length;
        key.push_back(options_.novel_ss
                          ? coord
                          : Breakpoints::interval(breakpoints.ends, coord));

        JunctionTable& table = state->junction_tables[part_for_gene(gene)];
        JunctionTable::iterator found = table.find(key);
        if (found == table.end()) {
            found = table.insert(std::make_pair(key, JunctionEntry())).first;
            locate_multi(gene, pos, has_anchors, state);
            found->second.has_multiread = !state->multiread.empty();
            found->second.has_novel = !state->novel.empty();
        }
        JunctionEntry& entry = found->second;
        ++entry.count;
        FirstSeen& first = state->first_seen[gene];
        if (entry.has_multiread) {
            first.multi = std::min(first.multi, order);
        }
        if (entry.has_novel) {
            first.novel = std::min(first.novel, order);
        }
        return entry.has_multiread || entry.has_novel;
    }

    // Uses the CIGAR in state and sets multiread and novel in state
    void locate_multi(int gene, long pos, bool has_anchors,
                      ThreadState* state) const {
        // rmatspipeline.pyx passes values by non-const reference
        int anchor_length = options_.anchor_length;
        bool novel_ss = options_.novel_ss;
        long min_intron_length = options_.min_intron_length;
        long max_exon_length = options_.max_exon_length;
        char buffer[1000];
        options_.locate_multi(pos, state->cigar, anchor_length, state->novel,
                              state->multiread, *genes_[gene].gene, buffer,
                              has_anchors, novel_ss, min_intron_length,
                              max_exon_length);
    }

    // Calls locate_multi() for a read that has the given key
    void locate_multi_from_key(const bam_reader_detail::JunctionKey& key,
                               ThreadState* state) const {
        using bam_reader_detail::Breakpoints;
        const int gene = key[0];
        const Breakpoints& breakpoints = genes_[gene].breakpoints;
        const size_t last = key.size() - 1;
        long pos = key[2];
        long end = key[last];
        if (!options_.novel_ss) {
            // The coordinates also need to be on the correct side of the
            // junctions. The original read has a coordinate in the same
            // interval that is, so the limits do not change the interval.
            pos = std::min<long>(
                Breakpoints::coord_in_interval(breakpoints.starts, key[2]),
                key[3]);
            end = std::max<long>(
                Breakpoints::coord_in_interval(breakpoints.ends, key[last]),
                key[last - 1]);
        }
        state->cigar.clear();
        long coord = pos;
        for (size_t i = 3; i <= last; ++i) {
            const long next = i == last ? end : key[i];
            state->cigar.push_back(
                BamTools::CigarOp(i % 2 == 1 ? 'M' : 'N', next - coord));
            coord = next;
        }
        locate_multi(gene, pos, key[1], state);
    }

    // Combines the results from the threads
    void collect(int num_threads, SharedExonTable& shared, ThreadStates& states,
                 NovelJunctions& novel_junctions, ExonCounts& exons,
                 MultiCounts& multis, std::vector<int64_t>& outcomes) const {
        using namespace bam_reader_detail;
        outcomes.assign(OUTCOME_COUNT, 0);
        std::vector<FirstSeen> first_seen(genes_.size());
        for (size_t s = 0; s < states.size(); ++s) {
            for (int i = 0; i < OUTCOME_COUNT; ++i) {
                outcomes[i] += states[s]->outcomes[i];
            }
            for (size_t g = 0; g < genes_.size(); ++g) {
                first_seen[g].merge(states[s]->first_seen[g]);
            }
        }

        const std::vector<std::map<Tetrad, int>*> exons_by_gene =
            add_genes(first_seen, &FirstSeen::exon, &exons);
        const std::vector<std::map<std::string, int>*> multis_by_gene =
            add_genes(first_seen, &FirstSeen::multi, &multis);
        const std::vector<std::vector<Triad>*> novel_by_gene =
            add_genes(first_seen, &FirstSeen::novel, &novel_junctions);

        parallel_for(num_threads, states.size(), [&](size_t i) {
            shared.take(&states[i]->exon_table);
            states[i]->exon_table.release();
        });

        // Each task has its own genes
        parallel_for(num_threads, NUM_PARTS, [&](size_t part) {
            const std::vector<ExonTable::Slot>& slots = shared.part(part).slots();
            for (size_t i = 0; i < slots.size(); ++i) {
                const ExonTable::Slot& slot = slots[i];
                if (slot.count == 0 || !slot.is_match) {
                    continue;
                }
                const Breakpoints& breakpoints = genes_[slot.gene].breakpoints;
                Tetrad tetrad;
                locate_exon(slot.gene,
                            Breakpoints::coord_in_interval(
                                breakpoints.starts, slot.intervals >> 32),
                            Breakpoints::coord_in_interval(
                                breakpoints.ends,
                                static_cast<uint32_t>(slot.intervals)),
                            &tetrad);
                (*exons_by_gene[slot.gene])[tetrad] += slot.count;
            }
            shared.part(part).release();

            ThreadState scratch(0);
            for (size_t i = 0; i < states.size(); ++i) {
                JunctionTable table;
                table.swap(states[i]->junction_tables[part]);
                for (JunctionTable::const_iterator it = table.begin();
                     it != table.end(); ++it) {
                    const JunctionEntry& entry = it->second;
                    if (!entry.has_multiread && !entry.has_novel) {
                        continue;
                    }
                    const int gene = it->first[0];
                    locate_multi_from_key(it->first, &scratch);
                    if (entry.has_multiread) {
                        (*multis_by_gene[gene])[scratch.multiread] += entry.count;
                    }
                    if (entry.has_novel) {
                        novel_by_gene[gene]->insert(novel_by_gene[gene]->end(),
                                                    scratch.novel.begin(),
                                                    scratch.novel.end());
                    }
                }
            }
        });

        parallel_for(num_threads, genes_.size(), [&](size_t g) {
            if (novel_by_gene[g]) {
                std::vector<Triad>& triads = *novel_by_gene[g];
                std::sort(triads.begin(), triads.end());
                triads.erase(std::unique(triads.begin(), triads.end(),
                                         are_equal_triads),
                             triads.end());
            }
        });
    }

    // Adds an empty value for each gene that has the kind of evidence, in the
    // order that the genes were first seen. Returns the values by gene.
    template <class Value>
    std::vector<Value*> add_genes(
        const std::vector<bam_reader_detail::FirstSeen>& first_seen,
        uint64_t bam_reader_detail::FirstSeen::*kind,
        std::unordered_map<std::string, Value>* values) const {
        std::vector<std::pair<uint64_t, int> > order;
        for (size_t g = 0; g < first_seen.size(); ++g) {
            if (first_seen[g].*kind != bam_reader_detail::NOT_SEEN) {
                order.push_back(std::make_pair(first_seen[g].*kind, g));
            }
        }
        std::sort(order.begin(), order.end());
        std::vector<Value*> by_gene(first_seen.size(), NULL);
        for (size_t i = 0; i < order.size(); ++i) {
            const int g = order[i].second;
            by_gene[g] = &(*values)[genes_[g].id];
        }
        return by_gene;
    }

    static bool are_equal_triads(const Triad& a, const Triad& b) {
        return !(a < b) && !(b < a);
    }

    enum {
        FLAG_PROPER_PAIR = 0x2,
        FLAG_REVERSE = 0x10,
        FLAG_MATE_REVERSE = 0x20,
        FLAG_FIRST_MATE = 0x40,
        FLAG_SECOND_MATE = 0x80
    };

    BamReaderOptions options_;
    std::vector<bam_reader_detail::GeneRef> genes_;  // ordered by ID
    std::unordered_map<std::string, int> chrom_ids_;
    std::vector<bam_reader_detail::ChromosomeBins> bins_;  // by chromosome
};

// Reads one BAM with several threads
class BamEvidenceReader::BamFile {
public:
    BamFile(const BamEvidenceReader& reader, const std::string& path,
            SharedExonTable* shared, ThreadStates* states)
        : reader_(reader), path_(path), shared_(shared), states_(states),
          file_(std::fopen(path.c_str(), "rb")), num_read_(0), num_split_(0),
          is_reading_(false), is_splitting_(false), at_end_(false),
          last_block_is_empty_(false), uncompressed_size_(0),
          has_header_(false) {
        if (!file_) {
            throw std::runtime_error("cannot open " + path + ": "
                                     + std::strerror(errno));
        }
        // Reads are large and go directly to the chunks
        std::setvbuf(file_.get(), NULL, _IONBF, 0);
        chunks_.resize(std::max<size_t>(4, states->size()));
    }

    // Throws if there is any problem with the file
    void read() {
        bam_reader_detail::parallel_for(
            states_->size(), states_->size(), [this](size_t i) {
                try {
                    work((*states_)[i].get());
                } catch (const std::exception& e) {
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (error_.empty()) {
                        error_ = e.what();
                    }
                    changed_.notify_all();
                }
            });

        if (error_.empty()) {
            if (!has_header_ || !partial_record_.empty()) {
                error_ = "it is truncated";
            } else if (!last_block_is_empty_) {
                error_ = "it is truncated (there is no end-of-file marker)";
            }
        }
        if (!error_.empty()) {
            throw std::runtime_error("cannot read " + path_ + ": " + error_);
        }
    }

private:
    typedef bam_reader_detail::Block Block;
    typedef bam_reader_detail::Chunk Chunk;

    // Compressed bytes per chunk
    static const size_t CHUNK_SIZE = 1 << 20;
    // Space before the first block for the partial record of the last chunk
    static const size_t CARRY_SPACE = 1 << 16;
    // Uncompressed bytes per counting task
    static const size_t COUNT_TASK_SIZE = 1 << 18;
    static const size_t BLOCKS_PER_TASK = 4;
    static const size_t MAX_BLOCK_SIZE = 1 << 16;

    // Run by each thread. Finds the most advanced step that has work.
    void work(ThreadState* state) {
        using namespace bam_reader_detail;
        Inflater inflater;
        std::unique_lock<std::mutex> lock(mutex_);
        while (error_.empty()) {
            Chunk& to_split = chunks_[num_split_ % chunks_.size()];
            if (!is_splitting_ && to_split.step == Chunk::SPLIT) {
                is_splitting_ = true;
                lock.unlock();
                split_chunk(&to_split);
                lock.lock();
                is_splitting_ = false;
                ++num_split_;
                start_step(&to_split, Chunk::COUNT, to_split.cuts.size() - 1);
                continue;
            }

            Chunk& to_read = chunks_[num_read_ % chunks_.size()];
            if (!is_reading_ && !at_end_ && to_read.step == Chunk::READ) {
                is_reading_ = true;
                lock.unlock();
                const bool is_last = read_chunk(&to_read);
                lock.lock();
                is_reading_ = false;
                at_end_ = is_last;
                ++num_read_;
                start_step(&to_read, Chunk::INFLATE,
                           (to_read.blocks.size() + BLOCKS_PER_TASK - 1)
                               / BLOCKS_PER_TASK);
                continue;
            }

            Chunk* chunk = find_task(Chunk::COUNT);
            if (!chunk) {
                chunk = find_task(Chunk::INFLATE);
            }
            if (chunk) {
                const size_t task = chunk->next_task++;
                const bool is_count = chunk->step == Chunk::COUNT;
                lock.unlock();
                if (is_count) {
                    count_records(*chunk, task, state);
                } else {
                    inflate_blocks(chunk, task, &inflater);
                }
                lock.lock();
                if (++chunk->tasks_done == chunk->num_tasks) {
                    start_step(chunk, is_count ? Chunk::READ : Chunk::SPLIT, 0);
                }
                continue;
            }

            if (at_end_ && num_split_ == num_read_) {
                // The threads that are still counting will finish on their own
                break;
            }
            changed_.wait(lock);
        }
        changed_.notify_all();
    }

    // Requires the lock. Steps without any tasks are skipped.
    void start_step(Chunk* chunk, Chunk::Step step, size_t num_tasks) {
        if (num_tasks == 0 && step == Chunk::INFLATE) {
            step = Chunk::SPLIT;
        } else if (num_tasks == 0 && step == Chunk::COUNT) {
            step = Chunk::READ;
        }
        chunk->step = step;
        chunk->num_tasks = num_tasks;
        chunk->next_task = 0;
        chunk->tasks_done = 0;
        changed_.notify_all();
    }

    // Requires the lock. Prefers the chunks that were read first.
    Chunk* find_task(Chunk::Step step) {
        for (size_t i = 0; i < chunks_.size(); ++i) {
            Chunk& chunk = chunks_[(num_split_ + i) % chunks_.size()];
            if (chunk.step == step && chunk.next_task < chunk.num_tasks) {
                return &chunk;
            }
        }
        return NULL;
    }

    // Reads compressed data and finds the BGZF blocks in it. Returns whether
    // this is the end of the file.
    bool read_chunk(Chunk* chunk) {
        const size_t num_partial = partial_block_.size();
        std::vector<uint8_t>& in = chunk->in;
        if (in.size() < num_partial + CHUNK_SIZE) {
            in.resize(num_partial + CHUNK_SIZE);
        }
        std::copy(partial_block_.begin(), partial_block_.end(), in.begin());
        const size_t num_new = std::fread(&in[num_partial], 1, CHUNK_SIZE,
                                          file_.get());
        if (std::ferror(file_.get())) {
            throw std::runtime_error(std::strerror(errno));
        }
        const bool is_last = num_new < CHUNK_SIZE;
        const size_t size = num_partial + num_new;

        chunk->blocks.clear();
        size_t used = 0;
        size_t out_size = CARRY_SPACE;
        Block block;
        while (size_t block_size = parse_block(&in[used], size - used, &block)) {
            block.in_offset += used;
            block.out_offset = out_size;
            chunk->blocks.push_back(block);
            used += block_size;
            out_size += block.out_size;
            last_block_is_empty_ = block.out_size == 0;
        }
        if (is_last && used != size) {
            throw std::runtime_error("it is truncated");
        }
        partial_block_.assign(in.begin() + used, in.begin() + size);
        if (chunk->out.size() < out_size) {
            chunk->out.resize(out_size);
        }
        chunk->out_end = out_size;
        return is_last;
    }

    // Returns the size of the block or 0 if more data is needed
    static size_t parse_block(const uint8_t* data, size_t size, Block* block) {
        using bam_reader_detail::load;
        const size_t gzip_header_size = 12;
        const size_t gzip_footer_size = 8;
        const size_t num_magic = std::min<size_t>(size, 4);
        // Has the FEXTRA flag
        if (std::memcmp(data, "\x1f\x8b\x08\x04", num_magic) != 0) {
            throw std::runtime_error("it is not a BAM file or it is corrupt");
        }
        if (size < gzip_header_size) {
            return 0;
        }
        const size_t extra_end = gzip_header_size + load<uint16_t>(data + 10);
        if (size < extra_end) {
            return 0;
        }
        size_t block_size = 0;
        for (size_t i = gzip_header_size; i + 4 <= extra_end;) {
            const size_t field_size = load<uint16_t>(data + i + 2);
            if (data[i] == 'B' && data[i + 1] == 'C' && field_size == 2
                && i + 6 <= extra_end) {
                block_size = load<uint16_t>(data + i + 4) + 1;
            }
            i += 4 + field_size;
        }
        if (block_size < extra_end + gzip_footer_size) {
            throw std::runtime_error("it is not a BAM file or it is corrupt");
        }
        if (size < block_size) {
            return 0;
        }
        block->in_offset = extra_end;
        block->in_size = block_size - extra_end - gzip_footer_size;
        block->crc = load<uint32_t>(data + block_size - 8);
        block->out_size = load<uint32_t>(data + block_size - 4);
        if (block->out_size > MAX_BLOCK_SIZE) {
            throw std::runtime_error("it is corrupt");
        }
        return block_size;
    }

    static void inflate_blocks(Chunk* chunk, size_t task,
                               bam_reader_detail::Inflater* inflater) {
        const size_t begin = task * BLOCKS_PER_TASK;
        const size_t end = std::min(begin + BLOCKS_PER_TASK,
                                    chunk->blocks.size());
        for (size_t i = begin; i < end; ++i) {
            const Block& block = chunk->blocks[i];
            if (!inflater->inflate_block(chunk->in.data() + block.in_offset,
                                         block.in_size,
                                         chunk->out.data() + block.out_offset,
                                         block.out_size, block.crc)) {
                throw std::runtime_error("it is corrupt");
            }
        }
    }

    // Finds where records start and moves a partial record at the end to the
    // next chunk
    void split_chunk(Chunk* chunk) {
        using bam_reader_detail::load;
        std::vector<uint8_t>& out = chunk->out;
        const size_t num_partial = partial_record_.size();
        const size_t num_new = chunk->out_end - CARRY_SPACE;
        size_t begin = 0;
        if (num_partial <= CARRY_SPACE) {
            begin = CARRY_SPACE - num_partial;
            std::copy(partial_record_.begin(), partial_record_.end(),
                      out.begin() + begin);
        } else {
            begin = CARRY_SPACE;
            out.insert(out.begin() + begin, partial_record_.begin(),
                       partial_record_.end());
            chunk->out_end += num_partial;
        }
        // Unsigned arithmetic makes this work even if begin is larger
        chunk->stream_offset = uncompressed_size_ - num_partial - begin;
        uncompressed_size_ += num_new;

        const uint8_t* data = out.data();
        const size_t end = chunk->out_end;
        size_t i = begin;
        chunk->cuts.assign(1, i);
        if (!has_header_) {
            const size_t header_size = parse_header(data + i, end - i);
            has_header_ = header_size != 0;
            i += header_size;
            chunk->cuts.assign(1, i);
        }
        while (has_header_ && end - i >= 4) {
            const size_t size = load<uint32_t>(data + i);
            if (size < RECORD_CORE_SIZE || size > INT32_MAX) {
                throw std::runtime_error("it has a corrupt alignment record");
            }
            if (end - i - 4 < size) {
                break;
            }
            i += 4 + size;
            if (i - chunk->cuts.back() >= COUNT_TASK_SIZE) {
                chunk->cuts.push_back(i);
            }
        }
        if (i != chunk->cuts.back()) {
            chunk->cuts.push_back(i);
        }
        partial_record_.assign(data + i, data + end);
    }

    // Returns the size of the header or 0 if more data is needed
    size_t parse_header(const uint8_t* data, size_t size) {
        using bam_reader_detail::load;
        if (size < 12) {
            return 0;
        }
        if (std::memcmp(data, "BAM\1", 4) != 0) {
            throw std::runtime_error("it is not a BAM file");
        }
        const size_t text_size = load<uint32_t>(data + 4);
        if (size - 12 < text_size) {
            return 0;
        }
        const uint32_t num_refs = load<uint32_t>(data + 8 + text_size);
        size_t i = 12 + text_size;
        chrom_by_ref_.clear();
        for (uint32_t r = 0; r < num_refs; ++r) {
            if (size - i < 4) {
                return 0;
            }
            const size_t name_size = load<uint32_t>(data + i);
            if (name_size == 0) {
                throw std::runtime_error("it has a corrupt header");
            }
            if (size - i - 4 < name_size + 4) {
                return 0;
            }
            std::string name(reinterpret_cast<const char*>(data + i + 4),
                             name_size - 1);
            if (name.compare(0, 3, "chr") != 0) {
                name = "chr" + name;
            }
            const std::unordered_map<std::string, int>::const_iterator found =
                reader_.chrom_ids_.find(name);
            chrom_by_ref_.push_back(
                found == reader_.chrom_ids_.end() ? -1 : found->second);
            i += name_size + 8;
        }
        return i;
    }

    void count_records(const Chunk& chunk, size_t task, ThreadState* state) {
        const uint8_t* data = chunk.out.data();
        const size_t end = chunk.cuts[task + 1];
        for (size_t i = chunk.cuts[task]; i < end;) {
            const size_t size = bam_reader_detail::load<uint32_t>(data + i);
            reader_.count_record(data + i + 4, size, chunk.stream_offset + i,
                                 chrom_by_ref_, shared_, state);
            i += 4 + size;
        }
    }

    const BamEvidenceReader& reader_;
    const std::string path_;
    SharedExonTable* shared_;
    ThreadStates* states_;
    std::unique_ptr<FILE, bam_reader_detail::FileCloser> file_;

    // mutex_ protects the members below and the step and tasks of the chunks.
    // The other data in a chunk belongs to the threads doing its current step.
    std::mutex mutex_;
    std::condition_variable changed_;
    std::string error_;
    std::vector<Chunk> chunks_;  // a ring buffer
    size_t num_read_;            // chunks that were read
    size_t num_split_;           // chunks that were split
    bool is_reading_;
    bool is_splitting_;
    bool at_end_;

    // Only used by the thread that is reading
    std::vector<uint8_t> partial_block_;
    bool last_block_is_empty_;

    // Only used by the thread that is splitting. chrom_by_ref_ does not change
    // after the header is complete.
    std::vector<uint8_t> partial_record_;
    uint64_t uncompressed_size_;
    bool has_header_;
    std::vector<int> chrom_by_ref_;
};

inline std::string BamEvidenceReader::process(
    const std::string& path, int num_threads, NovelJunctions& novel_junctions,
    ExonCounts& exons, MultiCounts& multis,
    std::vector<int64_t>& outcomes) const {
    using namespace bam_reader_detail;
    try {
        SharedExonTable shared;
        std::vector<std::unique_ptr<ThreadState> > states;
        for (int i = 0; i < std::max(num_threads, 1); ++i) {
            states.push_back(std::unique_ptr<ThreadState>(
                new ThreadState(genes_.size())));
        }
        BamFile(*this, path, &shared, &states).read();
        collect(num_threads, shared, states, novel_junctions, exons, multis,
                outcomes);
    } catch (const std::bad_alloc&) {
        return "not enough memory to process " + path;
    } catch (const std::exception& e) {
        return e.what();
    }
    return "";
}

}  // namespace rmats

#endif
