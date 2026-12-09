#include "version.hpp"
#include "output_writer.hpp"
#include "utils.hpp"
#include <algorithm>
#include <charconv>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <sys/stat.h>
#include <system_error>
#include <vector>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace output {

// Fast buffered writer: formats rows into a 1 MiB in-memory buffer using
// std::to_chars (avoiding locale-locked std::ostream overhead) and flushes
// large contiguous blocks to disk.
class FastWriter {
public:
    static constexpr size_t kFlushThreshold = 1 << 20; // 1 MiB

    explicit FastWriter(const std::string& path) : path_(path) {
        buf_.reserve(kFlushThreshold + 4096);
        file_.open(path, std::ios::binary);
    }

    ~FastWriter() {
        if (file_.is_open()) {
            flush();
            file_.close();
        }
    }

    bool is_open() const { return file_.is_open(); }
    const std::string& path() const { return path_; }

    inline void flush() {
        if (!buf_.empty() && file_.is_open()) {
            file_.write(buf_.data(), static_cast<std::streamsize>(buf_.size()));
            buf_.clear();
        }
    }

    inline void maybe_flush() {
        if (buf_.size() >= kFlushThreshold) flush();
    }

    inline void put(char c) { buf_.push_back(c); }
    inline void str(const char* s) { buf_.append(s); }
    inline void str(const std::string& s) { buf_.append(s); }
    inline void str_or_na(const std::string& s) {
        if (s.empty()) buf_.append("NA", 2);
        else buf_.append(s);
    }

    inline void u32(uint32_t v) {
        char tmp[16];
        auto [ptr, ec] = std::to_chars(tmp, tmp + sizeof(tmp), v);
        buf_.append(tmp, static_cast<size_t>(ptr - tmp));
    }

    inline void u32_or_na(uint32_t v) {
        if (v == 0) buf_.append("NA", 2);
        else u32(v);
    }

    inline void u64(size_t v) {
        char tmp[32];
        auto [ptr, ec] = std::to_chars(tmp, tmp + sizeof(tmp), v);
        buf_.append(tmp, static_cast<size_t>(ptr - tmp));
    }

    inline void i64(long long v) {
        char tmp[32];
        auto [ptr, ec] = std::to_chars(tmp, tmp + sizeof(tmp), v);
        buf_.append(tmp, static_cast<size_t>(ptr - tmp));
    }

    inline void dbl4(double v) {
        char tmp[32];
        int n = std::snprintf(tmp, sizeof(tmp), "%.4f", v);
        if (n > 0) buf_.append(tmp, static_cast<size_t>(n));
    }

    ErrorCode close_checked() {
        flush();
        file_.close();
        if (file_.fail()) {
            std::cerr << "Error: could not write " << path_
                      << " completely (disk full or I/O error)" << std::endl;
            return ErrorCode::WRITE_ERROR;
        }
        std::cerr << "Wrote " << path_ << std::endl;
        return ErrorCode::SUCCESS;
    }

private:
    std::string path_;
    std::ofstream file_;
    std::string buf_;
};

} // namespace output

namespace {

using output::FastWriter;

bool ensure_dir(const std::string& dir) {
    struct stat st;
    if (stat(dir.c_str(), &st) == 0) return S_ISDIR(st.st_mode);
    return mkdir(dir.c_str(), 0755) == 0;
}

std::string join(const std::string& dir, const std::string& name) {
    if (dir.empty()) return name;
    if (dir.back() == '/') return dir + name;
    return dir + "/" + name;
}

std::string iso8601_now() {
    std::time_t t = std::time(nullptr);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm);
    return buf;
}

const char* output_kind_to_cstr(OutputKind k) {
    switch (k) {
        case OutputKind::CODING:  return "coding";
        case OutputKind::INTRONS: return "introns";
        case OutputKind::SPAN:    return "span";
        case OutputKind::ISOFORM: return "isoform";
        case OutputKind::ALL:     return "all";
    }
    return "unknown";
}

inline void write_bed_name(FastWriter& f, const DomainResult& r) {
    const std::string& pid = r.summary.protein_id.empty()
        ? r.domain.protein_id : r.summary.protein_id;
    f.str(pid);
    if (!r.domain.domain_id.empty()) { f.put('_'); f.str(r.domain.domain_id); }
    if (r.domain.has_domain()) {
        f.put('_'); f.u32(r.domain.start); f.put('-'); f.u32(r.domain.end);
    } else {
        f.str("_no_domain");
    }
}

inline const char* plot_feature_cstr(PlotFeatureType t) {
    switch (t) {
        case PlotFeatureType::FIVE_PRIME_UTR:  return "five_prime_UTR";
        case PlotFeatureType::CDS:             return "CDS";
        case PlotFeatureType::THREE_PRIME_UTR: return "three_prime_UTR";
        case PlotFeatureType::INTRON:          return "intron";
        case PlotFeatureType::FRAMESHIFT_GAP:  return "frameshift_gap";
        case PlotFeatureType::EXON:            return "exon";
    }
    return "unknown";
}

inline const char* overlap_kind_cstr(DomainOverlapKind k) {
    switch (k) {
        case DomainOverlapKind::NO:                         return "no";
        case DomainOverlapKind::CODING_OVERLAP:             return "coding_overlap";
        case DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN: return "inside_domain_genomic_span";
    }
    return "no";
}

// ----- Headers ----------------------------------------------------------- //

const char* kSummaryHeader =
"input_id\tinput_id_type\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"aa_start\taa_end\trequested_length_nt\tmapped_length_nt\tmap_completeness\tmap_incomplete_reason\t"
"mapped_genomic_start\tmapped_genomic_end\tn_coding_segments\t"
"gtf_protein_length_aa\tcds_start_phase\tcds_incomplete\tcds_length_mismatch\tcds_nt_remainder\t"
"is_mane_select\tis_ensembl_canonical\t"
"is_single_cds_segment\tn_introns_spanned\tspanned_intron_nt\tfraction_domain_in_largest_cds_segment\n";

const char* kFeatureTsvHeader =
"input_id\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"is_mane_select\tis_ensembl_canonical\t"
"feature_type\tfeature_id\tfeature_part\tgtf_exon_number\t"
"feature_genomic_start\tfeature_genomic_end\tfeature_length_nt\t"
"feature_order_genomic\tfeature_order_transcript\t"
"cds_nt_start\tcds_nt_end\taa_start_encoded\taa_end_encoded\t"
"overlaps_domain\tfraction_of_domain_in_cds_segment\tfraction_of_cds_segment_in_domain\t"
"plot_group\n";

const char* kSpanTsvHeader =
"input_id\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"aa_start\taa_end\tspan_genomic_start\tspan_genomic_end\n";

const char* kUnmappedHeader =
"input_id\tprotein_id\taa_start\taa_end\tdomain_id\treason\n";

// ----- Per-result append helpers ----------------------------------------- //

void append_summary_row(FastWriter& f, const DomainResult& r) {
    const bool range = r.domain.has_domain();
    if (!r.mapped) {
        const auto& k = r.summary;
        const bool cds = r.refused_known >= 2;
        f.str(r.domain.input_id); f.put('\t');
        f.str_or_na(r.refused_known >= 1 ? k.input_id_type : std::string());
        f.put('\t'); f.str_or_na(r.unmapped.protein_id);
        f.put('\t'); f.str_or_na(r.unmapped.transcript_id);
        if (cds) {
            f.put('\t'); f.str_or_na(k.gene_id);
            f.put('\t'); f.str_or_na(k.gene_name);
            f.put('\t'); f.str(k.chrom); f.put('\t'); f.put(k.strand); f.put('\t');
        } else {
            f.str("\tNA\tNA\tNA\tNA\t");
        }
        if (range) {
            f.u32(r.domain.start); f.put('\t'); f.u32(r.domain.end);
            f.put('\t'); f.u32((r.domain.end - r.domain.start + 1) * 3);
            f.str("\t0");
        } else {
            f.str("NA\tNA\tNA\tNA");
        }
        f.str("\tunmapped\t"); f.str(r.unmapped.reason);
        f.str("\tNA\tNA\t0");
        if (cds) {
            f.put('\t'); f.u32(k.protein_length_aa);
            f.put('\t'); f.u32(k.cds_start_phase);
            f.put('\t'); f.str_or_na(k.cds_incomplete);
            f.put('\t'); f.str(k.cds_length_mismatch ? "true" : "false");
            f.put('\t'); f.u32(k.cds_nt_remainder);
            f.put('\t'); f.str(tribool_to_string(k.is_mane_select));
            f.put('\t'); f.str(tribool_to_string(k.is_ensembl_canonical));
        } else {
            f.str("\tNA\tNA\tNA\tNA\tNA\tNA\tNA");
        }
        f.str("\tNA\tNA\tNA\tNA\n");
        f.maybe_flush();
        return;
    }

    const auto& s = r.summary;
    f.str(s.input_id); f.put('\t');
    f.str_or_na(s.input_id_type); f.put('\t');
    f.str_or_na(s.protein_id); f.put('\t');
    f.str(s.transcript_id); f.put('\t');
    f.str_or_na(s.gene_id); f.put('\t');
    f.str_or_na(s.gene_name); f.put('\t');
    f.str(s.chrom); f.put('\t'); f.put(s.strand); f.put('\t');

    if (s.no_domain_mode) {
        f.str("NA\tNA\tNA\tNA\tstructure_only\t-\tNA\tNA\tNA");
    } else {
        f.u32(s.aa_start); f.put('\t'); f.u32(s.aa_end); f.put('\t');
        f.u32(s.domain_length_nt); f.put('\t'); f.u32(s.mapped_length_nt); f.put('\t');
        f.str(s.fully_mapped ? "complete\t-" : "partial\tgtf_incomplete"); f.put('\t');
        f.u32(s.domain_genomic_start); f.put('\t'); f.u32(s.domain_genomic_end); f.put('\t');
        f.u32(s.n_coding_segments);
    }

    f.put('\t'); f.u32(s.protein_length_aa);
    f.put('\t'); f.u32(s.cds_start_phase);
    f.put('\t'); f.str_or_na(s.cds_incomplete);
    f.put('\t'); f.str(s.cds_length_mismatch ? "true" : "false");
    f.put('\t'); f.u32(s.cds_nt_remainder);
    f.put('\t'); f.str(tribool_to_string(s.is_mane_select));
    f.put('\t'); f.str(tribool_to_string(s.is_ensembl_canonical));

    if (s.no_domain_mode) {
        f.str("\tNA\tNA\tNA\tNA\n");
    } else {
        f.put('\t'); f.str(s.is_single_cds_segment ? "true" : "false");
        f.put('\t'); f.u32(s.n_introns_spanned);
        f.put('\t'); f.u32(s.intron_burden_nt);
        f.put('\t'); f.dbl4(s.fraction_domain_in_largest_cds_segment);
        f.put('\n');
    }
    f.maybe_flush();
}

void write_feature_tsv_row(FastWriter& f, const IsoformSegmentRow& s) {
    f.str(s.input_id); f.put('\t');
    f.str_or_na(s.protein_id); f.put('\t');
    f.str_or_na(s.transcript_id); f.put('\t');
    f.str_or_na(s.gene_id); f.put('\t');
    f.str_or_na(s.gene_name); f.put('\t');
    f.str(s.chrom); f.put('\t'); f.put(s.strand); f.put('\t');
    f.str(tribool_to_string(s.is_mane_select)); f.put('\t');
    f.str(tribool_to_string(s.is_ensembl_canonical)); f.put('\t');
    f.str(plot_feature_cstr(s.feature_type)); f.put('\t');
    f.str(s.feature_id); f.put('\t');
    f.u32(s.feature_part); f.put('\t');
    f.u32_or_na(s.exon_number); f.put('\t');
    f.u32(s.feature_genomic_start); f.put('\t');
    f.u32(s.feature_genomic_end); f.put('\t');
    f.u32(s.feature_length_nt); f.put('\t');
    f.u32(s.feature_order_genomic); f.put('\t');
    f.u32(s.feature_order_transcript); f.put('\t');
    if (s.has_cds_coords) {
        f.u32(s.cds_nt_start); f.put('\t');
        f.u32(s.cds_nt_end); f.put('\t');
        f.u32(s.aa_start_encoded); f.put('\t');
        f.u32(s.aa_end_encoded);
    } else {
        f.str("NA\tNA\tNA\tNA");
    }
    f.put('\t');
    if (s.no_domain_mode) f.str("NA");
    else f.str(overlap_kind_cstr(s.overlap));
    f.put('\t');
    if (!s.no_domain_mode && s.has_overlap_coords) {
        f.dbl4(s.fraction_of_domain_in_cds_segment); f.put('\t');
        f.dbl4(s.fraction_of_cds_segment_in_domain);
    } else {
        f.str("NA\tNA");
    }
    f.put('\t'); f.str(s.plot_group); f.put('\n');
    f.maybe_flush();
}

void append_isoform_rows(FastWriter& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) write_feature_tsv_row(f, s);
}

void append_coding_rows(FastWriter& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::CDS) write_feature_tsv_row(f, s);
    }
}

void append_introns_rows(FastWriter& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::INTRON) write_feature_tsv_row(f, s);
    }
}

void append_coding_bed_rows(FastWriter& f, const DomainResult& r) {
    if (!r.mapped || r.no_domain_mode) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type != PlotFeatureType::CDS) continue;
        if (s.overlap != DomainOverlapKind::CODING_OVERLAP) continue;
        f.str(s.chrom); f.put('\t');
        f.u32(s.feature_genomic_start - 1); f.put('\t');
        f.u32(s.feature_genomic_end); f.put('\t');
        write_bed_name(f, r);
        f.str("\t0\t"); f.put(s.strand); f.put('\n');
        f.maybe_flush();
    }
}

void append_introns_bed_rows(FastWriter& f, const DomainResult& r) {
    if (!r.mapped || r.no_domain_mode) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type != PlotFeatureType::INTRON) continue;
        if (s.overlap != DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN) continue;
        f.str(s.chrom); f.put('\t');
        f.u32(s.feature_genomic_start - 1); f.put('\t');
        f.u32(s.feature_genomic_end); f.put('\t');
        write_bed_name(f, r);
        f.str("\t0\t"); f.put(s.strand); f.put('\n');
        f.maybe_flush();
    }
}

void append_span_bed_row(FastWriter& f, const DomainResult& r) {
    if (!r.mapped || !r.has_span) return;
    const auto& s = r.span;
    f.str(s.chrom); f.put('\t');
    f.u32(s.genomic_start - 1); f.put('\t');
    f.u32(s.genomic_end); f.put('\t');
    write_bed_name(f, r);
    f.str("\t0\t"); f.put(s.strand); f.put('\n');
    f.maybe_flush();
}

void append_span_tsv_row(FastWriter& f, const DomainResult& r) {
    if (!r.mapped || !r.has_span) return;
    const auto& s = r.summary;
    f.str(s.input_id); f.put('\t');
    f.str_or_na(s.protein_id); f.put('\t');
    f.str(s.transcript_id); f.put('\t');
    f.str_or_na(s.gene_id); f.put('\t');
    f.str_or_na(s.gene_name); f.put('\t');
    f.str(r.span.chrom); f.put('\t'); f.put(r.span.strand); f.put('\t');
    if (s.no_domain_mode) f.str("NA\tNA");
    else { f.u32(s.aa_start); f.put('\t'); f.u32(s.aa_end); }
    f.put('\t'); f.u32(r.span.genomic_start);
    f.put('\t'); f.u32(r.span.genomic_end); f.put('\n');
    f.maybe_flush();
}

void append_isoform_bed_row(FastWriter& f, const DomainResult& r) {
    if (!r.mapped) return;
    std::vector<std::pair<uint32_t, uint32_t>> blocks;
    blocks.reserve(r.isoform_segments.size());
    uint32_t cds_lo = 0, cds_hi = 0;
    const std::string* chrom = nullptr;
    char strand = '.';
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::INTRON) continue;
        blocks.emplace_back(s.feature_genomic_start, s.feature_genomic_end);
        chrom = &s.chrom;
        strand = s.strand;
        if (s.feature_type == PlotFeatureType::CDS) {
            if (cds_lo == 0 || s.feature_genomic_start < cds_lo) cds_lo = s.feature_genomic_start;
            if (s.feature_genomic_end > cds_hi) cds_hi = s.feature_genomic_end;
        }
    }
    if (blocks.empty() || !chrom) return;
    std::sort(blocks.begin(), blocks.end());
    std::vector<std::pair<uint32_t, uint32_t>> merged;
    merged.reserve(blocks.size());
    for (const auto& b : blocks) {
        if (!merged.empty() && b.first <= merged.back().second + 1)
            merged.back().second = std::max(merged.back().second, b.second);
        else
            merged.push_back(b);
    }
    const uint32_t start = merged.front().first - 1;
    const uint32_t end = merged.back().second;
    const uint32_t thick_start = cds_lo ? cds_lo - 1 : start;
    const uint32_t thick_end = cds_lo ? cds_hi : start;
    f.str(*chrom); f.put('\t'); f.u32(start); f.put('\t'); f.u32(end); f.put('\t');
    write_bed_name(f, r);
    f.str("\t0\t"); f.put(strand); f.put('\t');
    f.u32(thick_start); f.put('\t'); f.u32(thick_end);
    f.str("\t0,0,255\t"); f.u64(merged.size()); f.put('\t');
    for (size_t i = 0; i < merged.size(); ++i) {
        if (i) f.put(',');
        f.u32(merged[i].second - merged[i].first + 1);
    }
    f.str(",\t");
    for (size_t i = 0; i < merged.size(); ++i) {
        if (i) f.put(',');
        f.u32(merged[i].first - 1 - start);
    }
    f.str(",\n");
    f.maybe_flush();
}

void append_bed12_row(FastWriter& f, const DomainResult& r) {
    if (!r.mapped || r.no_domain_mode || !r.has_span) return;
    std::vector<std::pair<uint32_t, uint32_t>> blocks;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type != PlotFeatureType::CDS) continue;
        if (s.overlap != DomainOverlapKind::CODING_OVERLAP) continue;
        if (!s.has_overlap_coords) continue;
        blocks.emplace_back(s.domain_overlap_genomic_start,
                            s.domain_overlap_genomic_end);
    }
    if (blocks.empty()) return;
    std::sort(blocks.begin(), blocks.end());
    std::vector<std::pair<uint32_t, uint32_t>> merged;
    merged.reserve(blocks.size());
    for (const auto& b : blocks) {
        if (!merged.empty() && b.first <= merged.back().second)
            merged.back().second = std::max(merged.back().second, b.second);
        else
            merged.push_back(b);
    }
    blocks.swap(merged);

    uint32_t chrom_start = r.span.genomic_start - 1;
    uint32_t chrom_end   = r.span.genomic_end;
    f.str(r.span.chrom); f.put('\t'); f.u32(chrom_start); f.put('\t'); f.u32(chrom_end); f.put('\t');
    write_bed_name(f, r);
    f.str("\t0\t"); f.put(r.span.strand); f.put('\t');
    f.u32(chrom_start); f.put('\t'); f.u32(chrom_end);
    f.str("\t255,0,0\t"); f.u64(blocks.size()); f.put('\t');
    for (size_t i = 0; i < blocks.size(); ++i) {
        if (i) f.put(',');
        f.u32(blocks[i].second - blocks[i].first + 1);
    }
    f.str(",\t");
    for (size_t i = 0; i < blocks.size(); ++i) {
        if (i) f.put(',');
        f.u32(blocks[i].first - 1 - chrom_start);
    }
    f.str(",\n");
    f.maybe_flush();
}

void append_unmapped_row(FastWriter& f, const DomainResult& r) {
    if (r.mapped) return;
    const auto& u = r.unmapped;
    f.str(u.input_id); f.put('\t');
    f.str_or_na(u.protein_id); f.put('\t');
    if (r.domain.has_domain()) { f.u32(u.aa_start); f.put('\t'); f.u32(u.aa_end); }
    else f.str("NA\tNA");
    f.put('\t');
    f.str_or_na(u.domain_id); f.put('\t');
    f.str(u.reason); f.put('\n');
    f.maybe_flush();
}

void write_metadata_file(FastWriter& f,
                         OutputKind kind, bool bed12,
                         size_t total, size_t mapped,
                         size_t unmapped, size_t no_domain,
                         const output::RunInfo& info) {
    using output::json_string;
    f.str("{\n");
    f.str("  \"tool\": \"fastCDS\",\n");
    f.str("  \"version\": \""); f.str(FASTCDS_VERSION); f.str("\",\n");
    f.str("  \"command\": \"map\",\n");
    f.str("  \"timestamp_utc\": \""); f.str(iso8601_now()); f.str("\",\n");
    f.str("  \"output_kind\": \""); f.str(output_kind_to_cstr(kind)); f.str("\",\n");
    f.str("  \"bed12\": "); f.str(bed12 ? "true" : "false"); f.str(",\n");
    f.str("  \"annotation_source\": "); f.str(json_string(info.annotation_source)); f.str(",\n");
    f.str("  \"annotation_kind\": "); f.str(json_string(info.annotation_kind)); f.str(",\n");
    f.str("  \"annotation_size_bytes\": ");
    if (info.annotation_size_bytes >= 0) f.i64(info.annotation_size_bytes); else f.str("null");
    f.str(",\n");
    f.str("  \"index_format_version\": ");
    if (info.index_format_version > 0) f.u32(info.index_format_version); else f.str("null");
    f.str(",\n");
    f.str("  \"coordinate_conventions\": {\n");
    f.str("    \"bed\": \"0-based half-open\",\n");
    f.str("    \"tsv\": \"1-based inclusive (genomic and CDS nt)\",\n");
    f.str("    \"aa\": \"1-based inclusive\"\n");
    f.str("  },\n");
    f.str("  \"query_counts\": { \"total\": "); f.u64(total);
    f.str(", \"mapped\": "); f.u64(mapped);
    f.str(", \"unmapped\": "); f.u64(unmapped);
    f.str(", \"no_domain_mode\": "); f.u64(no_domain); f.str(" },\n");
    f.str("  \"cli\": [");
    for (size_t i = 0; i < info.cli.size(); ++i) {
        if (i) f.str(", ");
        f.str(json_string(info.cli[i]));
    }
    f.str("]\n");
    f.str("}\n");
}

// ----- One-shot writers -------------------------------------------------- //

ErrorCode write_summary(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kSummaryHeader);
    for (const auto& r : results) append_summary_row(f, r);
    return f.close_checked();
}

ErrorCode write_isoform_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kFeatureTsvHeader);
    for (const auto& r : results) append_isoform_rows(f, r);
    return f.close_checked();
}

ErrorCode write_coding_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kFeatureTsvHeader);
    for (const auto& r : results) append_coding_rows(f, r);
    return f.close_checked();
}

ErrorCode write_introns_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kFeatureTsvHeader);
    for (const auto& r : results) append_introns_rows(f, r);
    return f.close_checked();
}

ErrorCode write_coding_bed(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    for (const auto& r : results) append_coding_bed_rows(f, r);
    return f.close_checked();
}

ErrorCode write_introns_bed(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    for (const auto& r : results) append_introns_bed_rows(f, r);
    return f.close_checked();
}

ErrorCode write_bed12(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    for (const auto& r : results) append_bed12_row(f, r);
    return f.close_checked();
}

ErrorCode write_span_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kSpanTsvHeader);
    for (const auto& r : results) append_span_tsv_row(f, r);
    return f.close_checked();
}

ErrorCode write_isoform_bed(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    for (const auto& r : results) append_isoform_bed_row(f, r);
    return f.close_checked();
}

ErrorCode write_span_bed(const std::string& path, const std::vector<DomainResult>& results) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    for (const auto& r : results) append_span_bed_row(f, r);
    return f.close_checked();
}

ErrorCode write_unmapped(const std::string& path, const std::vector<DomainResult>& results) {
    bool any = false;
    for (const auto& r : results) if (!r.mapped) { any = true; break; }
    if (!any) return ErrorCode::SUCCESS;
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    f.str(kUnmappedHeader);
    for (const auto& r : results) append_unmapped_row(f, r);
    return f.close_checked();
}

ErrorCode write_metadata(const std::string& path,
                         OutputKind kind, bool bed12,
                         const std::vector<DomainResult>& results,
                         const output::RunInfo& info) {
    FastWriter f(path);
    if (!f.is_open()) { std::cerr << "Error: cannot open " << path << " for writing" << std::endl; return ErrorCode::FILE_NOT_FOUND; }
    size_t mapped = 0, unmapped = 0, no_domain = 0;
    for (const auto& r : results) {
        if (r.mapped) ++mapped; else ++unmapped;
        if (r.no_domain_mode) ++no_domain;
    }
    write_metadata_file(f, kind, bed12, results.size(), mapped, unmapped, no_domain, info);
    return f.close_checked();
}

} // namespace

namespace output {

std::string absolute_path(const std::string& path) {
    std::error_code ec;
    std::filesystem::path p = std::filesystem::absolute(path, ec);
    if (ec) return path;
    return p.lexically_normal().string();
}

long long file_size_or_unknown(const std::string& path) {
    std::error_code ec;
    auto n = std::filesystem::file_size(path, ec);
    return ec ? -1 : static_cast<long long>(n);
}

std::string json_string(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out += static_cast<char>(c);
                }
        }
    }
    return out + "\"";
}

ErrorCode write_all(const std::string& out_dir,
                    OutputKind kind,
                    const std::vector<DomainResult>& results,
                    const RunInfo& info,
                    bool also_bed12) {
    if (!ensure_dir(out_dir)) {
        std::cerr << "Error: cannot create output directory: " << out_dir << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }

    ErrorCode rc_summary    = ErrorCode::SUCCESS;
    ErrorCode rc_coding_tsv = ErrorCode::SUCCESS;
    ErrorCode rc_coding_bed = ErrorCode::SUCCESS;
    ErrorCode rc_introns_tsv = ErrorCode::SUCCESS;
    ErrorCode rc_introns_bed = ErrorCode::SUCCESS;
    ErrorCode rc_span_bed   = ErrorCode::SUCCESS;
    ErrorCode rc_span_tsv   = ErrorCode::SUCCESS;
    ErrorCode rc_isoform_bed = ErrorCode::SUCCESS;
    ErrorCode rc_isoform    = ErrorCode::SUCCESS;
    ErrorCode rc_bed12      = ErrorCode::SUCCESS;
    ErrorCode rc_unmapped   = ErrorCode::SUCCESS;
    ErrorCode rc_metadata   = ErrorCode::SUCCESS;

    const bool want_coding  = (kind == OutputKind::CODING  || kind == OutputKind::ALL);
    const bool want_introns = (kind == OutputKind::INTRONS || kind == OutputKind::ALL);
    const bool want_span    = (kind == OutputKind::SPAN    || kind == OutputKind::ALL);
    const bool want_isoform = (kind == OutputKind::ISOFORM || kind == OutputKind::ALL);
    const bool want_bed12   = (kind == OutputKind::ALL || also_bed12);

#ifdef USE_OPENMP
    #pragma omp parallel sections
#endif
    {
#ifdef USE_OPENMP
        #pragma omp section
#endif
        rc_summary = write_summary(join(out_dir, "domain_mapping_summary.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_coding)
            rc_coding_tsv = write_coding_tsv(join(out_dir, "domain_cds_segments.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_coding)
            rc_coding_bed = write_coding_bed(join(out_dir, "domain_cds_segments.bed"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_introns)
            rc_introns_tsv = write_introns_tsv(join(out_dir, "domain_introns.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_introns)
            rc_introns_bed = write_introns_bed(join(out_dir, "domain_introns.bed"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_span)
            rc_span_bed = write_span_bed(join(out_dir, "domain_span_with_introns.bed"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_span)
            rc_span_tsv = write_span_tsv(join(out_dir, "domain_span_with_introns.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_isoform)
            rc_isoform = write_isoform_tsv(join(out_dir, "isoform_structure.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_isoform)
            rc_isoform_bed = write_isoform_bed(join(out_dir, "isoform_structure.bed"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_bed12)
            rc_bed12 = write_bed12(join(out_dir, "domain_blocks.bed"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        rc_unmapped = write_unmapped(join(out_dir, "unmapped_domains.tsv"), results);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        rc_metadata = write_metadata(join(out_dir, "run_metadata.json"), kind,
                                     want_bed12, results, info);
    }

    for (ErrorCode rc : {rc_summary, rc_coding_tsv, rc_coding_bed,
                         rc_introns_tsv, rc_introns_bed, rc_span_bed, rc_span_tsv,
                         rc_isoform, rc_isoform_bed, rc_bed12, rc_unmapped, rc_metadata}) {
        if (rc != ErrorCode::SUCCESS) return rc;
    }
    return ErrorCode::SUCCESS;
}

// --------------------------- StreamingWriter ----------------------------- //

StreamingWriter::StreamingWriter(std::string out_dir, OutputKind kind, bool also_bed12)
    : out_dir_(std::move(out_dir)), kind_(kind), also_bed12_(also_bed12) {}

StreamingWriter::~StreamingWriter() = default;

ErrorCode StreamingWriter::open() {
    if (!ensure_dir(out_dir_)) {
        std::cerr << "Error: cannot create output directory: " << out_dir_ << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }

    auto open_with_header = [&](std::unique_ptr<FastWriter>& s, const char* name, const char* header) {
        std::string p = join(out_dir_, name);
        s = std::make_unique<FastWriter>(p);
        if (!s->is_open()) {
            std::cerr << "Error: cannot open " << p << " for writing" << std::endl;
            return false;
        }
        if (header) s->str(header);
        return true;
    };

    if (!open_with_header(summary_, "domain_mapping_summary.tsv", kSummaryHeader))
        return ErrorCode::FILE_NOT_FOUND;

    if (kind_ == OutputKind::CODING || kind_ == OutputKind::ALL) {
        if (!open_with_header(coding_tsv_, "domain_cds_segments.tsv", kFeatureTsvHeader))
            return ErrorCode::FILE_NOT_FOUND;
        if (!open_with_header(coding_bed_, "domain_cds_segments.bed", nullptr))
            return ErrorCode::FILE_NOT_FOUND;
    }
    if (kind_ == OutputKind::INTRONS || kind_ == OutputKind::ALL) {
        if (!open_with_header(introns_tsv_, "domain_introns.tsv", kFeatureTsvHeader))
            return ErrorCode::FILE_NOT_FOUND;
        if (!open_with_header(introns_bed_, "domain_introns.bed", nullptr))
            return ErrorCode::FILE_NOT_FOUND;
    }
    if (kind_ == OutputKind::SPAN || kind_ == OutputKind::ALL) {
        if (!open_with_header(span_bed_, "domain_span_with_introns.bed", nullptr))
            return ErrorCode::FILE_NOT_FOUND;
        if (!open_with_header(span_tsv_, "domain_span_with_introns.tsv", kSpanTsvHeader))
            return ErrorCode::FILE_NOT_FOUND;
    }
    if (kind_ == OutputKind::ISOFORM || kind_ == OutputKind::ALL) {
        if (!open_with_header(isoform_tsv_, "isoform_structure.tsv", kFeatureTsvHeader))
            return ErrorCode::FILE_NOT_FOUND;
        if (!open_with_header(isoform_bed_, "isoform_structure.bed", nullptr))
            return ErrorCode::FILE_NOT_FOUND;
    }
    if (kind_ == OutputKind::ALL || also_bed12_) {
        if (!open_with_header(bed12_, "domain_blocks.bed", nullptr))
            return ErrorCode::FILE_NOT_FOUND;
    }

    opened_ = true;
    return ErrorCode::SUCCESS;
}

void StreamingWriter::ensure_unmapped_stream() {
    if (unmapped_) return;
    unmapped_ = std::make_unique<FastWriter>(join(out_dir_, "unmapped_domains.tsv"));
    if (unmapped_->is_open()) {
        unmapped_->str(kUnmappedHeader);
    }
}

void StreamingWriter::append(const std::vector<DomainResult>& chunk) {
    bool has_unmapped = false;
    for (const auto& r : chunk) {
        ++total_;
        if (r.mapped) ++mapped_;
        else { ++n_unmapped_; has_unmapped = true; }
        if (r.no_domain_mode) ++no_domain_;
    }
    if (has_unmapped) ensure_unmapped_stream();

    const bool want_coding  = (kind_ == OutputKind::CODING  || kind_ == OutputKind::ALL);
    const bool want_introns = (kind_ == OutputKind::INTRONS || kind_ == OutputKind::ALL);
    const bool want_span    = (kind_ == OutputKind::SPAN    || kind_ == OutputKind::ALL);
    const bool want_isoform = (kind_ == OutputKind::ISOFORM || kind_ == OutputKind::ALL);
    const bool want_bed12   = (kind_ == OutputKind::ALL || also_bed12_);

    // Write each open stream concurrently across OpenMP sections (Bug 4 fix).
#ifdef USE_OPENMP
    #pragma omp parallel sections
#endif
    {
#ifdef USE_OPENMP
        #pragma omp section
#endif
        for (const auto& r : chunk) append_summary_row(*summary_, r);

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_coding) {
            for (const auto& r : chunk) append_coding_rows(*coding_tsv_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_coding) {
            for (const auto& r : chunk) append_coding_bed_rows(*coding_bed_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_introns) {
            for (const auto& r : chunk) append_introns_rows(*introns_tsv_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_introns) {
            for (const auto& r : chunk) append_introns_bed_rows(*introns_bed_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_span) {
            for (const auto& r : chunk) append_span_bed_row(*span_bed_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_span) {
            for (const auto& r : chunk) append_span_tsv_row(*span_tsv_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_isoform) {
            for (const auto& r : chunk) append_isoform_rows(*isoform_tsv_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_isoform) {
            for (const auto& r : chunk) append_isoform_bed_row(*isoform_bed_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (want_bed12) {
            for (const auto& r : chunk) append_bed12_row(*bed12_, r);
        }

#ifdef USE_OPENMP
        #pragma omp section
#endif
        if (has_unmapped && unmapped_ && unmapped_->is_open()) {
            for (const auto& r : chunk) {
                if (!r.mapped) append_unmapped_row(*unmapped_, r);
            }
        }
    }
}

ErrorCode StreamingWriter::finalize(const RunInfo& info) {
    ErrorCode rc = ErrorCode::SUCCESS;
    auto close_one = [&](std::unique_ptr<FastWriter>& s) {
        if (s) {
            if (!s->is_open()) {
                std::cerr << "Error: cannot open " << s->path() << " for writing" << std::endl;
                rc = ErrorCode::WRITE_ERROR;
            } else {
                ErrorCode r = s->close_checked();
                if (r != ErrorCode::SUCCESS) rc = r;
            }
        }
    };
    close_one(summary_);
    close_one(coding_tsv_);
    close_one(coding_bed_);
    close_one(introns_tsv_);
    close_one(introns_bed_);
    close_one(span_bed_);
    close_one(span_tsv_);
    close_one(isoform_tsv_);
    close_one(isoform_bed_);
    close_one(bed12_);
    close_one(unmapped_);

    {
        std::string mpath = join(out_dir_, "run_metadata.json");
        FastWriter m(mpath);
        if (!m.is_open()) {
            std::cerr << "Error: cannot open " << mpath << " for writing" << std::endl;
            return ErrorCode::FILE_NOT_FOUND;
        }
        write_metadata_file(m, kind_, kind_ == OutputKind::ALL || also_bed12_,
                            total_, mapped_, n_unmapped_, no_domain_, info);
        ErrorCode r = m.close_checked();
        if (r != ErrorCode::SUCCESS) rc = r;
    }
    return rc;
}

} // namespace output
