#include "version.hpp"
#include "output_writer.hpp"
#include "utils.hpp"
#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <sstream>
#include <sys/stat.h>
#include <ctime>
#include <iomanip>
#include <vector>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace {

// Stock ofstreams use a ~8 KB stdio buffer, which means a million-row TSV
// hits write() ~hundreds of thousands of times. Bumping to 1 MiB cuts the
// syscall count by ~100×; on NVMe SSDs that's a noticeable wall-time win
// because each write() also entails a memcpy through the libc buffer.
//
// `pubsetbuf` must be called before the file is opened — that's why we
// can't just do `std::ofstream f(path)` and tweak after.
constexpr std::streamsize kWriteBufferBytes = 1 << 20;  // 1 MiB

class BufferedOfstream : public std::ofstream {
public:
    explicit BufferedOfstream(const std::string& path)
        : buf_(kWriteBufferBytes) {
        rdbuf()->pubsetbuf(buf_.data(), static_cast<std::streamsize>(buf_.size()));
        open(path);
    }

    // Without this, ~ofstream() runs AFTER buf_ destructs (derived members
    // first, then base) — by then the filebuf is pointing at freed memory
    // and the implicit flush writes garbage / nothing. Force the flush
    // here while buf_ is still alive.
    ~BufferedOfstream() override {
        if (is_open()) close();
    }
private:
    std::vector<char> buf_;
};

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

// Close an output and check it was written whole: a failed write (disk full,
// I/O error) leaves the stream failed, and close() fails if its final flush
// does. "Wrote" is printed only for a complete file.
ErrorCode close_checked(std::ofstream& f, const std::string& path) {
    f.close();
    if (f.fail()) {
        std::cerr << "Error: could not write " << path
                  << " completely (disk full or I/O error)" << std::endl;
        return ErrorCode::WRITE_ERROR;
    }
    std::cerr << "Wrote " << path << std::endl;
    return ErrorCode::SUCCESS;
}

void w_int_or_na(std::ostream& f, uint32_t v) {
    if (v == 0) f << "NA"; else f << v;
}

void w_str_or_na(std::ostream& f, const std::string& s) {
    if (s.empty()) f << "NA"; else f << s;
}

void w_double(std::ostream& f, double v) {
    f << std::fixed << std::setprecision(4) << v;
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

std::string output_kind_to_string(OutputKind k) {
    switch (k) {
        case OutputKind::CODING:  return "coding";
        case OutputKind::INTRONS: return "introns";
        case OutputKind::SPAN:    return "span";
        case OutputKind::ISOFORM: return "isoform";
        case OutputKind::ALL:     return "all";
    }
    return "unknown";
}

std::string bed_name(const DomainResult& r) {
    std::ostringstream oss;
    // Prefer the resolved protein id (set in summary) so ENST queries still
    // get a meaningful name; fall back to the raw input.
    const std::string& pid = r.summary.protein_id.empty()
        ? r.domain.protein_id : r.summary.protein_id;
    oss << pid;
    if (!r.domain.domain_id.empty()) oss << "_" << r.domain.domain_id;
    if (r.domain.has_domain()) oss << "_" << r.domain.start << "-" << r.domain.end;
    else oss << "_no_domain";
    return oss.str();
}

// ----- Headers ----------------------------------------------------------- //

// One row per query, in reading order: the query and what it resolved to;
// the requested range and how much of it map projected; where; the annotated
// CDS of the transcript; the domain's exon / intron architecture.
const char* kSummaryHeader =
"input_id\tinput_id_type\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"aa_start\taa_end\trequested_length_nt\tmapped_length_nt\tmap_completeness\tmap_incomplete_reason\t"
"mapped_genomic_start\tmapped_genomic_end\tn_coding_segments\t"
"gtf_protein_length_aa\tcds_start_phase\tcds_incomplete\tcds_length_mismatch\tcds_nt_remainder\t"
"is_mane_select\tis_ensembl_canonical\t"
"is_single_cds_segment\tn_introns_spanned\tspanned_intron_nt\tfraction_domain_in_largest_cds_segment\n";

// Header + columns shared by isoform_structure.tsv, domain_cds_segments.tsv, domain_introns.tsv.
const char* kFeatureTsvHeader =
"input_id\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"is_mane_select\tis_ensembl_canonical\t"
"feature_type\tfeature_id\tfeature_part\tgtf_exon_number\t"
"feature_genomic_start\tfeature_genomic_end\tfeature_length_nt\t"
"feature_order_genomic\tfeature_order_transcript\t"
"cds_nt_start\tcds_nt_end\taa_start_encoded\taa_end_encoded\t"
"overlaps_domain\tfraction_of_domain_in_cds_segment\tfraction_of_cds_segment_in_domain\t"
"plot_group\n";

// domain_span_with_introns.tsv: the rows of domain_span_with_introns.bed with
// the query's identity and requested range, 1-based inclusive. The span's
// metrics (lengths, segments, introns) are in the summary.
const char* kSpanTsvHeader =
"input_id\tprotein_id\ttranscript_id\tgene_id\tgene_name\tchrom\tstrand\t"
"aa_start\taa_end\tspan_genomic_start\tspan_genomic_end\n";

const char* kUnmappedHeader =
"input_id\tprotein_id\taa_start\taa_end\tdomain_id\treason\n";

// ----- Per-result append helpers ----------------------------------------- //
// Each helper writes the rows produced by ONE DomainResult to the given
// stream. They are shared by both the one-shot write_all() path and the
// streaming StreamingWriter so that the on-disk format stays identical.

void append_summary_row(std::ostream& f, const DomainResult& r) {
    const bool range = r.domain.has_domain();
    if (!r.mapped) {
        // Refused query: what map had resolved before refusing it (ids
        // version stripped, as in every other row and in unmapped_domains.tsv;
        // see DomainResult::refused_known); NA for the rest.
        const auto& k = r.summary;
        const bool cds = r.refused_known >= 2;
        f << r.domain.input_id << "\t";
        w_str_or_na(f, r.refused_known >= 1 ? k.input_id_type : std::string());
        f << "\t"; w_str_or_na(f, r.unmapped.protein_id);
        f << "\t"; w_str_or_na(f, r.unmapped.transcript_id);
        if (cds) {
            f << "\t"; w_str_or_na(f, k.gene_id);
            f << "\t"; w_str_or_na(f, k.gene_name);
            f << "\t" << k.chrom << "\t" << k.strand << "\t";
        } else {
            f << "\tNA\tNA\tNA\tNA\t";
        }
        if (range) {
            f << r.domain.start << "\t" << r.domain.end
              << "\t" << ((r.domain.end - r.domain.start + 1) * 3) << "\t0";
        } else {
            f << "NA\tNA\tNA\tNA";
        }
        f << "\tunmapped\t" << r.unmapped.reason
          << "\tNA\tNA\t0";                                  // coordinates, segments
        if (cds) {                                             // CDS of the GTF
            f << "\t" << k.protein_length_aa
              << "\t" << static_cast<int>(k.cds_start_phase)
              << "\t"; w_str_or_na(f, k.cds_incomplete);
            f << "\t" << (k.cds_length_mismatch ? "true" : "false")
              << "\t" << static_cast<int>(k.cds_nt_remainder)
              << "\t" << tribool_to_string(k.is_mane_select)
              << "\t" << tribool_to_string(k.is_ensembl_canonical);
        } else {
            f << "\tNA\tNA\tNA\tNA\tNA\tNA\tNA";
        }
        f << "\tNA\tNA\tNA\tNA\n";                           // architecture
        return;
    }
    const auto& s = r.summary;
    f << s.input_id << "\t";
    w_str_or_na(f, s.input_id_type);
    f << "\t"; w_str_or_na(f, s.protein_id);
    f << "\t" << s.transcript_id << "\t";
    w_str_or_na(f, s.gene_id);
    f << "\t"; w_str_or_na(f, s.gene_name);
    f << "\t" << s.chrom << "\t" << s.strand << "\t";
    // requested range and its projection. map_completeness /
    // map_incomplete_reason come from fully_mapped: complete, partial (range
    // clipped by the annotated CDS: past its end, or on the partial first
    // codon), structure_only (no aa range).
    if (s.no_domain_mode) {
        f << "NA\tNA\tNA\tNA\tstructure_only\t-\tNA\tNA\tNA";
    } else {
        f << s.aa_start << "\t" << s.aa_end
          << "\t" << s.domain_length_nt << "\t" << s.mapped_length_nt
          << "\t" << (s.fully_mapped ? "complete\t-" : "partial\tgtf_incomplete")
          << "\t" << s.domain_genomic_start << "\t" << s.domain_genomic_end
          << "\t" << s.n_coding_segments;
    }
    // the annotated CDS of the transcript
    f << "\t" << s.protein_length_aa
      << "\t" << static_cast<int>(s.cds_start_phase)
      << "\t"; w_str_or_na(f, s.cds_incomplete);
    f << "\t" << (s.cds_length_mismatch ? "true" : "false")
      << "\t" << static_cast<int>(s.cds_nt_remainder)
      << "\t" << tribool_to_string(s.is_mane_select)
      << "\t" << tribool_to_string(s.is_ensembl_canonical);
    // the domain's architecture. NA for no-domain queries (nothing to count).
    if (s.no_domain_mode) {
        f << "\tNA\tNA\tNA\tNA";
    } else {
        f << "\t" << (s.is_single_cds_segment ? "true" : "false")
          << "\t" << s.n_introns_spanned
          << "\t" << s.intron_burden_nt
          << "\t"; w_double(f, s.fraction_domain_in_largest_cds_segment);
    }
    f << "\n";
}

void write_feature_tsv_row(std::ostream& f, const IsoformSegmentRow& s) {
    f << s.input_id << "\t";
    w_str_or_na(f, s.protein_id); f << "\t";
    w_str_or_na(f, s.transcript_id); f << "\t";
    w_str_or_na(f, s.gene_id); f << "\t";
    w_str_or_na(f, s.gene_name); f << "\t";
    f << s.chrom << "\t" << s.strand << "\t"
      << tribool_to_string(s.is_mane_select) << "\t"
      << tribool_to_string(s.is_ensembl_canonical) << "\t"
      << plot_feature_to_string(s.feature_type) << "\t"
      << s.feature_id << "\t"
      << s.feature_part << "\t";
    w_int_or_na(f, s.exon_number); f << "\t"
      << s.feature_genomic_start << "\t" << s.feature_genomic_end << "\t"
      << s.feature_length_nt << "\t"
      << s.feature_order_genomic << "\t" << s.feature_order_transcript << "\t";
    if (s.has_cds_coords) {
        f << s.cds_nt_start << "\t" << s.cds_nt_end << "\t"
          << s.aa_start_encoded << "\t" << s.aa_end_encoded;
    } else {
        f << "NA\tNA\tNA\tNA";
    }
    f << "\t";
    if (s.no_domain_mode) f << "NA";
    else f << overlap_kind_to_string(s.overlap);
    f << "\t";
    if (!s.no_domain_mode && s.has_overlap_coords) {
        w_double(f, s.fraction_of_domain_in_cds_segment); f << "\t";
        w_double(f, s.fraction_of_cds_segment_in_domain);
    } else {
        f << "NA\tNA";
    }
    f << "\t" << s.plot_group << "\n";
}

void append_isoform_rows(std::ostream& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) write_feature_tsv_row(f, s);
}

void append_coding_rows(std::ostream& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::CDS) write_feature_tsv_row(f, s);
    }
}

void append_introns_rows(std::ostream& f, const DomainResult& r) {
    if (!r.mapped) return;
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::INTRON) write_feature_tsv_row(f, s);
    }
}

void append_coding_bed_rows(std::ostream& f, const DomainResult& r) {
    if (!r.mapped || r.no_domain_mode) return;
    std::string name = bed_name(r);
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type != PlotFeatureType::CDS) continue;
        if (s.overlap != DomainOverlapKind::CODING_OVERLAP) continue;
        f << s.chrom << "\t" << (s.feature_genomic_start - 1) << "\t" << s.feature_genomic_end
          << "\t" << name << "\t0\t" << s.strand << "\n";
    }
}

void append_introns_bed_rows(std::ostream& f, const DomainResult& r) {
    if (!r.mapped || r.no_domain_mode) return;
    std::string name = bed_name(r);
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type != PlotFeatureType::INTRON) continue;
        if (s.overlap != DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN) continue;
        f << s.chrom << "\t" << (s.feature_genomic_start - 1) << "\t" << s.feature_genomic_end
          << "\t" << name << "\t0\t" << s.strand << "\n";
    }
}

void append_span_bed_row(std::ostream& f, const DomainResult& r) {
    if (!r.mapped || !r.has_span) return;
    std::string name = bed_name(r);
    const auto& s = r.span;
    f << s.chrom << "\t" << (s.genomic_start - 1) << "\t" << s.genomic_end
      << "\t" << name << "\t0\t" << s.strand << "\n";
}

void append_span_tsv_row(std::ostream& f, const DomainResult& r) {
    if (!r.mapped || !r.has_span) return;
    const auto& s = r.summary;
    f << s.input_id << "\t";
    w_str_or_na(f, s.protein_id);
    f << "\t" << s.transcript_id << "\t";
    w_str_or_na(f, s.gene_id);
    f << "\t"; w_str_or_na(f, s.gene_name);
    f << "\t" << r.span.chrom << "\t" << r.span.strand << "\t";
    if (s.no_domain_mode) f << "NA\tNA";
    else f << s.aa_start << "\t" << s.aa_end;
    f << "\t" << r.span.genomic_start << "\t" << r.span.genomic_end << "\n";
}

// isoform_structure.bed: the transcript of every mapped query (structure-only
// ones included) as one BED12 row: blocks are the exons (the 5'UTR / CDS /
// 3'UTR rows of isoform_structure.tsv, adjacent and overlapping pieces
// joined), introns the gaps between them, thickStart..thickEnd the CDS.
void append_isoform_bed_row(std::ostream& f, const DomainResult& r) {
    if (!r.mapped) return;
    std::vector<std::pair<uint32_t, uint32_t>> blocks;
    uint32_t cds_lo = 0, cds_hi = 0;
    std::string chrom;
    char strand = '.';
    for (const auto& s : r.isoform_segments) {
        if (s.feature_type == PlotFeatureType::INTRON) continue;
        blocks.emplace_back(s.feature_genomic_start, s.feature_genomic_end);
        chrom = s.chrom;
        strand = s.strand;
        if (s.feature_type == PlotFeatureType::CDS) {
            if (cds_lo == 0 || s.feature_genomic_start < cds_lo) cds_lo = s.feature_genomic_start;
            if (s.feature_genomic_end > cds_hi) cds_hi = s.feature_genomic_end;
        }
    }
    if (blocks.empty()) return;
    std::sort(blocks.begin(), blocks.end());
    std::vector<std::pair<uint32_t, uint32_t>> merged;
    for (const auto& b : blocks) {
        if (!merged.empty() && b.first <= merged.back().second + 1)
            merged.back().second = std::max(merged.back().second, b.second);
        else
            merged.push_back(b);
    }
    const uint32_t start = merged.front().first - 1;   // 0-based
    const uint32_t end = merged.back().second;          // half-open
    const uint32_t thick_start = cds_lo ? cds_lo - 1 : start;
    const uint32_t thick_end = cds_lo ? cds_hi : start;
    f << chrom << "\t" << start << "\t" << end << "\t" << bed_name(r) << "\t0\t"
      << strand << "\t" << thick_start << "\t" << thick_end << "\t0,0,255\t"
      << merged.size() << "\t";
    for (size_t i = 0; i < merged.size(); ++i) {
        if (i) f << ",";
        f << (merged[i].second - merged[i].first + 1);
    }
    f << ",\t";
    for (size_t i = 0; i < merged.size(); ++i) {
        if (i) f << ",";
        f << (merged[i].first - 1 - start);
    }
    f << ",\n";
}

void append_bed12_row(std::ostream& f, const DomainResult& r) {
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
    // BED12 blocks must not overlap: coding_overlap rows of two CDS lines that
    // share a genome base (a -1 programmed frameshift, PEG10) give two blocks
    // over that base. Merge overlapping blocks only (adjacent ones stay apart);
    // the coding rows in domain_cds_segments keep both.
    std::vector<std::pair<uint32_t, uint32_t>> merged;
    for (const auto& b : blocks) {
        if (!merged.empty() && b.first <= merged.back().second)
            merged.back().second = std::max(merged.back().second, b.second);
        else
            merged.push_back(b);
    }
    blocks.swap(merged);

    uint32_t chrom_start = r.span.genomic_start - 1; // 0-based
    uint32_t chrom_end   = r.span.genomic_end;       // half-open
    std::string name = bed_name(r);
    f << r.span.chrom << "\t" << chrom_start << "\t" << chrom_end << "\t"
      << name << "\t0\t" << r.span.strand << "\t"
      << chrom_start << "\t" << chrom_end << "\t"
      << "255,0,0\t" << blocks.size() << "\t";
    for (size_t i = 0; i < blocks.size(); ++i) {
        if (i) f << ",";
        f << (blocks[i].second - blocks[i].first + 1);
    }
    f << ",\t";
    for (size_t i = 0; i < blocks.size(); ++i) {
        if (i) f << ",";
        f << (blocks[i].first - 1 - chrom_start);
    }
    f << ",\n";
}

void append_unmapped_row(std::ostream& f, const DomainResult& r) {
    if (r.mapped) return;
    const auto& u = r.unmapped;
    f << u.input_id << "\t";
    w_str_or_na(f, u.protein_id);     // NA (not empty) for a non-coding transcript
    f << "\t";
    if (r.domain.has_domain()) f << u.aa_start << "\t" << u.aa_end;
    else f << "NA\tNA";
    f << "\t";
    w_str_or_na(f, u.domain_id);
    f << "\t" << u.reason << "\n";
}

void write_metadata_file(std::ostream& f,
                         OutputKind kind, bool bed12,
                         size_t total, size_t mapped,
                         size_t unmapped, size_t no_domain,
                         const output::RunInfo& info) {
    using output::json_string;
    f << "{\n";
    f << "  \"tool\": \"fastCDS\",\n";
    f << "  \"version\": \"" << FASTCDS_VERSION << "\",\n";
    f << "  \"command\": \"map\",\n";
    f << "  \"timestamp_utc\": \"" << iso8601_now() << "\",\n";
    f << "  \"output_kind\": \"" << output_kind_to_string(kind) << "\",\n";
    f << "  \"bed12\": " << (bed12 ? "true" : "false") << ",\n";
    f << "  \"annotation_source\": " << json_string(info.annotation_source) << ",\n";
    f << "  \"annotation_kind\": " << json_string(info.annotation_kind) << ",\n";
    f << "  \"annotation_size_bytes\": ";
    if (info.annotation_size_bytes >= 0) f << info.annotation_size_bytes; else f << "null";
    f << ",\n";
    f << "  \"index_format_version\": ";
    if (info.index_format_version > 0) f << info.index_format_version; else f << "null";
    f << ",\n";
    f << "  \"coordinate_conventions\": {\n";
    f << "    \"bed\": \"0-based half-open\",\n";
    f << "    \"tsv\": \"1-based inclusive (genomic and CDS nt)\",\n";
    f << "    \"aa\": \"1-based inclusive\"\n";
    f << "  },\n";
    f << "  \"query_counts\": { \"total\": " << total
      << ", \"mapped\": " << mapped
      << ", \"unmapped\": " << unmapped
      << ", \"no_domain_mode\": " << no_domain << " },\n";
    f << "  \"cli\": [";
    for (size_t i = 0; i < info.cli.size(); ++i) {
        if (i) f << ", ";
        f << json_string(info.cli[i]);
    }
    f << "]\n";
    f << "}\n";
}

// ----- One-shot writers (delegate to the per-result helpers) ------------- //
// Each writer is a simple sequential loop. The caller's `parallel sections`
// in write_all() runs the 7+ files concurrently on different threads, which
// is where the speedup actually comes from at scale.
//
// (An earlier per-thread-buffer experiment was reverted: when called from
// inside `parallel sections`, OpenMP nested parallelism is off by default,
// so the inner parallel collapsed to single-threaded and added overhead
// without gain. See git history for the failed prototype.)

ErrorCode write_summary(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kSummaryHeader;
    for (const auto& r : results) append_summary_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_isoform_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kFeatureTsvHeader;
    for (const auto& r : results) append_isoform_rows(f, r);
    return close_checked(f, path);
}

ErrorCode write_coding_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kFeatureTsvHeader;
    for (const auto& r : results) append_coding_rows(f, r);
    return close_checked(f, path);
}

ErrorCode write_introns_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kFeatureTsvHeader;
    for (const auto& r : results) append_introns_rows(f, r);
    return close_checked(f, path);
}

ErrorCode write_coding_bed(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    for (const auto& r : results) append_coding_bed_rows(f, r);
    return close_checked(f, path);
}

ErrorCode write_introns_bed(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    for (const auto& r : results) append_introns_bed_rows(f, r);
    return close_checked(f, path);
}

ErrorCode write_bed12(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    for (const auto& r : results) append_bed12_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_span_tsv(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kSpanTsvHeader;
    for (const auto& r : results) append_span_tsv_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_isoform_bed(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    for (const auto& r : results) append_isoform_bed_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_span_bed(const std::string& path, const std::vector<DomainResult>& results) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    for (const auto& r : results) append_span_bed_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_unmapped(const std::string& path, const std::vector<DomainResult>& results) {
    bool any = false;
    for (const auto& r : results) if (!r.mapped) { any = true; break; }
    if (!any) return ErrorCode::SUCCESS;
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    f << kUnmappedHeader;
    for (const auto& r : results) append_unmapped_row(f, r);
    return close_checked(f, path);
}

ErrorCode write_metadata(const std::string& path,
                         OutputKind kind, bool bed12,
                         const std::vector<DomainResult>& results,
                         const output::RunInfo& info) {
    BufferedOfstream f(path);
    if (!f.is_open()) {
        std::cerr << "Error: cannot open " << path << " for writing" << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    size_t mapped = 0, unmapped = 0, no_domain = 0;
    for (const auto& r : results) {
        if (r.mapped) ++mapped; else ++unmapped;
        if (r.no_domain_mode) ++no_domain;
    }
    write_metadata_file(f, kind, bed12, results.size(), mapped, unmapped, no_domain, info);
    return close_checked(f, path);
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

    // Each output file is an independent pass over results_, so write them
    // concurrently when OpenMP is available. When OMP is off, sections
    // collapse to sequential execution.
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

    auto open_with_header = [&](std::ofstream& s, const char* name, const char* header) {
        s.open(join(out_dir_, name));
        if (!s.is_open()) {
            std::cerr << "Error: cannot open " << join(out_dir_, name) << " for writing" << std::endl;
            return false;
        }
        if (header) s << header;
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
    unmapped_ = std::make_unique<std::ofstream>(join(out_dir_, "unmapped_domains.tsv"));
    if (unmapped_->is_open()) {
        *unmapped_ << kUnmappedHeader;
    }
}

void StreamingWriter::append(const std::vector<DomainResult>& chunk) {
    for (const auto& r : chunk) {
        ++total_;
        if (r.mapped) ++mapped_; else ++n_unmapped_;
        if (r.no_domain_mode) ++no_domain_;

        append_summary_row(summary_, r);

        if (kind_ == OutputKind::CODING || kind_ == OutputKind::ALL) {
            append_coding_rows(coding_tsv_, r);
            append_coding_bed_rows(coding_bed_, r);
        }
        if (kind_ == OutputKind::INTRONS || kind_ == OutputKind::ALL) {
            append_introns_rows(introns_tsv_, r);
            append_introns_bed_rows(introns_bed_, r);
        }
        if (kind_ == OutputKind::SPAN || kind_ == OutputKind::ALL) {
            append_span_bed_row(span_bed_, r);
            append_span_tsv_row(span_tsv_, r);
        }
        if (kind_ == OutputKind::ISOFORM || kind_ == OutputKind::ALL) {
            append_isoform_rows(isoform_tsv_, r);
            append_isoform_bed_row(isoform_bed_, r);
        }
        if (kind_ == OutputKind::ALL || also_bed12_) {
            append_bed12_row(bed12_, r);
        }
        if (!r.mapped) {
            ensure_unmapped_stream();
            append_unmapped_row(*unmapped_, r);
        }
    }
}

ErrorCode StreamingWriter::finalize(const RunInfo& info) {
    ErrorCode rc = ErrorCode::SUCCESS;
    auto close_and_log = [&](std::ofstream& s, const char* name) {
        if (s.is_open()) {
            ErrorCode r = close_checked(s, join(out_dir_, name));
            if (r != ErrorCode::SUCCESS) rc = r;
        }
    };
    close_and_log(summary_,     "domain_mapping_summary.tsv");
    close_and_log(coding_tsv_,  "domain_cds_segments.tsv");
    close_and_log(coding_bed_,  "domain_cds_segments.bed");
    close_and_log(introns_tsv_, "domain_introns.tsv");
    close_and_log(introns_bed_, "domain_introns.bed");
    close_and_log(span_bed_,    "domain_span_with_introns.bed");
    close_and_log(span_tsv_,    "domain_span_with_introns.tsv");
    close_and_log(isoform_tsv_, "isoform_structure.tsv");
    close_and_log(isoform_bed_, "isoform_structure.bed");
    close_and_log(bed12_,       "domain_blocks.bed");
    if (unmapped_) {
        if (!unmapped_->is_open()) {
            std::cerr << "Error: cannot open " << join(out_dir_, "unmapped_domains.tsv")
                      << " for writing" << std::endl;
            rc = ErrorCode::WRITE_ERROR;
        } else {
            close_and_log(*unmapped_, "unmapped_domains.tsv");
        }
    }

    {
        std::string mpath = join(out_dir_, "run_metadata.json");
        std::ofstream m(mpath);
        if (!m.is_open()) {
            std::cerr << "Error: cannot open " << mpath << " for writing" << std::endl;
            return ErrorCode::FILE_NOT_FOUND;
        }
        write_metadata_file(m, kind_, kind_ == OutputKind::ALL || also_bed12_,
                            total_, mapped_, n_unmapped_, no_domain_, info);
        ErrorCode r = close_checked(m, mpath);
        if (r != ErrorCode::SUCCESS) rc = r;
    }
    return rc;
}

} // namespace output
