#ifndef GTF_PARSER_HPP
#define GTF_PARSER_HPP

#include "common.hpp"
#include <string_view>

// Legacy/public interval struct retained for compatibility where needed.
struct GenomicInterval {
    std::string chromosome;
    uint32_t start;
    uint32_t end;
    char strand;
    uint8_t phase;
    FeatureType feature_type;
    FeaturePriority priority;
    std::string transcript_id;
    std::string gene_id;
    std::string gene_name;
    uint32_t exon_number;

    GenomicInterval() : start(0), end(0), strand('+'), phase(0),
                       feature_type(FeatureType::EXON), priority(FeaturePriority::EXON),
                       exon_number(0) {}

    GenomicInterval(const std::string& chr, uint32_t s, uint32_t e,
                   char str, uint8_t ph, FeatureType type,
                   const std::string& tx_id = "", const std::string& g_id = "",
                   const std::string& g_name = "", uint32_t ex_num = 0)
        : chromosome(chr), start(s), end(e), strand(str), phase(ph),
          feature_type(type), transcript_id(tx_id), gene_id(g_id),
          gene_name(g_name), exon_number(ex_num) {
        set_priority_from_type();
    }

    void set_priority_from_type() {
        switch (feature_type) {
            case FeatureType::INTRON: priority = FeaturePriority::INTRON; break;
            case FeatureType::EXON: priority = FeaturePriority::EXON; break;
            case FeatureType::CDS: priority = FeaturePriority::CDS; break;
            case FeatureType::START_CODON: priority = FeaturePriority::START_CODON; break;
            case FeatureType::STOP_CODON: priority = FeaturePriority::STOP_CODON; break;
            default: priority = FeaturePriority::EXON; break;
        }
    }

    bool operator<(const GenomicInterval& other) const {
        if (chromosome != other.chromosome) return chromosome < other.chromosome;
        if (start != other.start) return start < other.start;
        if (end != other.end) return end < other.end;
        return static_cast<int>(priority) < static_cast<int>(other.priority);
    }
};

// Compact 16-byte POD interval stored in flat CSR pools (exon_pool_ / cds_pool_).
struct CompactInterval {
    uint32_t start = 0;
    uint32_t end = 0;
    uint32_t exon_number = 0;
    uint8_t phase = 0;
    uint8_t feature_type = 0; // 1 = EXON, 2 = CDS
    uint16_t reserved = 0;

    bool operator<(const CompactInterval& o) const {
        if (start != o.start) return start < o.start;
        if (end != o.end) return end < o.end;
        return feature_type < o.feature_type;
    }
};
static_assert(sizeof(CompactInterval) == 16, "CompactInterval must be 16 bytes");

struct GeneStructure {
    std::string gene_id;
    std::string chromosome;
    char strand;
    std::vector<GenomicInterval> cds_regions;
    std::string protein_id;

    GeneStructure() : strand('+') {}
};

// Per-transcript MANE/canonical, CDS-completeness, and biological exception flags.
struct TranscriptFlags {
    bool is_mane_select = false;
    bool is_ensembl_canonical = false;
    bool cds_start_nf = false;
    bool cds_end_nf = false;
    // RefSeq: `partial "true"` on a CDS line, plus start_codon/stop_codon lines.
    bool cds_partial = false;
    bool has_start_codon = false;
    bool has_stop_codon = false;
    // v6 biological exception flags parsed from GENCODE/RefSeq GTF or GFF3.
    bool has_selenocysteine = false;
    bool has_ribosomal_slippage = false;
    bool has_rna_editing = false;
    bool has_transl_except = false;
};

struct TranscriptRecord {
    std::string transcript_id;
    std::string protein_id;
    std::string gene_id;
    std::string gene_name;
    uint32_t chrom_id = 0;
    char strand = '+';
    TranscriptFlags flags;
    uint32_t cds_total_nt = 0;
    uint32_t exon_offset = 0;
    uint32_t exon_count = 0;
    uint32_t cds_offset = 0;
    uint32_t cds_count = 0;
};

// What the GTF says about a CDS end: missing (TRUE_), present (FALSE_), or
// not stated (NA: the GTF uses no vocabulary for it). `internal`: the CDS is
// marked incomplete but both of its ends are present.
struct CdsEnds {
    TriBool start_missing = TriBool::NA;
    TriBool end_missing = TriBool::NA;
    bool internal = false;
};

class GTFParser {
private:
    std::vector<std::string> chroms_;
    std::unordered_map<std::string, uint32_t> chrom_to_id_;

    std::vector<TranscriptRecord> transcripts_;
    std::vector<CompactInterval> exon_pool_;
    std::vector<CompactInterval> cds_pool_;

    // Normalized (version-stripped) ID -> index into transcripts_.
    std::unordered_map<std::string, uint32_t> transcript_to_idx_;
    std::unordered_map<std::string, uint32_t> protein_to_tx_idx_;

    bool gtf_has_tags_ = false;
    uint32_t loaded_index_version_ = 0;
    bool gtf_has_mane_tag_ = false;
    bool gtf_has_canonical_tag_ = false;
    bool tag_vocab_stored_ = true;
    bool nf_tags_stored_ = true;
    bool gtf_uses_nf_tags_ = false;
    bool gtf_uses_partial_ = false;
    bool gtf_has_codon_lines_ = false;

    std::string current_file_;
    size_t lines_processed_ = 0;

    uint32_t intern_chrom(std::string_view chrom);

public:
    GTFParser();
    ~GTFParser() = default;

    // Loads uncompressed or gzipped GTF or GFF3 annotations.
    ErrorCode load_gtf(const std::string& filename);
    ErrorCode save_index(const std::string& filename) const;
    ErrorCode load_index(const std::string& filename);

    // Zero-copy lookup API used by DomainMapper.
    const TranscriptRecord* get_transcript_by_protein(const std::string& protein_id) const;
    const TranscriptRecord* get_transcript_by_id(const std::string& transcript_id) const;

    const std::string& chrom_name(uint32_t chrom_id) const {
        static const std::string empty;
        return chrom_id < chroms_.size() ? chroms_[chrom_id] : empty;
    }
    const CompactInterval* exons_data(const TranscriptRecord& tx) const {
        return tx.exon_count ? (exon_pool_.data() + tx.exon_offset) : nullptr;
    }
    const CompactInterval* cds_data(const TranscriptRecord& tx) const {
        return tx.cds_count ? (cds_pool_.data() + tx.cds_offset) : nullptr;
    }

    TriBool is_mane_select(const TranscriptFlags& f) const;
    TriBool is_ensembl_canonical(const TranscriptFlags& f) const;
    CdsEnds cds_ends(const TranscriptFlags& f) const;

    // Convenience lookups by transcript_id.
    TriBool is_mane_select(const std::string& transcript_id) const;
    TriBool is_ensembl_canonical(const std::string& transcript_id) const;
    TriBool cds_start_nf(const std::string& transcript_id) const;
    TriBool cds_end_nf(const std::string& transcript_id) const;
    CdsEnds cds_ends(const std::string& transcript_id) const;

    bool gtf_has_tags() const { return gtf_has_tags_; }
    uint32_t loaded_index_version() const { return loaded_index_version_; }

    std::vector<std::string> sample_ids(size_t n) const;
    bool has_id(const std::string& id) const {
        return get_transcript_by_protein(id) != nullptr
            || get_transcript_by_id(id) != nullptr;
    }

    size_t get_protein_count() const { return protein_to_tx_idx_.size(); }
    size_t get_transcript_count() const { return transcripts_.size(); }
    size_t get_lines_processed() const { return lines_processed_; }

    void clear() {
        chroms_.clear();
        chrom_to_id_.clear();
        transcripts_.clear();
        exon_pool_.clear();
        cds_pool_.clear();
        transcript_to_idx_.clear();
        protein_to_tx_idx_.clear();
        gtf_has_tags_ = false;
        loaded_index_version_ = 0;
        gtf_has_mane_tag_ = false;
        gtf_has_canonical_tag_ = false;
        tag_vocab_stored_ = true;
        nf_tags_stored_ = true;
        gtf_uses_nf_tags_ = false;
        gtf_uses_partial_ = false;
        gtf_has_codon_lines_ = false;
    }
    size_t estimate_memory_usage() const;
};

#endif // GTF_PARSER_HPP
