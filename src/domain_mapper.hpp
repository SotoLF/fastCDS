#ifndef DOMAIN_MAPPER_HPP
#define DOMAIN_MAPPER_HPP

#include "common.hpp"
#include "gtf_parser.hpp"
#include <functional>

struct ProteinDomain {
    std::string input_id;
    std::string protein_id;
    uint32_t start;              // 1-based aa; 0 means "no domain"
    uint32_t end;                // 1-based aa, inclusive
    std::string domain_id;
    // The BED row's range is not a valid aa range (one coordinate, a single
    // 0, start > end, not a whole number, negative or too large): refused as
    // invalid_aa_range; start / end are then 0.
    bool invalid_range;

    ProteinDomain() : start(0), end(0), invalid_range(false) {}
    bool has_domain() const { return start != 0 && end != 0; }
};

// One row per input domain capturing the full genomic envelope (incl. introns).
struct SpanRow {
    std::string chrom;
    uint32_t genomic_start;
    uint32_t genomic_end;
    char strand;
    std::string input_id;
    std::string protein_id;
    std::string domain_id;
    std::string gene_name;
};

// One row per structural feature of the transcript.
// CDS that overlap the domain partially are split into multiple rows that
// SHARE the same feature_id and differ by feature_part.
struct IsoformSegmentRow {
    std::string input_id;
    std::string gene_id;
    std::string gene_name;
    std::string transcript_id;
    std::string protein_id;

    // Transcript-level flags (same value on every row of the same query).
    // The CDS flags (cds_length_mismatch, cds_nt_remainder) are in the summary.
    TriBool is_mane_select = TriBool::NA;
    TriBool is_ensembl_canonical = TriBool::NA;

    std::string chrom;
    char strand;

    PlotFeatureType feature_type;
    std::string feature_id;       // e.g. CDS_3 — stable across splits of the same GTF CDS
    uint32_t feature_part;        // 1..K when CDS is split by overlap; else 1
    uint32_t source_cds_index;    // 0-based index in translation order (CDS only); 0 for UTR/intron
    uint32_t exon_number;         // GTF exon_number (gtf_exon_number); 0 -> NA
    uint32_t feature_genomic_start;
    uint32_t feature_genomic_end;
    uint32_t feature_length_nt;
    uint32_t feature_order_genomic;
    uint32_t feature_order_transcript;

    bool has_cds_coords;
    uint32_t cds_nt_start;
    uint32_t cds_nt_end;
    uint32_t aa_start_encoded;
    uint32_t aa_end_encoded;

    DomainOverlapKind overlap;
    bool has_overlap_coords;
    // Rows are split at the domain borders, so on a coding_overlap row the
    // overlap is the whole row: these two equal feature_genomic_start/_end.
    // Kept for the BED writers; not written to the TSVs.
    uint32_t domain_overlap_genomic_start;
    uint32_t domain_overlap_genomic_end;
    double fraction_of_domain_in_cds_segment;   // overlap / requested_length_nt
    double fraction_of_cds_segment_in_domain;   // overlap / length of the original CDS
                                                // segment (all its feature_parts)

    bool no_domain_mode;          // true when the input row has no domain at all
    std::string plot_group;

    IsoformSegmentRow()
        : strand('+'), feature_type(PlotFeatureType::CDS),
          feature_part(1), source_cds_index(0), exon_number(0),
          feature_genomic_start(0), feature_genomic_end(0), feature_length_nt(0),
          feature_order_genomic(0), feature_order_transcript(0),
          has_cds_coords(false), cds_nt_start(0), cds_nt_end(0),
          aa_start_encoded(0), aa_end_encoded(0),
          overlap(DomainOverlapKind::NO), has_overlap_coords(false),
          domain_overlap_genomic_start(0), domain_overlap_genomic_end(0),
          fraction_of_domain_in_cds_segment(0.0),
          fraction_of_cds_segment_in_domain(0.0),
          no_domain_mode(false) {}
};

struct MappingSummaryRow {
    std::string input_id;
    std::string protein_id;       // "" => no protein for this transcript
    std::string transcript_id;
    std::string gene_id;
    std::string gene_name;
    std::string domain_id;
    std::string chrom;
    char strand;
    uint32_t aa_start;            // 0 => no_domain
    uint32_t aa_end;
    uint32_t domain_length_aa;
    uint32_t domain_length_nt;    // written as requested_length_nt
    uint32_t mapped_length_nt = 0; // nt projected onto the annotated CDS
    uint32_t protein_length_aa;   // written as gtf_protein_length_aa
    uint32_t domain_genomic_start;
    uint32_t domain_genomic_end;
    uint32_t n_coding_segments;
    bool fully_mapped;
    bool no_domain_mode;

    // Derived architecture metrics (zero/false in no_domain or unmapped rows).
    // Cheap to compute alongside the mapping; useful for atlas-scale analyses
    // so users don't have to re-aggregate from the segment TSVs every time.
    uint32_t n_coding_exons_touched = 0;        // distinct GTF CDS exons that overlap the domain
    uint32_t n_introns_spanned      = 0;        // introns between two coding_overlap CDS rows
    // A CDS segment is one CDS line of the GTF. It is not always an exon:
    // RefSeq and GENCODE split an exon in two around a transcript/genome
    // indel (or a programmed frameshift), with a new exon_number.
    bool     is_single_cds_segment  = false;    // n_coding_exons_touched == 1
    double   fraction_domain_in_largest_cds_segment = 0.0;  // [0,1]; largest per-segment sum of
                                                    // overlap_fraction_of_domain (over requested nt)
    uint32_t intron_burden_nt       = 0;        // sum of lengths of the introns spanned

    // New in v2.2: transcript-level flags & CDS-mismatch.
    TriBool is_mane_select = TriBool::NA;
    TriBool is_ensembl_canonical = TriBool::NA;
    bool cds_length_mismatch = false;
    uint8_t cds_nt_remainder = 0;     // 0, 1 or 2
    uint8_t cds_start_phase = 0;      // GTF frame of the first CDS
    std::string cds_incomplete;       // no | start | end | both | NA
    uint32_t n_short_introns = 0;     // introns shorter than --short-intron-nt
    // How the query id resolved: "protein" (protein index; ENSP, NP_, ...) or
    // "transcript" (transcript index; ENST, NM_, ...), whatever the
    // annotation. Written to the summary (NA for refused queries).
    std::string input_id_type;        // "protein" | "transcript" | ""
};

struct UnmappedDomainRow {
    std::string input_id;
    std::string protein_id;      // version stripped, like every written id
    std::string transcript_id;   // resolved before the refusal, else empty (NA);
                                 // written to the summary, not to unmapped_domains.tsv
    uint32_t aa_start;
    uint32_t aa_end;
    std::string domain_id;
    std::string reason;
};

struct DomainResult {
    ProteinDomain domain;
    bool mapped;
    bool no_domain_mode;
    UnmappedDomainRow unmapped;

    MappingSummaryRow summary;
    // For a refused query, what map had resolved before refusing it (in
    // `summary`): 0 nothing (protein_not_in_index), 1 input_id_type
    // (no_CDS_for_protein), 2 also gene, contig, strand and the annotated CDS
    // (domain_beyond_protein_length, no_overlap).
    uint8_t refused_known;
    SpanRow span;
    bool has_span;
    std::vector<IsoformSegmentRow> isoform_segments;

    DomainResult() : mapped(false), no_domain_mode(false), refused_known(0), has_span(false) {}
};

class DomainMapper {
public:
    DomainMapper(const GTFParser& parser, OutputKind output_kind);

    // Spaces between exons shorter than this are written as gap rows and
    // counted in n_transcript_gaps, not as introns. The default (30) is a
    // heuristic, not a calibrated boundary: the GTF does not tell an indel
    // from an intron (both are a new exon line with its own exon_number, in
    // RefSeq and GENCODE). Most shorter spaces are transcript/genome indels,
    // but a few are real introns (XBP1's 26-nt unconventional intron) and
    // GENCODE also models programmed frameshifts (OAZ1-3) this way. Only an
    // alignment (BAM N vs D/I) tells them apart. The CDS segment metrics do not
    // depend on this threshold.
    void set_short_intron_nt(uint32_t nt) { short_intron_nt_ = nt; }

    ErrorCode load_domains(const std::string& bed_filename);
    ErrorCode process_domains();

    // Process queries in chunks of `batch_size`, invoking `on_chunk` once per
    // chunk with the results for that slice of the input. After the callback
    // returns, the chunk is destroyed. Use this path to bound peak RAM at
    // roughly O(batch_size * per-query result size); the one-shot
    // process_domains() keeps O(N) like before.
    //
    // results() is NOT populated by the streaming path; the streaming caller
    // is expected to consume each chunk inside on_chunk. mapped/unmapped
    // counts ARE tracked so the same accessors keep working afterwards.
    ErrorCode process_domains_streaming(
        size_t batch_size,
        const std::function<void(std::vector<DomainResult>&)>& on_chunk);

    const std::vector<DomainResult>& results() const { return results_; }
    const std::vector<ProteinDomain>& domains() const { return domains_; }
    size_t domain_count() const { return domains_.size(); }
    size_t mapped_count() const;
    size_t unmapped_count() const { return domain_count() - mapped_count(); }

private:
    const GTFParser& gtf_;
    OutputKind output_kind_;
    std::vector<ProteinDomain> domains_;
    std::vector<DomainResult> results_;
    uint32_t short_intron_nt_ = 30;
    // Tracked separately so the streaming path (which never populates
    // results_) can still answer mapped_count() / unmapped_count().
    size_t streamed_mapped_ = 0;
    size_t streamed_unmapped_ = 0;
    bool streamed_ = false;

    DomainResult process_one(const ProteinDomain& d) const;
};

#endif // DOMAIN_MAPPER_HPP
