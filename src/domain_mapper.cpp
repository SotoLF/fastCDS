#include "domain_mapper.hpp"
#include "utils.hpp"
#include <algorithm>
#include <charconv>
#include <fstream>
#include <sstream>
#include <string_view>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace {

inline bool intervals_overlap(uint32_t a_s, uint32_t a_e, uint32_t b_s, uint32_t b_e) {
    return a_s <= b_e && b_s <= a_e;
}

// Access CDS i in translation order from a genomic-sorted CompactInterval array.
inline const CompactInterval& cds_at_tx(const CompactInterval* cds_gen, uint32_t n_cds,
                                        char strand, uint32_t tx_i) {
    return (strand == '-') ? cds_gen[n_cds - 1 - tx_i] : cds_gen[tx_i];
}

// Residues are counted from a codon grid that starts `lead` bases before the
// first CDS base. With a complete CDS the first CDS has frame 0 and lead is 0.
// With an incomplete 5' end (cds_start_NF) the first CDS has frame f > 0: its
// first f bases finish a codon that started upstream. Ensembl translates that
// partial codon as residue 1 (padded with Ns, usually an X), so residue k
// starts at CDS nt 3*(k-1) - lead with lead = (3 - f) % 3.
inline uint32_t codon_lead(const CompactInterval* cds_gen, uint32_t n_cds, char strand) {
    if (n_cds == 0) return 0;
    return (3u - cds_at_tx(cds_gen, n_cds, strand, 0).phase % 3u) % 3u;
}

// Heuristic to decide whether to probe the transcript index before the protein
// index: matches Ensembl transcripts of any species (ENS[A-Z]*T\d) and RefSeq
// transcripts ([NX][MR]_\d).
inline bool looks_like_transcript(std::string_view id) {
    if (id.size() >= 5 && id.substr(0, 3) == "ENS") {
        size_t i = 3;
        while (i < id.size() && id[i] >= 'A' && id[i] <= 'Z') ++i;
        if (i > 3 && i < id.size() && id[i] >= '0' && id[i] <= '9') {
            return id[i - 1] == 'T';
        }
    }
    if (id.size() >= 4 && id[2] == '_' && (id[0] == 'N' || id[0] == 'X')
            && (id[1] == 'M' || id[1] == 'R') && id[3] >= '0' && id[3] <= '9') {
        return true;
    }
    return false;
}

struct DomainGenomic {
    struct Range {
        uint32_t genomic_start;
        uint32_t genomic_end;
        uint32_t cds_index_in_translation;
        uint32_t cumulative_nt_start;
        uint32_t cumulative_nt_end;
        uint32_t aa_overlap_start;
        uint32_t aa_overlap_end;
    };
    std::vector<Range> ranges;
    uint32_t total_protein_length_aa = 0;
    bool fully_mapped = false;
    uint32_t mapped_nt = 0;
};

DomainGenomic map_domain_to_genomic(const ProteinDomain& d,
                                    const CompactInterval* cds_gen,
                                    uint32_t n_cds,
                                    char strand,
                                    uint32_t lead,
                                    const std::vector<uint32_t>& cum_nt) {
    DomainGenomic dg;
    if (n_cds == 0) return dg;

    const uint32_t total_nt = cum_nt[n_cds];
    dg.total_protein_length_aa = (total_nt + lead) / 3;

    if (!d.has_domain()) return dg;

    uint32_t grid_start = (d.start - 1) * 3;
    uint32_t grid_end = d.end * 3 - 1;
    uint32_t domain_nt_start = grid_start >= lead ? grid_start - lead : 0;
    uint32_t domain_nt_end = grid_end - lead;
    if (domain_nt_end >= total_nt) {
        if (domain_nt_start >= total_nt) return dg;
        domain_nt_end = total_nt - 1;
    } else {
        dg.fully_mapped = grid_start >= lead;
    }
    dg.mapped_nt = domain_nt_end - domain_nt_start + 1;

    for (uint32_t i = 0; i < n_cds; ++i) {
        uint32_t cds_nt_start = cum_nt[i];
        uint32_t cds_nt_end = cum_nt[i + 1] - 1;
        if (!intervals_overlap(domain_nt_start, domain_nt_end, cds_nt_start, cds_nt_end)) continue;

        uint32_t ovl_nt_start = std::max(domain_nt_start, cds_nt_start);
        uint32_t ovl_nt_end = std::min(domain_nt_end, cds_nt_end);
        uint32_t off_s = ovl_nt_start - cds_nt_start;
        uint32_t off_e = ovl_nt_end - cds_nt_start;

        const CompactInterval& c = cds_at_tx(cds_gen, n_cds, strand, i);
        uint32_t g_s, g_e;
        if (strand == '-') { g_s = c.end - off_e; g_e = c.end - off_s; }
        else               { g_s = c.start + off_s; g_e = c.start + off_e; }

        DomainGenomic::Range r;
        r.genomic_start = g_s;
        r.genomic_end = g_e;
        r.cds_index_in_translation = i;
        r.cumulative_nt_start = ovl_nt_start;
        r.cumulative_nt_end = ovl_nt_end;
        r.aa_overlap_start = (ovl_nt_start + lead) / 3 + 1;
        r.aa_overlap_end = (ovl_nt_end + lead) / 3 + 1;
        dg.ranges.push_back(r);
    }
    return dg;
}

bool genomic_overlaps_any_domain_range(uint32_t s, uint32_t e,
                                       const std::vector<DomainGenomic::Range>& ranges,
                                       uint32_t cds_index,
                                       uint32_t& ovl_s, uint32_t& ovl_e) {
    bool found = false;
    for (const auto& r : ranges) {
        if (r.cds_index_in_translation != cds_index) continue;
        if (intervals_overlap(s, e, r.genomic_start, r.genomic_end)) {
            uint32_t a = std::max(s, r.genomic_start);
            uint32_t b = std::min(e, r.genomic_end);
            if (!found) { ovl_s = a; ovl_e = b; found = true; }
            else { ovl_s = std::min(ovl_s, a); ovl_e = std::max(ovl_e, b); }
        }
    }
    return found;
}

struct CdsCoord { uint32_t cds_nt_start; uint32_t cds_nt_end; uint32_t aa_start; uint32_t aa_end; };
inline CdsCoord cds_genomic_to_aa(const CompactInterval& c, char strand, uint32_t cum_nt_start,
                                  uint32_t g_s, uint32_t g_e, uint32_t lead) {
    uint32_t off_s, off_e;
    if (strand == '-') { off_s = c.end - g_e; off_e = c.end - g_s; }
    else               { off_s = g_s - c.start; off_e = g_e - c.start; }
    uint32_t nt_s = cum_nt_start + off_s;
    uint32_t nt_e = cum_nt_start + off_e;
    CdsCoord cc;
    cc.cds_nt_start = nt_s + 1;
    cc.cds_nt_end = nt_e + 1;
    cc.aa_start = (nt_s + lead) / 3 + 1;
    cc.aa_end = (nt_e + lead) / 3 + 1;
    return cc;
}

} // namespace

DomainMapper::DomainMapper(const GTFParser& parser, OutputKind output_kind, bool also_bed12)
    : gtf_(parser), output_kind_(output_kind), also_bed12_(also_bed12) {
    domains_.reserve(100000);
}

static constexpr unsigned long long kMaxQueryAa = 0xFFFFFFFFull / 3;

ErrorCode DomainMapper::load_domains(const std::string& bed_filename) {
    std::vector<char> io_buf(1 << 20);
    std::ifstream file;
    file.rdbuf()->pubsetbuf(io_buf.data(), static_cast<std::streamsize>(io_buf.size()));
    file.open(bed_filename);
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open BED file: " << bed_filename << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    domains_.clear();
    std::string line;
    std::vector<std::string_view> cols;
    cols.reserve(8);

    auto aa_value = [](std::string_view s, uint32_t& v) {
        if (s.empty() || s.size() > 10) return false;
        unsigned long long x = 0;
        for (char c : s) {
            if (c < '0' || c > '9') return false;
            x = x * 10 + static_cast<unsigned long long>(c - '0');
        }
        if (x > kMaxQueryAa) return false;
        v = static_cast<uint32_t>(x);
        return true;
    };

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        cols.clear();
        std::string_view sv(line);
        if (sv.find('\t') != std::string_view::npos) {
            size_t pos = 0;
            while (true) {
                size_t tab = sv.find('\t', pos);
                std::string_view f = (tab == std::string_view::npos)
                    ? sv.substr(pos) : sv.substr(pos, tab - pos);
                size_t a = f.find_first_not_of(" \r\n\v\f");
                if (a == std::string_view::npos) {
                    cols.emplace_back();
                } else {
                    size_t b = f.find_last_not_of(" \r\n\v\f");
                    cols.push_back(f.substr(a, b - a + 1));
                }
                if (tab == std::string_view::npos) break;
                pos = tab + 1;
            }
            while (!cols.empty() && cols.back().empty()) cols.pop_back();
        } else {
            size_t pos = 0;
            while (pos < sv.size()) {
                size_t a = sv.find_first_not_of(" \t\r\n\v\f", pos);
                if (a == std::string_view::npos) break;
                size_t b = sv.find_first_of(" \t\r\n\v\f", a);
                if (b == std::string_view::npos) {
                    cols.push_back(sv.substr(a));
                    break;
                }
                cols.push_back(sv.substr(a, b - a));
                pos = b;
            }
        }
        if (cols.empty() || cols[0].empty()) continue;

        ProteinDomain d;
        d.protein_id.assign(cols[0]);

        if (cols.size() == 2) {
            d.invalid_range = true;
        } else if (cols.size() >= 3) {
            uint32_t s = 0, e = 0;
            if (!aa_value(cols[1], s) || !aa_value(cols[2], e)
                    || (s == 0) != (e == 0) || s > e) {
                d.invalid_range = true;
            } else {
                d.start = s;
                d.end = e;
            }
        }
        if (cols.size() >= 4) d.domain_id.assign(cols[3]);

        if (!d.domain_id.empty()) {
            d.input_id = d.domain_id;
        } else if (d.invalid_range) {
            d.input_id = d.protein_id + ":" + std::string(cols[1])
                       + (cols.size() >= 3 ? "-" + std::string(cols[2]) : "");
        } else if (d.has_domain()) {
            d.input_id = d.protein_id + ":" + std::to_string(d.start) + "-" + std::to_string(d.end);
        } else {
            d.input_id = d.protein_id;
        }
        domains_.push_back(std::move(d));
    }
    std::cerr << "Loaded " << domains_.size() << " queries from " << bed_filename << std::endl;
    return ErrorCode::SUCCESS;
}

DomainResult DomainMapper::process_one(const ProteinDomain& d) const {
    DomainResult R;
    R.domain = d;
    R.no_domain_mode = !d.has_domain() && !d.invalid_range;

    if (d.invalid_range) {
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = utils::strip_version(d.protein_id);
        R.unmapped.domain_id = d.domain_id;
        R.unmapped.aa_start = R.unmapped.aa_end = 0;
        R.unmapped.reason = "invalid_aa_range";
        return R;
    }

    const TranscriptRecord* tx = nullptr;
    std::string input_id_type;

    if (!looks_like_transcript(d.protein_id)) {
        tx = gtf_.get_transcript_by_protein(d.protein_id);
        if (tx) input_id_type = "protein";
    }
    if (!tx) {
        tx = gtf_.get_transcript_by_id(d.protein_id);
        if (tx) input_id_type = "transcript";
    }
    if (!tx && looks_like_transcript(d.protein_id)) {
        tx = gtf_.get_transcript_by_protein(d.protein_id);
        if (tx) input_id_type = "protein";
    }

    if (!tx || (tx->exon_count == 0 && tx->cds_count == 0)) {
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = utils::strip_version(d.protein_id);
        R.unmapped.aa_start = d.start;
        R.unmapped.aa_end = d.end;
        R.unmapped.domain_id = d.domain_id;
        R.unmapped.reason = "protein_not_in_index";
        return R;
    }

    const std::string& resolved_protein_id = tx->protein_id;
    const std::string& transcript_id = tx->transcript_id;
    const std::string& gene_id = tx->gene_id;
    const std::string& gene_name = tx->gene_name;
    const std::string& chrom = gtf_.chrom_name(tx->chrom_id);
    const char strand = tx->strand;
    const CompactInterval* exons = gtf_.exons_data(*tx);
    const uint32_t n_exons = tx->exon_count;
    const CompactInterval* cds_gen = gtf_.cds_data(*tx);
    const uint32_t n_cds = tx->cds_count;

    // Non-coding transcript handling:
    // - With an AA range requested: refuse as no_CDS_for_protein (existing contract).
    // - Structure-only (no-domain mode): map exon/intron structure (Bio #5).
    if (n_cds == 0) {
        if (d.has_domain() || n_exons == 0) {
            R.unmapped.input_id = d.input_id;
            R.unmapped.protein_id = resolved_protein_id;
            R.unmapped.transcript_id = transcript_id;
            R.unmapped.aa_start = d.start;
            R.unmapped.aa_end = d.end;
            R.unmapped.domain_id = d.domain_id;
            R.unmapped.reason = "no_CDS_for_protein";
            R.summary.input_id_type = input_id_type;
            R.refused_known = 1;
            return R;
        }

        const TriBool is_mane = gtf_.is_mane_select(tx->flags);
        const TriBool is_canon = gtf_.is_ensembl_canonical(tx->flags);
        R.mapped = true;
        {
            MappingSummaryRow& s = R.summary;
            s.input_id = d.input_id;
            s.protein_id = resolved_protein_id;
            s.transcript_id = transcript_id;
            s.gene_id = gene_id;
            s.gene_name = gene_name;
            s.domain_id = d.domain_id;
            s.chrom = chrom;
            s.strand = strand;
            s.aa_start = 0;
            s.aa_end = 0;
            s.domain_length_aa = 0;
            s.domain_length_nt = 0;
            s.mapped_length_nt = 0;
            s.protein_length_aa = 0;
            s.domain_genomic_start = 0;
            s.domain_genomic_end = 0;
            s.n_coding_segments = 0;
            s.fully_mapped = true;
            s.no_domain_mode = true;
            s.is_mane_select = is_mane;
            s.is_ensembl_canonical = is_canon;
            s.cds_length_mismatch = false;
            s.cds_nt_remainder = 0;
            s.cds_start_phase = 0;
            s.cds_incomplete = "NA";
            s.input_id_type = input_id_type;
        }

        if (output_kind_ != OutputKind::SPAN && output_kind_ != OutputKind::CODING) {
            std::vector<IsoformSegmentRow> rows;
            rows.reserve(n_exons * 2);
            for (uint32_t ei = 0; ei < n_exons; ++ei) {
                if (ei > 0 && exons[ei - 1].end + 1 <= exons[ei].start - 1) {
                    IsoformSegmentRow ir;
                    ir.chrom = chrom; ir.strand = strand;
                    ir.feature_genomic_start = exons[ei - 1].end + 1;
                    ir.feature_genomic_end = exons[ei].start - 1;
                    ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
                    ir.feature_type = PlotFeatureType::INTRON;
                    rows.push_back(std::move(ir));
                }
                IsoformSegmentRow er;
                er.chrom = chrom; er.strand = strand;
                er.exon_number = exons[ei].exon_number;
                er.feature_genomic_start = exons[ei].start;
                er.feature_genomic_end = exons[ei].end;
                er.feature_length_nt = er.feature_genomic_end - er.feature_genomic_start + 1;
                er.feature_type = PlotFeatureType::EXON;
                rows.push_back(std::move(er));
            }
            const uint32_t total_rows = static_cast<uint32_t>(rows.size());
            uint32_t exon_cnt = 0, intron_cnt = 0;
            for (uint32_t i = 0; i < total_rows; ++i) {
                rows[i].feature_order_genomic = i + 1;
                rows[i].feature_order_transcript = (strand == '-') ? (total_rows - i) : (i + 1);
            }
            for (uint32_t step = 0; step < total_rows; ++step) {
                uint32_t k = (strand == '-') ? (total_rows - 1 - step) : step;
                auto& r = rows[k];
                if (r.feature_type == PlotFeatureType::EXON) {
                    r.feature_id = "exon_" + std::to_string(++exon_cnt);
                } else {
                    r.feature_id = "intron_" + std::to_string(++intron_cnt);
                }
                r.feature_part = 1;
                r.input_id = d.input_id;
                r.gene_id = gene_id;
                r.gene_name = gene_name;
                r.transcript_id = transcript_id;
                r.protein_id = resolved_protein_id;
                r.no_domain_mode = true;
                r.is_mane_select = is_mane;
                r.is_ensembl_canonical = is_canon;
                r.overlap = DomainOverlapKind::NO;
                r.has_overlap_coords = false;
                r.plot_group = plot_feature_to_string(r.feature_type);
            }
            R.isoform_segments = std::move(rows);
        }
        return R;
    }

    const TriBool is_mane = gtf_.is_mane_select(tx->flags);
    const TriBool is_canon = gtf_.is_ensembl_canonical(tx->flags);
    const uint32_t cds_total_nt = tx->cds_total_nt;
    const uint32_t lead = codon_lead(cds_gen, n_cds, strand);
    const uint8_t cds_start_phase = static_cast<uint8_t>(cds_at_tx(cds_gen, n_cds, strand, 0).phase % 3);
    const uint8_t cds_remainder = static_cast<uint8_t>((cds_total_nt + lead) % 3);
    const CdsEnds ends = gtf_.cds_ends(tx->flags);
    const bool start_incomplete = lead != 0 || ends.start_missing == TriBool::TRUE_;
    const bool end_incomplete = ends.end_missing == TriBool::TRUE_;
    const bool cds_mismatch = cds_remainder != 0 && !end_incomplete;
    const char* cds_incomplete =
        start_incomplete && end_incomplete ? "both"
        : start_incomplete                 ? "start"
        : end_incomplete                   ? "end"
        : ends.internal                    ? "internal"
        : (ends.start_missing == TriBool::FALSE_ && ends.end_missing == TriBool::FALSE_)
                                           ? "no"
                                           : "NA";

    // Cumulative nt offsets per CDS in translation order (computed once).
    std::vector<uint32_t> cum_nt(n_cds + 1, 0);
    for (uint32_t i = 0; i < n_cds; ++i) {
        const CompactInterval& c = cds_at_tx(cds_gen, n_cds, strand, i);
        cum_nt[i + 1] = cum_nt[i] + (c.end - c.start + 1);
    }

    DomainGenomic dg = map_domain_to_genomic(d, cds_gen, n_cds, strand, lead, cum_nt);

    if (d.has_domain() && dg.ranges.empty()) {
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = resolved_protein_id;
        R.unmapped.transcript_id = transcript_id;
        R.unmapped.aa_start = d.start;
        R.unmapped.aa_end = d.end;
        R.unmapped.domain_id = d.domain_id;
        {
            MappingSummaryRow& s = R.summary;
            s.input_id_type = input_id_type;
            s.gene_id = gene_id;
            s.gene_name = gene_name;
            s.chrom = chrom;
            s.strand = strand;
            s.protein_length_aa = dg.total_protein_length_aa;
            s.cds_start_phase = cds_start_phase;
            s.cds_incomplete = cds_incomplete;
            s.cds_length_mismatch = cds_mismatch;
            s.cds_nt_remainder = cds_remainder;
            s.is_mane_select = is_mane;
            s.is_ensembl_canonical = is_canon;
            R.refused_known = 2;
        }
        R.unmapped.reason = dg.total_protein_length_aa == 0
            ? "no_CDS_for_protein"
            : (d.start > dg.total_protein_length_aa
                ? "domain_beyond_protein_length"
                : "no_overlap");
        return R;
    }

    R.mapped = true;
    const uint32_t domain_length_nt = d.has_domain() ? (d.end - d.start + 1) * 3 : 0;
    uint32_t domain_g_min = 0, domain_g_max = 0;
    if (!dg.ranges.empty()) {
        domain_g_min = dg.ranges.front().genomic_start;
        domain_g_max = dg.ranges.front().genomic_end;
        for (const auto& r : dg.ranges) {
            if (r.genomic_start < domain_g_min) domain_g_min = r.genomic_start;
            if (r.genomic_end > domain_g_max) domain_g_max = r.genomic_end;
        }
    }

    if (d.has_domain() && !dg.ranges.empty()) {
        SpanRow& s = R.span;
        s.chrom = chrom;
        s.genomic_start = domain_g_min;
        s.genomic_end = domain_g_max;
        s.strand = strand;
        s.input_id = d.input_id;
        s.protein_id = resolved_protein_id;
        s.domain_id = d.domain_id;
        s.gene_name = gene_name;
        R.has_span = true;
    }

    {
        MappingSummaryRow& s = R.summary;
        s.input_id = d.input_id;
        s.protein_id = resolved_protein_id;
        s.transcript_id = transcript_id;
        s.gene_id = gene_id;
        s.gene_name = gene_name;
        s.domain_id = d.domain_id;
        s.chrom = chrom;
        s.strand = strand;
        s.aa_start = d.start;
        s.aa_end = d.end;
        s.domain_length_aa = d.has_domain() ? (d.end - d.start + 1) : 0;
        s.domain_length_nt = domain_length_nt;
        s.mapped_length_nt = d.has_domain() ? dg.mapped_nt : 0;
        s.protein_length_aa = dg.total_protein_length_aa;
        s.domain_genomic_start = domain_g_min;
        s.domain_genomic_end = domain_g_max;
        s.n_coding_segments = static_cast<uint32_t>(dg.ranges.size());
        s.fully_mapped = d.has_domain() ? dg.fully_mapped : true;
        s.no_domain_mode = !d.has_domain();
        s.is_mane_select = is_mane;
        s.is_ensembl_canonical = is_canon;
        s.cds_length_mismatch = cds_mismatch;
        s.cds_nt_remainder = cds_remainder;
        s.cds_start_phase = cds_start_phase;
        s.cds_incomplete = cds_incomplete;
        s.input_id_type = input_id_type;
    }

    // Fast path for `--output span` (without --bed12): skip building
    // isoform_segments completely, computing summary architecture metrics
    // directly from exons and dg.ranges in O(n_exons + n_ranges).
    if (output_kind_ == OutputKind::SPAN && !also_bed12_) {
        if (d.has_domain()) {
            uint32_t n_introns_spanned = 0;
            uint32_t intron_burden_nt = 0;
            for (uint32_t ei = 1; ei < n_exons; ++ei) {
                uint32_t is = exons[ei - 1].end + 1;
                uint32_t ie = exons[ei].start - 1;
                if (is <= ie && is >= domain_g_min && ie <= domain_g_max) {
                    ++n_introns_spanned;
                    intron_burden_nt += (ie - is + 1);
                }
            }
            double max_frac = 0.0;
            uint32_t n_seg_touched = 0;
            if (!dg.ranges.empty() && domain_length_nt > 0) {
                // Each dg.range corresponds to a distinct cds_index_in_translation
                // (one per CDS segment in map_domain_to_genomic).
                n_seg_touched = static_cast<uint32_t>(dg.ranges.size());
                const double denom = static_cast<double>(domain_length_nt);
                for (const auto& r : dg.ranges) {
                    double frac = static_cast<double>(r.genomic_end - r.genomic_start + 1) / denom;
                    if (frac > max_frac) max_frac = frac;
                }
            }
            R.summary.n_coding_exons_touched = n_seg_touched;
            R.summary.n_introns_spanned = n_introns_spanned;
            R.summary.is_single_cds_segment = (n_seg_touched == 1);
            R.summary.fraction_domain_in_largest_cds_segment = max_frac;
            R.summary.intron_burden_nt = intron_burden_nt;
        }
        return R;
    }

    // ----- isoform_structure rows (zero unordered_maps, O(E + C) two-pointer scan) -----
    const uint32_t cds_min_g = cds_gen[0].start;
    const uint32_t cds_max_g = cds_gen[n_cds - 1].end;

    // Bug 1 fix: distinguish true 5'/3' UTRs from intra-exon gaps strictly inside
    // [cds_min_g, cds_max_g] (e.g. skipped nucleotide of a +1 programmed
    // ribosomal frameshift in RefSeq OAZ1-3).
    auto classify_non_cds = [&](uint32_t s, uint32_t e) -> PlotFeatureType {
        if (e < cds_min_g) {
            return (strand == '+') ? PlotFeatureType::FIVE_PRIME_UTR
                                   : PlotFeatureType::THREE_PRIME_UTR;
        }
        if (s > cds_max_g) {
            return (strand == '+') ? PlotFeatureType::THREE_PRIME_UTR
                                   : PlotFeatureType::FIVE_PRIME_UTR;
        }
        return PlotFeatureType::FRAMESHIFT_GAP;
    };

    std::vector<IsoformSegmentRow> rows;
    rows.reserve(n_exons * 3 + 4);

    uint32_t c_ptr = 0;
    for (uint32_t ei = 0; ei < n_exons; ++ei) {
        if (ei > 0 && exons[ei - 1].end + 1 <= exons[ei].start - 1) {
            IsoformSegmentRow ir;
            ir.chrom = chrom;
            ir.strand = strand;
            ir.feature_genomic_start = exons[ei - 1].end + 1;
            ir.feature_genomic_end = exons[ei].start - 1;
            ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
            ir.feature_type = PlotFeatureType::INTRON;
            rows.push_back(std::move(ir));
        }

        const CompactInterval& exon = exons[ei];
        while (c_ptr < n_cds && cds_gen[c_ptr].end < exon.start) ++c_ptr;

        uint32_t cursor = exon.start;
        for (uint32_t ci = c_ptr; ci < n_cds && cds_gen[ci].start <= exon.end; ++ci) {
            const CompactInterval& c = cds_gen[ci];
            if (!intervals_overlap(c.start, c.end, exon.start, exon.end)) continue;

            const uint32_t cs = std::max(c.start, exon.start);
            const uint32_t ce = std::min(c.end, exon.end);
            if (cursor < cs) {
                IsoformSegmentRow ir;
                ir.chrom = chrom;
                ir.strand = strand;
                ir.exon_number = exon.exon_number;
                ir.feature_genomic_start = cursor;
                ir.feature_genomic_end = cs - 1;
                ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
                ir.feature_type = classify_non_cds(ir.feature_genomic_start, ir.feature_genomic_end);
                rows.push_back(std::move(ir));
            }
            {
                const uint32_t tx_i = (strand == '-') ? (n_cds - 1 - ci) : ci;
                IsoformSegmentRow ir;
                ir.chrom = chrom;
                ir.strand = strand;
                ir.exon_number = exon.exon_number;
                ir.feature_type = PlotFeatureType::CDS;
                ir.feature_genomic_start = cs;
                ir.feature_genomic_end = ce;
                ir.feature_length_nt = ce - cs + 1;
                ir.has_cds_coords = true;
                ir.source_cds_index = tx_i;
                CdsCoord cc = cds_genomic_to_aa(c, strand, cum_nt[tx_i], cs, ce, lead);
                ir.cds_nt_start = cc.cds_nt_start;
                ir.cds_nt_end = cc.cds_nt_end;
                ir.aa_start_encoded = cc.aa_start;
                ir.aa_end_encoded = cc.aa_end;
                rows.push_back(std::move(ir));
            }
            cursor = ce + 1;
        }
        if (cursor <= exon.end) {
            IsoformSegmentRow ir;
            ir.chrom = chrom;
            ir.strand = strand;
            ir.exon_number = exon.exon_number;
            ir.feature_genomic_start = cursor;
            ir.feature_genomic_end = exon.end;
            ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
            ir.feature_type = classify_non_cds(ir.feature_genomic_start, ir.feature_genomic_end);
            rows.push_back(std::move(ir));
        }
    }

    // Split CDS rows where the domain partially overlaps.
    std::vector<IsoformSegmentRow> rows2;
    rows2.reserve(rows.size() + 4);
    for (auto& ir : rows) {
        if (ir.feature_type != PlotFeatureType::CDS || !d.has_domain()) {
            rows2.push_back(std::move(ir));
            continue;
        }
        uint32_t ovl_s = 0, ovl_e = 0;
        bool any = genomic_overlaps_any_domain_range(ir.feature_genomic_start, ir.feature_genomic_end,
                                                     dg.ranges, ir.source_cds_index, ovl_s, ovl_e);
        if (!any) { rows2.push_back(std::move(ir)); continue; }
        const CompactInterval& c_seg = cds_at_tx(cds_gen, n_cds, strand, ir.source_cds_index);
        const uint32_t c_cum = cum_nt[ir.source_cds_index];
        auto make_cds_row = [&](uint32_t s, uint32_t e) {
            IsoformSegmentRow nr = ir;
            nr.feature_genomic_start = s;
            nr.feature_genomic_end = e;
            nr.feature_length_nt = e - s + 1;
            CdsCoord cc = cds_genomic_to_aa(c_seg, strand, c_cum, s, e, lead);
            nr.cds_nt_start = cc.cds_nt_start;
            nr.cds_nt_end = cc.cds_nt_end;
            nr.aa_start_encoded = cc.aa_start;
            nr.aa_end_encoded = cc.aa_end;
            nr.has_cds_coords = true;
            return nr;
        };
        if (ir.feature_genomic_start < ovl_s) rows2.push_back(make_cds_row(ir.feature_genomic_start, ovl_s - 1));
        rows2.push_back(make_cds_row(ovl_s, ovl_e));
        if (ovl_e < ir.feature_genomic_end) rows2.push_back(make_cds_row(ovl_e + 1, ir.feature_genomic_end));
    }

    const uint32_t n_rows = static_cast<uint32_t>(rows2.size());
    for (uint32_t i = 0; i < n_rows; ++i) {
        rows2[i].feature_order_genomic = i + 1;
        rows2[i].feature_order_transcript = (strand == '-') ? (n_rows - i) : (i + 1);
    }

    // Assign feature_id and feature_part in translation order without sorting or hash maps.
    uint32_t utr5_cnt = 0, utr3_cnt = 0, intron_cnt = 0, fs_cnt = 0, exon_cnt = 0;
    std::vector<uint32_t> cds_part_counter(n_cds, 0);
    for (uint32_t step = 0; step < n_rows; ++step) {
        const uint32_t k = (strand == '-') ? (n_rows - 1 - step) : step;
        auto& r = rows2[k];
        switch (r.feature_type) {
            case PlotFeatureType::CDS:
                r.feature_id = "CDS_" + std::to_string(r.source_cds_index + 1);
                r.feature_part = ++cds_part_counter[r.source_cds_index];
                break;
            case PlotFeatureType::INTRON:
                r.feature_id = "intron_" + std::to_string(++intron_cnt);
                r.feature_part = 1;
                break;
            case PlotFeatureType::FIVE_PRIME_UTR:
                r.feature_id = "five_prime_UTR_" + std::to_string(++utr5_cnt);
                r.feature_part = 1;
                break;
            case PlotFeatureType::THREE_PRIME_UTR:
                r.feature_id = "three_prime_UTR_" + std::to_string(++utr3_cnt);
                r.feature_part = 1;
                break;
            case PlotFeatureType::FRAMESHIFT_GAP:
                r.feature_id = "frameshift_gap_" + std::to_string(++fs_cnt);
                r.feature_part = 1;
                break;
            case PlotFeatureType::EXON:
                r.feature_id = "exon_" + std::to_string(++exon_cnt);
                r.feature_part = 1;
                break;
        }
    }

    // Identity + overlap classification + plot_group + derived architecture metrics in one pass.
    std::vector<double> fraction_by_segment;
    std::vector<uint8_t> segment_touched;
    if (d.has_domain()) {
        fraction_by_segment.assign(n_cds, 0.0);
        segment_touched.assign(n_cds, 0);
    }
    uint32_t n_introns_spanned = 0;
    uint32_t intron_burden_nt = 0;

    for (auto& r : rows2) {
        r.input_id = d.input_id;
        r.gene_id = gene_id;
        r.gene_name = gene_name;
        r.transcript_id = transcript_id;
        r.protein_id = resolved_protein_id;
        r.no_domain_mode = !d.has_domain();
        r.is_mane_select = is_mane;
        r.is_ensembl_canonical = is_canon;

        if (!d.has_domain()) {
            r.overlap = DomainOverlapKind::NO;
            r.has_overlap_coords = false;
            r.plot_group = plot_feature_to_string(r.feature_type);
            continue;
        }

        if (r.feature_type == PlotFeatureType::CDS) {
            uint32_t ovl_s = 0, ovl_e = 0;
            bool any = genomic_overlaps_any_domain_range(r.feature_genomic_start, r.feature_genomic_end,
                                                         dg.ranges, r.source_cds_index, ovl_s, ovl_e);
            if (any) {
                r.overlap = DomainOverlapKind::CODING_OVERLAP;
                r.has_overlap_coords = true;
                r.domain_overlap_genomic_start = ovl_s;
                r.domain_overlap_genomic_end = ovl_e;
                double ovl_len = static_cast<double>(ovl_e - ovl_s + 1);
                const CompactInterval& seg = cds_at_tx(cds_gen, n_cds, strand, r.source_cds_index);
                r.fraction_of_cds_segment_in_domain = ovl_len / static_cast<double>(seg.end - seg.start + 1);
                r.fraction_of_domain_in_cds_segment = domain_length_nt > 0
                    ? ovl_len / static_cast<double>(domain_length_nt) : 0.0;
                fraction_by_segment[r.source_cds_index] += r.fraction_of_domain_in_cds_segment;
                segment_touched[r.source_cds_index] = 1;
            } else {
                r.overlap = DomainOverlapKind::NO;
            }
        } else if (r.feature_type == PlotFeatureType::INTRON) {
            if (r.feature_genomic_start >= domain_g_min && r.feature_genomic_end <= domain_g_max) {
                r.overlap = DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN;
                ++n_introns_spanned;
                intron_burden_nt += r.feature_length_nt;
            } else {
                r.overlap = DomainOverlapKind::NO;
            }
        } else {
            r.overlap = DomainOverlapKind::NO;
        }
        r.plot_group = plot_group_for(r.feature_type, r.overlap);
    }

    if (d.has_domain()) {
        double max_fraction = 0.0;
        uint32_t touched_count = 0;
        for (uint32_t i = 0; i < n_cds; ++i) {
            if (segment_touched[i]) {
                ++touched_count;
                if (fraction_by_segment[i] > max_fraction) max_fraction = fraction_by_segment[i];
            }
        }
        R.summary.n_coding_exons_touched = touched_count;
        R.summary.n_introns_spanned = n_introns_spanned;
        R.summary.is_single_cds_segment = (touched_count == 1);
        R.summary.fraction_domain_in_largest_cds_segment = max_fraction;
        R.summary.intron_burden_nt = intron_burden_nt;
    }

    // Memory optimization: when only CODING or INTRONS (without ISOFORM/ALL) is
    // requested, discard rows that will never be written so peak RAM stays small.
    if (output_kind_ == OutputKind::CODING) {
        std::vector<IsoformSegmentRow> filtered;
        filtered.reserve(n_cds + 2);
        for (auto& r : rows2) {
            if (r.feature_type == PlotFeatureType::CDS) filtered.push_back(std::move(r));
        }
        R.isoform_segments = std::move(filtered);
    } else if (output_kind_ == OutputKind::INTRONS && !also_bed12_) {
        std::vector<IsoformSegmentRow> filtered;
        filtered.reserve(n_exons);
        for (auto& r : rows2) {
            if (r.feature_type == PlotFeatureType::INTRON) filtered.push_back(std::move(r));
        }
        R.isoform_segments = std::move(filtered);
    } else if (output_kind_ == OutputKind::SPAN && also_bed12_) {
        std::vector<IsoformSegmentRow> filtered;
        for (auto& r : rows2) {
            if (r.feature_type == PlotFeatureType::CDS && r.overlap == DomainOverlapKind::CODING_OVERLAP) {
                filtered.push_back(std::move(r));
            }
        }
        R.isoform_segments = std::move(filtered);
    } else {
        R.isoform_segments = std::move(rows2);
    }

    return R;
}

ErrorCode DomainMapper::process_domains() {
    results_.clear();
    results_.resize(domains_.size());
    auto t0 = std::chrono::high_resolution_clock::now();
#ifdef USE_OPENMP
    #pragma omp parallel for schedule(dynamic, 64)
#endif
    for (size_t i = 0; i < domains_.size(); ++i) {
        results_[i] = process_one(domains_[i]);
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    size_t mapped = 0, unmapped = 0;
    for (const auto& r : results_) (r.mapped ? mapped : unmapped)++;
    std::cerr << "Mapped " << mapped << "/" << domains_.size()
              << " queries (" << unmapped << " unmapped) in " << ms << "ms" << std::endl;
    return ErrorCode::SUCCESS;
}

size_t DomainMapper::mapped_count() const {
    if (streamed_) return streamed_mapped_;
    size_t n = 0;
    for (const auto& r : results_) if (r.mapped) ++n;
    return n;
}

ErrorCode DomainMapper::process_domains_streaming(
    size_t batch_size,
    const std::function<void(std::vector<DomainResult>&)>& on_chunk) {
    if (batch_size == 0) batch_size = domains_.size();
    streamed_ = true;
    streamed_mapped_ = 0;
    streamed_unmapped_ = 0;
    results_.clear();

    const size_t N = domains_.size();
    auto t0 = std::chrono::high_resolution_clock::now();
    for (size_t start = 0; start < N; start += batch_size) {
        const size_t end = std::min(start + batch_size, N);
        std::vector<DomainResult> chunk(end - start);
#ifdef USE_OPENMP
        #pragma omp parallel for schedule(dynamic, 64)
#endif
        for (size_t i = start; i < end; ++i) {
            chunk[i - start] = process_one(domains_[i]);
        }
        for (const auto& r : chunk) {
            if (r.mapped) ++streamed_mapped_; else ++streamed_unmapped_;
        }
        on_chunk(chunk);
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    std::cerr << "Mapped " << streamed_mapped_ << "/" << N
              << " queries (" << streamed_unmapped_ << " unmapped) in " << ms << "ms (streaming)" << std::endl;
    return ErrorCode::SUCCESS;
}
