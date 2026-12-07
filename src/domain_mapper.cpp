#include "domain_mapper.hpp"
#include "utils.hpp"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <set>
#include <unordered_map>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace {

inline bool intervals_overlap(uint32_t a_s, uint32_t a_e, uint32_t b_s, uint32_t b_e) {
    return a_s <= b_e && b_s <= a_e;
}

std::vector<GenomicInterval> cds_in_translation_order(const std::vector<GenomicInterval>& intervals) {
    std::vector<GenomicInterval> cds;
    for (const auto& iv : intervals) if (iv.feature_type == FeatureType::CDS) cds.push_back(iv);
    std::sort(cds.begin(), cds.end(),
              [](const GenomicInterval& a, const GenomicInterval& b) { return a.start < b.start; });
    if (!cds.empty() && cds[0].strand == '-') std::reverse(cds.begin(), cds.end());
    return cds;
}

// Residues are counted from a codon grid that starts `lead` bases before the
// first CDS base. With a complete CDS the first CDS has frame 0 and lead is 0.
// With an incomplete 5' end (cds_start_NF) the first CDS has frame f > 0: its
// first f bases finish a codon that started upstream. Ensembl translates that
// partial codon as residue 1 (padded with Ns, usually an X), so residue k
// starts at CDS nt 3*(k-1) - lead with lead = (3 - f) % 3.
inline uint32_t codon_lead(const std::vector<GenomicInterval>& cds_tx) {
    if (cds_tx.empty()) return 0;
    return (3u - cds_tx.front().phase % 3u) % 3u;
}

std::vector<GenomicInterval> exons_in_genomic_order(const std::vector<GenomicInterval>& intervals) {
    std::vector<GenomicInterval> exons;
    for (const auto& iv : intervals) if (iv.feature_type == FeatureType::EXON) exons.push_back(iv);
    std::sort(exons.begin(), exons.end(),
              [](const GenomicInterval& a, const GenomicInterval& b) { return a.start < b.start; });
    return exons;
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
    // nt of the requested range projected onto the annotated CDS, counted in
    // CDS coordinates (the clamped [domain_nt_start, domain_nt_end]).
    uint32_t mapped_nt = 0;
};

DomainGenomic map_domain_to_genomic(const ProteinDomain& d,
                                    const std::vector<GenomicInterval>& cds_tx_order,
                                    uint32_t lead) {
    DomainGenomic dg;
    if (cds_tx_order.empty()) return dg;

    std::vector<uint32_t> cumulative;
    cumulative.reserve(cds_tx_order.size() + 1);
    cumulative.push_back(0);
    for (const auto& c : cds_tx_order) cumulative.push_back(cumulative.back() + (c.end - c.start + 1));
    uint32_t total_nt = cumulative.back();
    dg.total_protein_length_aa = (total_nt + lead) / 3;

    if (!d.has_domain()) return dg;

    // Domain bounds on the codon grid, then shifted onto CDS nt. Residue 1 of
    // a lead-padded protein only partly lies in the CDS, so clamp at 0.
    uint32_t grid_start = (d.start - 1) * 3;
    uint32_t grid_end = d.end * 3 - 1;
    uint32_t domain_nt_start = grid_start >= lead ? grid_start - lead : 0;
    uint32_t domain_nt_end = grid_end - lead;
    if (domain_nt_end >= total_nt) {
        if (domain_nt_start >= total_nt) return dg;
        domain_nt_end = total_nt - 1;
    } else {
        // fully_mapped: every requested nt was projected onto the annotated
        // CDS. The end fits (this branch); the start fits unless the window
        // begins on the partial first codon (residue 1 of a lead-padded CDS),
        // whose `lead` upstream bases were clamped away above. Equivalent to
        // comparing projected and requested nt, and cheaper.
        dg.fully_mapped = grid_start >= lead;
    }
    // From the same clamped bounds, no extra pass over the CDS.
    dg.mapped_nt = domain_nt_end - domain_nt_start + 1;

    for (size_t i = 0; i < cds_tx_order.size(); ++i) {
        uint32_t cds_nt_start = cumulative[i];
        uint32_t cds_nt_end = cumulative[i + 1] - 1;
        if (!intervals_overlap(domain_nt_start, domain_nt_end, cds_nt_start, cds_nt_end)) continue;

        uint32_t ovl_nt_start = std::max(domain_nt_start, cds_nt_start);
        uint32_t ovl_nt_end = std::min(domain_nt_end, cds_nt_end);
        uint32_t off_s = ovl_nt_start - cds_nt_start;
        uint32_t off_e = ovl_nt_end - cds_nt_start;

        const auto& c = cds_tx_order[i];
        uint32_t g_s, g_e;
        if (c.strand == '-') { g_s = c.end - off_e; g_e = c.end - off_s; }
        else                 { g_s = c.start + off_s; g_e = c.start + off_e; }

        DomainGenomic::Range r;
        r.genomic_start = g_s; r.genomic_end = g_e;
        r.cds_index_in_translation = static_cast<uint32_t>(i);
        r.cumulative_nt_start = ovl_nt_start;
        r.cumulative_nt_end = ovl_nt_end;
        r.aa_overlap_start = (ovl_nt_start + lead) / 3 + 1;
        r.aa_overlap_end = (ovl_nt_end + lead) / 3 + 1;
        dg.ranges.push_back(r);
    }
    return dg;
}

// Overlap of a CDS row (genomic s..e of CDS line `cds_index`, in translation
// order) with the domain: only the domain range projected onto that same CDS
// line counts. CDS lines can share a genome base (a -1 programmed frameshift,
// PEG10): the shared base is coding in both lines, but a domain range on one
// line does not make the other line encode the domain there.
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
CdsCoord cds_genomic_to_aa(const GenomicInterval& c, uint32_t cum_nt_start,
                           uint32_t g_s, uint32_t g_e, uint32_t lead) {
    uint32_t off_s, off_e;
    if (c.strand == '-') { off_s = c.end - g_e; off_e = c.end - g_s; }
    else                 { off_s = g_s - c.start; off_e = g_e - c.start; }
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

DomainMapper::DomainMapper(const GTFParser& parser, OutputKind output_kind)
    : gtf_(parser), output_kind_(output_kind) {
    domains_.reserve(100000);
}

// Largest aa coordinate a query may give: 3 x end must fit the 32-bit nt
// arithmetic (no protein comes near it).
static constexpr unsigned long long kMaxQueryAa = 0xFFFFFFFFull / 3;

ErrorCode DomainMapper::load_domains(const std::string& bed_filename) {
    std::ifstream file(bed_filename);
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open BED file: " << bed_filename << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }
    domains_.clear();
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        // Tab-separated rows keep spaces inside a field (a domain_id such as
        // "zinc finger 1"); rows without a tab are split on whitespace, as
        // before (fields 5+ are free metadata in both).
        std::vector<std::string> cols;
        if (line.find('\t') != std::string::npos) {
            std::istringstream iss(line);
            std::string field;
            while (std::getline(iss, field, '\t')) {
                const size_t a = field.find_first_not_of(" \r\n\v\f");
                const size_t b = field.find_last_not_of(" \r\n\v\f");
                cols.push_back(a == std::string::npos ? std::string() : field.substr(a, b - a + 1));
            }
            while (!cols.empty() && cols.back().empty()) cols.pop_back();
        } else {
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) cols.push_back(tok);
        }
        if (cols.empty() || cols[0].empty()) continue;

        ProteinDomain d;
        d.protein_id = cols[0];

        // Domain coords are optional: none, or 0 0 -> no-domain mode. Anything
        // else must be two whole numbers 1 <= start <= end, small enough for
        // the nt arithmetic (3 x end fits in 32 bits); otherwise the row is
        // refused as invalid_aa_range (the batch goes on).
        auto aa_value = [](const std::string& s, uint32_t& v) {
            if (s.empty() || s.size() > 10) return false;
            for (char c : s) if (c < '0' || c > '9') return false;
            const unsigned long long x = std::stoull(s);
            if (x > kMaxQueryAa) return false;
            v = static_cast<uint32_t>(x);
            return true;
        };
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
        if (cols.size() >= 4) d.domain_id = cols[3];

        if (!d.domain_id.empty()) {
            d.input_id = d.domain_id;
        } else if (d.invalid_range) {
            // the row as written, so it can be found in the input
            d.input_id = d.protein_id + ":" + cols[1] + (cols.size() >= 3 ? "-" + cols[2] : "");
        } else if (d.has_domain()) {
            std::ostringstream oss;
            oss << d.protein_id << ":" << d.start << "-" << d.end;
            d.input_id = oss.str();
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
        // Refused before any lookup: aa_start / aa_end are written NA.
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = utils::strip_version(d.protein_id);
        R.unmapped.domain_id = d.domain_id;
        R.unmapped.aa_start = R.unmapped.aa_end = 0;
        R.unmapped.reason = "invalid_aa_range";
        return R;
    }

    // The BED's "protein_id" field can in fact be an ENSP or an ENST. Try the
    // protein index first; if the id starts with ENST or simply isn't found
    // there, try the transcript index. We also strip the version on both
    // sides (GENCODE → Ensembl interop).
    const std::vector<GenomicInterval>* intervals = nullptr;
    std::string resolved_protein_id = d.protein_id; // may be cleared for non-coding ENST
    std::string resolved_transcript_id;
    std::string input_id_type;

    auto looks_like_transcript = [](const std::string& id) {
        // ENST/ENSMUSTxxx style. Accept both versioned and unversioned. We
        // explicitly check the protein prefix first so a user can still pass
        // anything else (e.g. legacy CCDS ids that happen to live in the
        // protein index).
        if (id.rfind("ENSP", 0) == 0) return false;
        if (id.find("ENST") != std::string::npos) return true;
        return false;
    };

    auto strip_version = [](std::string& id) { id = utils::strip_version(id); };

    if (!looks_like_transcript(d.protein_id)) {
        intervals = gtf_.get_protein_intervals(d.protein_id);
        if (intervals && !intervals->empty()) {
            input_id_type = "protein";      // resolved through the protein index
            strip_version(resolved_protein_id);
            const std::string* tx = gtf_.get_transcript_id(d.protein_id);
            if (tx) resolved_transcript_id = *tx;
        }
    }
    if (!intervals || intervals->empty()) {
        std::string mapped_protein;
        intervals = gtf_.get_transcript_intervals(d.protein_id, &mapped_protein);
        if (intervals && !intervals->empty()) {
            input_id_type = "transcript";   // resolved through the transcript index
            resolved_transcript_id = d.protein_id;
            strip_version(resolved_transcript_id);
            resolved_protein_id = mapped_protein; // already unversioned in index
        }
    }

    if (!intervals || intervals->empty()) {
        // Ids are written version-stripped everywhere, as the index stores
        // them; the lookup itself is unchanged.
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = utils::strip_version(d.protein_id);
        R.unmapped.aa_start = d.start;
        R.unmapped.aa_end = d.end;
        R.unmapped.domain_id = d.domain_id;
        R.unmapped.reason = "protein_not_in_index";
        return R;
    }

    auto cds_tx = cds_in_translation_order(*intervals);
    auto exons = exons_in_genomic_order(*intervals);
    if (cds_tx.empty()) {
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = resolved_protein_id;
        R.unmapped.transcript_id = resolved_transcript_id;   // known already
        R.unmapped.aa_start = d.start;
        R.unmapped.aa_end = d.end;
        R.unmapped.domain_id = d.domain_id;
        R.unmapped.reason = "no_CDS_for_protein";
        R.summary.input_id_type = input_id_type;
        R.refused_known = 1;
        return R;
    }

    char strand = cds_tx.front().strand;
    std::string chrom = cds_tx.front().chromosome;
    std::string transcript_id = resolved_transcript_id.empty()
        ? cds_tx.front().transcript_id : resolved_transcript_id;
    std::string gene_id = !resolved_protein_id.empty()
        ? gtf_.get_gene_id(resolved_protein_id)
        : gtf_.get_gene_id_by_tx(transcript_id);
    if (gene_id.empty()) gene_id = cds_tx.front().gene_id;
    std::string gene_name = !resolved_protein_id.empty()
        ? gtf_.get_gene_name(resolved_protein_id)
        : gtf_.get_gene_name_by_tx(transcript_id);
    if (gene_name.empty()) gene_name = cds_tx.front().gene_name;

    // Transcript-level flags + CDS mismatch.
    TriBool is_mane = gtf_.is_mane_select(transcript_id);
    TriBool is_canon = gtf_.is_ensembl_canonical(transcript_id);
    uint32_t cds_total_nt = !resolved_protein_id.empty()
        ? gtf_.cds_total_nt_for_protein(resolved_protein_id) : 0u;
    if (cds_total_nt == 0) {
        // Fallback: compute on the fly from this transcript's CDS intervals.
        uint64_t sum = 0;
        for (const auto& iv : *intervals) {
            if (iv.feature_type == FeatureType::CDS) sum += (iv.end - iv.start + 1);
        }
        cds_total_nt = static_cast<uint32_t>(sum);
    }
    // A CDS that doesn't end on a codon boundary is expected when the 3' end
    // is tagged incomplete; anything else is flagged as a length mismatch.
    const uint32_t lead = codon_lead(cds_tx);
    const uint8_t cds_start_phase = static_cast<uint8_t>(cds_tx.front().phase % 3);
    uint8_t cds_remainder = static_cast<uint8_t>((cds_total_nt + lead) % 3);
    // CDS ends from the GTF (cds_*_NF tags, RefSeq `partial` + codon lines;
    // see GTFParser::cds_ends) and the first-CDS frame, which shows a missing
    // 5' end in any GTF and any index version. `internal`: the GTF marks the
    // CDS incomplete with both ends present. NA: the GTF does not say.
    const CdsEnds ends = gtf_.cds_ends(transcript_id);
    bool start_incomplete = lead != 0 || ends.start_missing == TriBool::TRUE_;
    bool end_incomplete = ends.end_missing == TriBool::TRUE_;
    bool cds_mismatch = cds_remainder != 0 && !end_incomplete;
    const char* cds_incomplete =
        start_incomplete && end_incomplete ? "both"
        : start_incomplete                 ? "start"
        : end_incomplete                   ? "end"
        : ends.internal                    ? "internal"
        : (ends.start_missing == TriBool::FALSE_ && ends.end_missing == TriBool::FALSE_)
                                           ? "no"
                                           : "NA";

    uint32_t n_short_introns = 0;
    for (size_t i = 1; i < exons.size(); ++i) {
        if (exons[i - 1].end + 1 < exons[i].start
                && exons[i].start - exons[i - 1].end - 1 < short_intron_nt_) {
            ++n_short_introns;
        }
    }

    DomainGenomic dg = map_domain_to_genomic(d, cds_tx, lead);

    // Unmapped if a domain was requested but didn't intersect any CDS.
    if (d.has_domain() && dg.ranges.empty()) {
        R.unmapped.input_id = d.input_id;
        R.unmapped.protein_id = resolved_protein_id;
        R.unmapped.transcript_id = transcript_id;            // resolved above
        R.unmapped.aa_start = d.start;
        R.unmapped.aa_end = d.end;
        R.unmapped.domain_id = d.domain_id;
        // Everything below was computed before the refusal: keep it for the
        // summary row (it explains e.g. domain_beyond_protein_length).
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
            s.n_short_introns = n_short_introns;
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
    uint32_t domain_length_nt = d.has_domain() ? (d.end - d.start + 1) * 3 : 0;
    uint32_t domain_g_min = 0, domain_g_max = 0;
    if (!dg.ranges.empty()) {
        domain_g_min = dg.ranges.front().genomic_start;
        domain_g_max = dg.ranges.front().genomic_end;
        for (const auto& r : dg.ranges) {
            domain_g_min = std::min(domain_g_min, r.genomic_start);
            domain_g_max = std::max(domain_g_max, r.genomic_end);
        }
    }

    // ----- span (only when a domain exists and was mapped) -----
    if (d.has_domain() && !dg.ranges.empty()) {
        SpanRow s;
        s.chrom = chrom;
        s.genomic_start = domain_g_min;
        s.genomic_end = domain_g_max;
        s.strand = strand;
        s.input_id = d.input_id;
        s.protein_id = resolved_protein_id;
        s.domain_id = d.domain_id;
        s.gene_name = gene_name;
        R.span = s;
        R.has_span = true;
    }

    // ----- summary -----
    {
        MappingSummaryRow s;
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
        s.n_short_introns = n_short_introns;
        s.input_id_type = input_id_type;
        R.summary = s;
    }

    // ----- isoform_structure rows -----
    // We always build them: they back coding, introns, isoform, and (via filtering) all.

    // Cumulative nt offsets per CDS in translation order.
    std::vector<uint32_t> cum_nt(cds_tx.size() + 1, 0);
    for (size_t i = 0; i < cds_tx.size(); ++i) cum_nt[i + 1] = cum_nt[i] + (cds_tx[i].end - cds_tx[i].start + 1);
    // Map CDS genomic start -> translation index.
    std::unordered_map<uint32_t, size_t> cds_start_to_tx_idx;
    for (size_t i = 0; i < cds_tx.size(); ++i) cds_start_to_tx_idx[cds_tx[i].start] = i;

    std::vector<GenomicInterval> cds_gen = cds_tx;
    std::sort(cds_gen.begin(), cds_gen.end(),
              [](const GenomicInterval& a, const GenomicInterval& b) { return a.start < b.start; });
    uint32_t cds_min_g = cds_gen.front().start;
    uint32_t cds_max_g = cds_gen.back().end;

    auto classify_utr = [&](uint32_t s, uint32_t e) -> PlotFeatureType {
        if (strand == '+') {
            return (e < cds_min_g) ? PlotFeatureType::FIVE_PRIME_UTR
                                   : PlotFeatureType::THREE_PRIME_UTR;
        } else {
            return (e < cds_min_g) ? PlotFeatureType::THREE_PRIME_UTR
                                   : PlotFeatureType::FIVE_PRIME_UTR;
        }
    };

    // Initial rows in genomic order: introns between exons, then UTR/CDS within each exon.
    std::vector<IsoformSegmentRow> rows;
    rows.reserve(exons.size() * 3);

    for (size_t ei = 0; ei < exons.size(); ++ei) {
        if (ei > 0) {
            const auto& prev = exons[ei - 1];
            const auto& cur = exons[ei];
            if (prev.end + 1 <= cur.start - 1) {
                IsoformSegmentRow ir;
                ir.chrom = chrom; ir.strand = strand;
                ir.feature_genomic_start = prev.end + 1;
                ir.feature_genomic_end = cur.start - 1;
                ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
                ir.feature_type = ir.feature_length_nt < short_intron_nt_
                    ? PlotFeatureType::GAP : PlotFeatureType::INTRON;
                rows.push_back(std::move(ir));
            }
        }
        const auto& exon = exons[ei];
        std::vector<const GenomicInterval*> covering;
        for (const auto& c : cds_gen) {
            if (intervals_overlap(c.start, c.end, exon.start, exon.end)) covering.push_back(&c);
        }
        std::sort(covering.begin(), covering.end(),
                  [](const GenomicInterval* a, const GenomicInterval* b) { return a->start < b->start; });

        uint32_t cursor = exon.start;
        for (const auto* cp : covering) {
            uint32_t cs = std::max(cp->start, exon.start);
            uint32_t ce = std::min(cp->end, exon.end);
            if (cursor < cs) {
                IsoformSegmentRow ir;
                ir.chrom = chrom; ir.strand = strand;
                ir.exon_number = exon.exon_number;
                ir.feature_genomic_start = cursor;
                ir.feature_genomic_end = cs - 1;
                ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
                ir.feature_type = classify_utr(ir.feature_genomic_start, ir.feature_genomic_end);
                rows.push_back(std::move(ir));
            }
            {
                IsoformSegmentRow ir;
                ir.chrom = chrom; ir.strand = strand;
                ir.exon_number = exon.exon_number;
                ir.feature_type = PlotFeatureType::CDS;
                ir.feature_genomic_start = cs;
                ir.feature_genomic_end = ce;
                ir.feature_length_nt = ce - cs + 1;
                ir.has_cds_coords = true;
                auto it = cds_start_to_tx_idx.find(cp->start);
                if (it != cds_start_to_tx_idx.end()) {
                    size_t tx_i = it->second;
                    ir.source_cds_index = static_cast<uint32_t>(tx_i);
                    CdsCoord cc = cds_genomic_to_aa(cds_tx[tx_i], cum_nt[tx_i], cs, ce, lead);
                    ir.cds_nt_start = cc.cds_nt_start;
                    ir.cds_nt_end = cc.cds_nt_end;
                    ir.aa_start_encoded = cc.aa_start;
                    ir.aa_end_encoded = cc.aa_end;
                }
                rows.push_back(std::move(ir));
            }
            cursor = ce + 1;
        }
        if (cursor <= exon.end) {
            IsoformSegmentRow ir;
            ir.chrom = chrom; ir.strand = strand;
            ir.exon_number = exon.exon_number;
            ir.feature_genomic_start = cursor;
            ir.feature_genomic_end = exon.end;
            ir.feature_length_nt = ir.feature_genomic_end - ir.feature_genomic_start + 1;
            ir.feature_type = classify_utr(ir.feature_genomic_start, ir.feature_genomic_end);
            rows.push_back(std::move(ir));
        }
    }

    // Split CDS rows where the domain partially overlaps.
    std::vector<IsoformSegmentRow> rows2;
    rows2.reserve(rows.size() * 2);
    for (auto& ir : rows) {
        if (ir.feature_type != PlotFeatureType::CDS || !d.has_domain()) {
            rows2.push_back(std::move(ir));
            continue;
        }
        uint32_t ovl_s = 0, ovl_e = 0;
        bool any = genomic_overlaps_any_domain_range(ir.feature_genomic_start, ir.feature_genomic_end,
                                                    dg.ranges, ir.source_cds_index, ovl_s, ovl_e);
        if (!any) { rows2.push_back(std::move(ir)); continue; }
        auto make_cds_row = [&](uint32_t s, uint32_t e) {
            IsoformSegmentRow nr = ir;
            nr.feature_genomic_start = s;
            nr.feature_genomic_end = e;
            nr.feature_length_nt = e - s + 1;
            size_t tx_i = ir.source_cds_index;
            CdsCoord cc = cds_genomic_to_aa(cds_tx[tx_i], cum_nt[tx_i], s, e, lead);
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

    // Genomic ordering.
    uint32_t ord_g = 0;
    for (auto& ir : rows2) ir.feature_order_genomic = ++ord_g;
    if (strand == '-') {
        uint32_t n = static_cast<uint32_t>(rows2.size());
        for (auto& ir : rows2) ir.feature_order_transcript = n - ir.feature_order_genomic + 1;
    } else {
        for (auto& ir : rows2) ir.feature_order_transcript = ir.feature_order_genomic;
    }

    // Assign feature_id and feature_part.
    //   CDS:    feature_id = "CDS_<source_cds_index+1>" (stable across splits)
    //           feature_part = 1..K within rows sharing the same source_cds_index,
    //                           in translation order (= order_transcript ascending).
    //   UTR:    numbered separately per UTR kind, in translation order
    //   intron: numbered in translation order
    {
        // Index of rows by translation order.
        std::vector<size_t> idx(rows2.size());
        for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
        std::sort(idx.begin(), idx.end(),
                  [&](size_t a, size_t b) {
                      return rows2[a].feature_order_transcript < rows2[b].feature_order_transcript;
                  });

        std::unordered_map<int, uint32_t> per_utr_counter;       // by PlotFeatureType
        uint32_t intron_counter = 0;
        uint32_t gap_counter = 0;
        // For CDS: source_cds_index -> running part counter
        std::unordered_map<uint32_t, uint32_t> cds_part_counter;

        for (size_t k : idx) {
            auto& r = rows2[k];
            switch (r.feature_type) {
                case PlotFeatureType::CDS: {
                    r.feature_id = "CDS_" + std::to_string(r.source_cds_index + 1);
                    r.feature_part = ++cds_part_counter[r.source_cds_index];
                    break;
                }
                case PlotFeatureType::INTRON: {
                    ++intron_counter;
                    r.feature_id = "intron_" + std::to_string(intron_counter);
                    r.feature_part = 1;
                    break;
                }
                case PlotFeatureType::GAP: {
                    r.feature_id = "gap_" + std::to_string(++gap_counter);
                    r.feature_part = 1;
                    break;
                }
                case PlotFeatureType::FIVE_PRIME_UTR:
                case PlotFeatureType::THREE_PRIME_UTR: {
                    int key = static_cast<int>(r.feature_type);
                    uint32_t n = ++per_utr_counter[key];
                    r.feature_id = plot_feature_to_string(r.feature_type) + "_" + std::to_string(n);
                    r.feature_part = 1;
                    break;
                }
            }
        }
    }

    // Identity + overlap classification + plot_group.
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
            // plot_group: just the feature type, no domain coloring.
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
                const GenomicInterval& seg = cds_tx[r.source_cds_index];
                r.fraction_of_cds_segment_in_domain = ovl_len / static_cast<double>(seg.end - seg.start + 1);
                r.fraction_of_domain_in_cds_segment = domain_length_nt > 0
                    ? ovl_len / static_cast<double>(domain_length_nt) : 0.0;
            } else {
                r.overlap = DomainOverlapKind::NO;
            }
        } else if (r.feature_type == PlotFeatureType::INTRON
                   || r.feature_type == PlotFeatureType::GAP) {
            r.overlap = (r.feature_genomic_start >= domain_g_min && r.feature_genomic_end <= domain_g_max)
                ? DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN
                : DomainOverlapKind::NO;
        } else {
            r.overlap = DomainOverlapKind::NO;
        }
        r.plot_group = plot_group_for(r.feature_type, r.overlap);
    }

    // ----- Derived architecture metrics on the summary row -----
    // Computed here (not in the summary block above) because they need the
    // fully classified `rows2`. Zero/false for no-domain or unmapped queries.
    if (d.has_domain()) {
        std::unordered_map<uint32_t, double> fraction_by_segment;   // source_cds_index (CDS line) → Σ fraction_of_domain
        uint32_t n_introns_spanned = 0;
        uint32_t intron_burden_nt = 0;
        for (const auto& r : rows2) {
            if (r.overlap == DomainOverlapKind::CODING_OVERLAP) {
                fraction_by_segment[r.source_cds_index] += r.fraction_of_domain_in_cds_segment;
            } else if (r.overlap == DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN
                       && r.feature_type == PlotFeatureType::INTRON) {
                ++n_introns_spanned;
                intron_burden_nt += r.feature_length_nt;
            }
        }
        double max_fraction = 0.0;
        for (const auto& kv : fraction_by_segment) {
            if (kv.second > max_fraction) max_fraction = kv.second;
        }
        R.summary.n_coding_exons_touched = static_cast<uint32_t>(fraction_by_segment.size());
        R.summary.n_introns_spanned = n_introns_spanned;
        R.summary.is_single_cds_segment = (fraction_by_segment.size() == 1);
        R.summary.fraction_domain_in_largest_cds_segment = max_fraction;
        R.summary.intron_burden_nt = intron_burden_nt;
    }

    R.isoform_segments = std::move(rows2);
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
        // chunk goes out of scope at end of iteration, freeing per-result rows.
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    std::cerr << "Mapped " << streamed_mapped_ << "/" << N
              << " queries (" << streamed_unmapped_ << " unmapped) in "
              << ms << "ms (batch_size=" << batch_size << ")" << std::endl;
    return ErrorCode::SUCCESS;
}
