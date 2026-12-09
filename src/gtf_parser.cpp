#include "gtf_parser.hpp"
#include "utils.hpp"
#include <algorithm>
#include <charconv>
#include <cstring>
#include <fstream>
#include <sstream>

#ifdef USE_ZLIB
#include <zlib.h>
#endif

namespace {

constexpr size_t kIoBufSize = 1 << 20; // 1 MiB

// Fast buffered line reader: handles both uncompressed and gzipped files when
// zlib is linked, otherwise falls back to a 1 MiB buffered std::ifstream.
class FastLineReader {
public:
    explicit FastLineReader(const std::string& path) : buf_(kIoBufSize) {
#ifdef USE_ZLIB
        gz_ = gzopen(path.c_str(), "rb");
        if (gz_) gzbuffer(gz_, static_cast<unsigned>(kIoBufSize));
#else
        file_.rdbuf()->pubsetbuf(buf_.data(), static_cast<std::streamsize>(buf_.size()));
        file_.open(path, std::ios::binary);
#endif
    }

    ~FastLineReader() {
#ifdef USE_ZLIB
        if (gz_) gzclose(gz_);
#endif
    }

    bool is_open() const {
#ifdef USE_ZLIB
        return gz_ != nullptr;
#else
        return file_.is_open();
#endif
    }

    bool next_line(std::string& out) {
#ifdef USE_ZLIB
        out.clear();
        while (true) {
            if (pos_ < end_) {
                const char* nl = static_cast<const char*>(
                    std::memchr(buf_.data() + pos_, '\n', end_ - pos_));
                if (nl) {
                    size_t len = static_cast<size_t>(nl - (buf_.data() + pos_));
                    if (len > 0 && buf_[pos_ + len - 1] == '\r') --len;
                    out.append(buf_.data() + pos_, len);
                    pos_ = static_cast<size_t>(nl - buf_.data()) + 1;
                    return true;
                }
                out.append(buf_.data() + pos_, end_ - pos_);
                pos_ = end_;
            }
            int n = gzread(gz_, buf_.data(), static_cast<unsigned>(buf_.size()));
            if (n <= 0) {
                if (!out.empty()) {
                    if (out.back() == '\r') out.pop_back();
                    return true;
                }
                return false;
            }
            pos_ = 0;
            end_ = static_cast<size_t>(n);
        }
#else
        if (!std::getline(file_, out)) return false;
        if (!out.empty() && out.back() == '\r') out.pop_back();
        return true;
#endif
    }

private:
    std::vector<char> buf_;
#ifdef USE_ZLIB
    gzFile gz_ = nullptr;
    size_t pos_ = 0;
    size_t end_ = 0;
#else
    std::ifstream file_;
#endif
};

// True iff `pos` begins a fresh `key "...";` attribute entry rather than the
// suffix of another key (e.g., `locus_tag` vs `tag`, `orig_gene` vs `gene`).
inline bool is_gtf_attr_start(std::string_view attrs, size_t pos) {
    if (pos == 0) return true;
    if (pos >= 2 && attrs[pos - 2] == ';' && attrs[pos - 1] == ' ') return true;
    if (attrs[pos - 1] == ';' || attrs[pos - 1] == '\t') return true;
    if (attrs[pos - 1] == ' ') {
        // Walk back over multiple spaces after ';'.
        size_t p = pos - 1;
        while (p > 0 && attrs[p] == ' ') --p;
        if (p == 0 || attrs[p] == ';') return true;
    }
    return false;
}

// Zero-alloc GTF attribute extractor with word-boundary enforcement (Bug 2 fix).
std::string_view extract_gtf_attr(std::string_view attrs, std::string_view key) {
    const size_t klen = key.size();
    size_t pos = 0;
    while ((pos = attrs.find(key, pos)) != std::string_view::npos) {
        if (pos + klen + 2 <= attrs.size()
                && attrs[pos + klen] == ' '
                && attrs[pos + klen + 1] == '"'
                && is_gtf_attr_start(attrs, pos)) {
            size_t s = pos + klen + 2;
            size_t e = attrs.find('"', s);
            if (e == std::string_view::npos) return {};
            return attrs.substr(s, e - s);
        }
        pos += klen;
    }
    return {};
}

// Zero-alloc GFF3 attribute extractor (`key=value;`) with boundary check.
std::string_view extract_gff3_attr(std::string_view attrs, std::string_view key) {
    const size_t klen = key.size();
    size_t pos = 0;
    while ((pos = attrs.find(key, pos)) != std::string_view::npos) {
        if ((pos == 0 || attrs[pos - 1] == ';')
                && pos + klen < attrs.size()
                && attrs[pos + klen] == '=') {
            size_t s = pos + klen + 1;
            size_t e = attrs.find(';', s);
            return (e == std::string_view::npos) ? attrs.substr(s) : attrs.substr(s, e - s);
        }
        pos += klen;
    }
    return {};
}

inline bool parse_u32(std::string_view sv, uint32_t& out) {
    if (sv.empty()) return false;
    auto [ptr, ec] = std::from_chars(sv.data(), sv.data() + sv.size(), out);
    return ec == std::errc() && ptr == sv.data() + sv.size();
}

// Split up to 9 tab-separated GTF/GFF3 columns as string_views (zero alloc).
bool split_9_cols(std::string_view line, std::string_view cols[9]) {
    size_t start = 0;
    for (int i = 0; i < 8; ++i) {
        size_t tab = line.find('\t', start);
        if (tab == std::string_view::npos) return false;
        cols[i] = line.substr(start, tab - start);
        start = tab + 1;
    }
    cols[8] = line.substr(start);
    return true;
}

// Secondary placement detection (order-independent primary placement selection):
// RefSeq PAR/alt/patch placements carry a numeric `_1`, `_2`, ... suffix
// (after version stripping), and GENCODE PAR_Y placements carry `_PAR_Y`.
bool is_secondary_placement(std::string_view tid) {
    if (tid.size() > 6 && tid.substr(tid.size() - 6) == "_PAR_Y") return true;
    if (tid.size() >= 6 && (tid[0] == 'N' || tid[0] == 'X')
            && (tid[1] == 'M' || tid[1] == 'R') && tid[2] == '_') {
        size_t us = tid.find('_', 3);
        if (us != std::string_view::npos && us + 1 < tid.size()) {
            bool all_digits = true;
            for (size_t k = us + 1; k < tid.size(); ++k) {
                if (tid[k] < '0' || tid[k] > '9') { all_digits = false; break; }
            }
            if (all_digits) return true;
        }
    }
    return false;
}

std::string_view strip_gff3_prefix(std::string_view id) {
    for (std::string_view pfx : {"rna-", "transcript:", "gene-", "gene:", "cds-", "CDS:"}) {
        if (id.size() > pfx.size() && id.substr(0, pfx.size()) == pfx) {
            return id.substr(pfx.size());
        }
    }
    return id;
}

struct TempTranscript {
    std::string transcript_id;
    std::string protein_id;
    std::string gene_id;
    std::string gene_name;
    uint32_t chrom_id = 0;
    char strand = '+';
    bool has_coords = false;
    TranscriptFlags flags;
    std::vector<CompactInterval> exons;
    std::vector<CompactInterval> cds;
};

struct GffGeneMeta {
    std::string gene_id;
    std::string gene_name;
};

struct GffTxMeta {
    std::string transcript_id;
    std::string gene_id;
    std::string gene_name;
};

} // namespace

GTFParser::GTFParser() : lines_processed_(0) {
    transcript_to_idx_.reserve(INITIAL_PROTEIN_CAPACITY * 2);
    protein_to_tx_idx_.reserve(INITIAL_PROTEIN_CAPACITY);
}

uint32_t GTFParser::intern_chrom(std::string_view chrom) {
    std::string key(chrom);
    auto it = chrom_to_id_.find(key);
    if (it != chrom_to_id_.end()) return it->second;
    uint32_t id = static_cast<uint32_t>(chroms_.size());
    chroms_.push_back(key);
    chrom_to_id_.emplace(std::move(key), id);
    return id;
}

ErrorCode GTFParser::load_gtf(const std::string& filename) {
    FastLineReader reader(filename);
    if (!reader.is_open()) {
        std::cerr << "Error: Cannot open GTF file: " << filename << std::endl;
        return ErrorCode::FILE_NOT_FOUND;
    }

    clear();
    current_file_ = filename;
    lines_processed_ = 0;

    std::vector<TempTranscript> temp_txs;
    temp_txs.reserve(INITIAL_PROTEIN_CAPACITY * 2);
    std::unordered_map<std::string, uint32_t> temp_tx_map;
    temp_tx_map.reserve(INITIAL_PROTEIN_CAPACITY * 2);

    // GFF3 parent resolution tables (allocated only if GFF3 is detected).
    bool is_gff3 = false;
    bool format_detected = false;
    std::unordered_map<std::string, GffGeneMeta> gff_genes;
    std::unordered_map<std::string, GffTxMeta> gff_txs;

    auto get_or_create_tx = [&](const std::string& norm_tid) -> TempTranscript& {
        auto it = temp_tx_map.find(norm_tid);
        if (it != temp_tx_map.end()) return temp_txs[it->second];
        uint32_t idx = static_cast<uint32_t>(temp_txs.size());
        temp_tx_map.emplace(norm_tid, idx);
        temp_txs.emplace_back();
        temp_txs.back().transcript_id = norm_tid;
        return temp_txs.back();
    };

    auto apply_tag = [&](TranscriptFlags& tf, std::string_view t) {
        if (t == "MANE_Select" || t == "MANE Select") {
            tf.is_mane_select = true;
            gtf_has_mane_tag_ = true;
        } else if (t == "Ensembl_canonical") {
            tf.is_ensembl_canonical = true;
            gtf_has_canonical_tag_ = true;
        } else if (t == "cds_start_NF") {
            tf.cds_start_nf = true;
            gtf_uses_nf_tags_ = true;
        } else if (t == "cds_end_NF") {
            tf.cds_end_nf = true;
            gtf_uses_nf_tags_ = true;
        }
    };

    auto parse_gtf_tags = [&](std::string_view attrs, TranscriptFlags& tf) {
        const std::string_view needle = "tag \"";
        size_t pos = 0;
        while ((pos = attrs.find(needle, pos)) != std::string_view::npos) {
            if (!is_gtf_attr_start(attrs, pos)) { pos += needle.size(); continue; }
            gtf_has_tags_ = true;
            size_t s = pos + needle.size();
            size_t e = attrs.find('"', s);
            if (e == std::string_view::npos) break;
            apply_tag(tf, attrs.substr(s, e - s));
            pos = e + 1;
        }
    };

    auto parse_bio_exceptions_gtf = [&](std::string_view attrs, TranscriptFlags& tf) {
        if (attrs.find("transl_except") != std::string_view::npos) {
            auto te = extract_gtf_attr(attrs, "transl_except");
            if (!te.empty()) {
                tf.has_transl_except = true;
                if (te.find("aa:Sec") != std::string_view::npos) tf.has_selenocysteine = true;
            }
        }
        if (attrs.find("exception") != std::string_view::npos) {
            auto ex = extract_gtf_attr(attrs, "exception");
            if (ex.find("ribosomal slippage") != std::string_view::npos) tf.has_ribosomal_slippage = true;
            if (ex.find("RNA editing") != std::string_view::npos) tf.has_rna_editing = true;
        }
    };

    auto parse_bio_exceptions_gff3 = [&](std::string_view attrs, TranscriptFlags& tf) {
        if (attrs.find("transl_except=") != std::string_view::npos) {
            auto te = extract_gff3_attr(attrs, "transl_except");
            if (!te.empty()) {
                tf.has_transl_except = true;
                if (te.find("aa:Sec") != std::string_view::npos || te.find("aa%3ASec") != std::string_view::npos)
                    tf.has_selenocysteine = true;
            }
        }
        if (attrs.find("exception=") != std::string_view::npos) {
            auto ex = extract_gff3_attr(attrs, "exception");
            if (ex.find("ribosomal slippage") != std::string_view::npos || ex.find("ribosomal%20slippage") != std::string_view::npos)
                tf.has_ribosomal_slippage = true;
            if (ex.find("RNA editing") != std::string_view::npos || ex.find("RNA%20editing") != std::string_view::npos)
                tf.has_rna_editing = true;
        }
        if (attrs.find("tag=") != std::string_view::npos) {
            auto tags = extract_gff3_attr(attrs, "tag");
            if (!tags.empty()) {
                gtf_has_tags_ = true;
                size_t p = 0;
                while (p < tags.size()) {
                    size_t c = tags.find(',', p);
                    std::string_view tok = (c == std::string_view::npos) ? tags.substr(p) : tags.substr(p, c - p);
                    apply_tag(tf, tok);
                    if (c == std::string_view::npos) break;
                    p = c + 1;
                }
            }
        }
    };

    std::string line;
    line.reserve(MAX_LINE_LENGTH);
    std::string_view cols[9];

    auto start_time = std::chrono::high_resolution_clock::now();

    while (reader.next_line(line)) {
        ++lines_processed_;
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (!format_detected && line.rfind("##gff-version 3", 0) == 0) {
                is_gff3 = true;
                format_detected = true;
            }
            continue;
        }

        if (!split_9_cols(line, cols)) continue;

        if (!format_detected) {
            // Auto-detect GFF3 vs GTF from column 9 on first non-comment line.
            std::string_view a = cols[8];
            if (a.find("transcript_id \"") == std::string_view::npos
                    && a.find("gene_id \"") == std::string_view::npos
                    && a.find('=') != std::string_view::npos) {
                is_gff3 = true;
            }
            format_detected = true;
        }

        const std::string_view feat = cols[2];

        if (!is_gff3) {
            // Fast path: skip irrelevant GTF features before touching attributes.
            const bool is_exon = (feat == "exon");
            const bool is_cds = (!is_exon && feat == "CDS");
            const bool is_start = (!is_exon && !is_cds && feat == "start_codon");
            const bool is_stop = (!is_exon && !is_cds && !is_start && feat == "stop_codon");
            const bool is_sec = (!is_exon && !is_cds && !is_start && !is_stop && feat == "Selenocysteine");
            if (!is_exon && !is_cds && !is_start && !is_stop && !is_sec) continue;

            const std::string_view attrs = cols[8];
            if (is_start || is_stop || is_sec) {
                std::string_view tid_sv = extract_gtf_attr(attrs, "transcript_id");
                if (!tid_sv.empty()) {
                    TempTranscript& tt = get_or_create_tx(utils::strip_version(std::string(tid_sv)));
                    if (is_start) { tt.flags.has_start_codon = true; gtf_has_codon_lines_ = true; }
                    else if (is_stop) { tt.flags.has_stop_codon = true; gtf_has_codon_lines_ = true; }
                    else { tt.flags.has_selenocysteine = true; }
                }
                continue;
            }

            uint32_t start_pos = 0, end_pos = 0;
            if (!parse_u32(cols[3], start_pos) || !parse_u32(cols[4], end_pos)) continue;
            if (cols[6].empty()) continue;
            char strand = cols[6][0];
            uint8_t phase = 0;
            if (!cols[7].empty() && cols[7][0] >= '0' && cols[7][0] <= '2') {
                phase = static_cast<uint8_t>(cols[7][0] - '0');
            }

            std::string_view gid_sv = extract_gtf_attr(attrs, "gene_id");
            std::string_view tid_sv = extract_gtf_attr(attrs, "transcript_id");
            if (gid_sv.empty() || tid_sv.empty()) continue;

            std::string_view pid_sv = extract_gtf_attr(attrs, "protein_id");
            std::string_view gname_sv = extract_gtf_attr(attrs, "gene_name");
            if (gname_sv.empty()) gname_sv = extract_gtf_attr(attrs, "gene");
            std::string_view exnum_sv = extract_gtf_attr(attrs, "exon_number");

            uint32_t ex_num = 0;
            if (!exnum_sv.empty()) parse_u32(exnum_sv, ex_num);

            std::string norm_tid = utils::strip_version(std::string(tid_sv));
            TempTranscript& tt = get_or_create_tx(norm_tid);
            if (!tt.has_coords) {
                tt.chrom_id = intern_chrom(cols[0]);
                tt.strand = strand;
                tt.has_coords = true;
            }
            if (tt.gene_id.empty()) tt.gene_id = utils::strip_version(std::string(gid_sv));
            if (tt.gene_name.empty() && !gname_sv.empty()) tt.gene_name.assign(gname_sv);
            if (tt.protein_id.empty() && !pid_sv.empty()) {
                tt.protein_id = utils::strip_version(std::string(pid_sv));
            }

            CompactInterval iv;
            iv.start = start_pos;
            iv.end = end_pos;
            iv.exon_number = ex_num;
            iv.phase = phase;
            iv.feature_type = is_exon ? static_cast<uint8_t>(FeatureType::EXON)
                                      : static_cast<uint8_t>(FeatureType::CDS);
            if (is_exon) tt.exons.push_back(iv);
            else tt.cds.push_back(iv);

            if (is_cds && extract_gtf_attr(attrs, "partial") == "true") {
                tt.flags.cds_partial = true;
                gtf_uses_partial_ = true;
            }
            parse_gtf_tags(attrs, tt.flags);
            parse_bio_exceptions_gtf(attrs, tt.flags);
        } else {
            // GFF3 mode
            const std::string_view attrs = cols[8];
            if (feat == "gene" || feat == "pseudogene") {
                std::string_view id_sv = extract_gff3_attr(attrs, "ID");
                if (!id_sv.empty()) {
                    std::string_view gid_sv = extract_gff3_attr(attrs, "gene_id");
                    if (gid_sv.empty()) gid_sv = extract_gff3_attr(attrs, "Name");
                    if (gid_sv.empty()) gid_sv = strip_gff3_prefix(id_sv);
                    std::string_view gname_sv = extract_gff3_attr(attrs, "gene_name");
                    if (gname_sv.empty()) gname_sv = extract_gff3_attr(attrs, "gene");
                    if (gname_sv.empty()) gname_sv = extract_gff3_attr(attrs, "Name");
                    gff_genes[std::string(id_sv)] = {
                        utils::strip_version(std::string(gid_sv)),
                        std::string(gname_sv)
                    };
                }
                continue;
            }

            const bool is_exon = (feat == "exon");
            const bool is_cds = (!is_exon && feat == "CDS");
            const bool is_start = (!is_exon && !is_cds && feat == "start_codon");
            const bool is_stop = (!is_exon && !is_cds && !is_start && feat == "stop_codon");
            const bool is_sec = (!is_exon && !is_cds && !is_start && !is_stop && feat == "Selenocysteine");

            if (!is_exon && !is_cds && !is_start && !is_stop && !is_sec) {
                // Transcript-level feature (mRNA, transcript, lnc_RNA, etc.)
                std::string_view id_sv = extract_gff3_attr(attrs, "ID");
                std::string_view parent_sv = extract_gff3_attr(attrs, "Parent");
                if (!id_sv.empty() && !parent_sv.empty()) {
                    std::string_view tid_sv = extract_gff3_attr(attrs, "transcript_id");
                    if (tid_sv.empty()) tid_sv = extract_gff3_attr(attrs, "Name");
                    if (tid_sv.empty()) tid_sv = strip_gff3_prefix(id_sv);
                    std::string norm_tid = utils::strip_version(std::string(tid_sv));

                    GffTxMeta meta;
                    meta.transcript_id = norm_tid;
                    auto git = gff_genes.find(std::string(parent_sv));
                    if (git != gff_genes.end()) {
                        meta.gene_id = git->second.gene_id;
                        meta.gene_name = git->second.gene_name;
                    }
                    std::string_view gid_sv = extract_gff3_attr(attrs, "gene_id");
                    if (!gid_sv.empty()) meta.gene_id = utils::strip_version(std::string(gid_sv));
                    if (meta.gene_id.empty()) meta.gene_id = utils::strip_version(std::string(strip_gff3_prefix(parent_sv)));
                    std::string_view gname_sv = extract_gff3_attr(attrs, "gene_name");
                    if (gname_sv.empty()) gname_sv = extract_gff3_attr(attrs, "gene");
                    if (!gname_sv.empty()) meta.gene_name.assign(gname_sv);

                    gff_txs[std::string(id_sv)] = meta;
                    TempTranscript& tt = get_or_create_tx(norm_tid);
                    if (tt.gene_id.empty()) tt.gene_id = meta.gene_id;
                    if (tt.gene_name.empty()) tt.gene_name = meta.gene_name;
                    parse_bio_exceptions_gff3(attrs, tt.flags);
                }
                continue;
            }

            uint32_t start_pos = 0, end_pos = 0;
            if ((is_exon || is_cds) && (!parse_u32(cols[3], start_pos) || !parse_u32(cols[4], end_pos))) continue;
            if (cols[6].empty()) continue;
            char strand = cols[6][0];
            uint8_t phase = 0;
            if (!cols[7].empty() && cols[7][0] >= '0' && cols[7][0] <= '2') {
                phase = static_cast<uint8_t>(cols[7][0] - '0');
            }

            std::string_view parents_sv = extract_gff3_attr(attrs, "Parent");
            std::string_view direct_tid = extract_gff3_attr(attrs, "transcript_id");
            std::string_view pid_sv = extract_gff3_attr(attrs, "protein_id");
            if (pid_sv.empty() && is_cds) {
                std::string_view name_sv = extract_gff3_attr(attrs, "Name");
                if (!name_sv.empty()) pid_sv = strip_gff3_prefix(name_sv);
            }
            std::string_view exnum_sv = extract_gff3_attr(attrs, "exon_number");
            if (exnum_sv.empty()) exnum_sv = extract_gff3_attr(attrs, "rank");
            uint32_t ex_num = 0;
            if (!exnum_sv.empty()) parse_u32(exnum_sv, ex_num);

            auto handle_parent = [&](std::string_view parent_key) {
                std::string norm_tid;
                std::string gid, gname;
                auto tit = gff_txs.find(std::string(parent_key));
                if (tit != gff_txs.end()) {
                    norm_tid = tit->second.transcript_id;
                    gid = tit->second.gene_id;
                    gname = tit->second.gene_name;
                } else if (!direct_tid.empty()) {
                    norm_tid = utils::strip_version(std::string(direct_tid));
                } else if (!parent_key.empty()) {
                    norm_tid = utils::strip_version(std::string(strip_gff3_prefix(parent_key)));
                }
                if (norm_tid.empty()) return;

                TempTranscript& tt = get_or_create_tx(norm_tid);
                if (is_start) { tt.flags.has_start_codon = true; gtf_has_codon_lines_ = true; return; }
                if (is_stop)  { tt.flags.has_stop_codon = true; gtf_has_codon_lines_ = true; return; }
                if (is_sec)   { tt.flags.has_selenocysteine = true; return; }

                if (!tt.has_coords) {
                    tt.chrom_id = intern_chrom(cols[0]);
                    tt.strand = strand;
                    tt.has_coords = true;
                }
                if (tt.gene_id.empty()) {
                    if (!gid.empty()) tt.gene_id = gid;
                    else {
                        std::string_view g = extract_gff3_attr(attrs, "gene_id");
                        if (g.empty()) g = extract_gff3_attr(attrs, "gene");
                        if (!g.empty()) tt.gene_id = utils::strip_version(std::string(g));
                    }
                }
                if (tt.gene_name.empty()) {
                    if (!gname.empty()) tt.gene_name = gname;
                    else {
                        std::string_view gn = extract_gff3_attr(attrs, "gene_name");
                        if (gn.empty()) gn = extract_gff3_attr(attrs, "gene");
                        if (!gn.empty()) tt.gene_name.assign(gn);
                    }
                }
                if (tt.protein_id.empty() && !pid_sv.empty()) {
                    tt.protein_id = utils::strip_version(std::string(pid_sv));
                }

                CompactInterval iv;
                iv.start = start_pos;
                iv.end = end_pos;
                iv.exon_number = ex_num;
                iv.phase = phase;
                iv.feature_type = is_exon ? static_cast<uint8_t>(FeatureType::EXON)
                                          : static_cast<uint8_t>(FeatureType::CDS);
                if (is_exon) tt.exons.push_back(iv);
                else tt.cds.push_back(iv);

                if (is_cds && extract_gff3_attr(attrs, "partial") == "true") {
                    tt.flags.cds_partial = true;
                    gtf_uses_partial_ = true;
                }
                parse_bio_exceptions_gff3(attrs, tt.flags);
            };

            if (!parents_sv.empty()) {
                size_t p = 0;
                while (p < parents_sv.size()) {
                    size_t c = parents_sv.find(',', p);
                    std::string_view tok = (c == std::string_view::npos)
                        ? parents_sv.substr(p) : parents_sv.substr(p, c - p);
                    handle_parent(tok);
                    if (c == std::string_view::npos) break;
                    p = c + 1;
                }
            } else if (!direct_tid.empty()) {
                handle_parent({});
            }
        }

        if (lines_processed_ % 200000 == 0) {
            std::cerr << "Processed " << lines_processed_ << " lines...\r" << std::flush;
        }
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    std::cerr << "\nCompleted parsing GTF file in " << duration.count() << "ms" << std::endl;
    std::cerr << "Total lines processed: " << lines_processed_ << std::endl;

    // Materialize compact CSR pools, keeping only transcripts with intervals.
    size_t total_exons = 0, total_cds = 0, n_valid = 0;
    for (const auto& tt : temp_txs) {
        if (!tt.exons.empty() || !tt.cds.empty()) {
            total_exons += tt.exons.size();
            total_cds += tt.cds.size();
            ++n_valid;
        }
    }
    transcripts_.reserve(n_valid);
    exon_pool_.reserve(total_exons);
    cds_pool_.reserve(total_cds);
    transcript_to_idx_.reserve(n_valid);

    for (auto& tt : temp_txs) {
        if (tt.exons.empty() && tt.cds.empty()) continue;
        std::sort(tt.exons.begin(), tt.exons.end());
        std::sort(tt.cds.begin(), tt.cds.end());

        TranscriptRecord rec;
        rec.transcript_id = std::move(tt.transcript_id);
        rec.protein_id = std::move(tt.protein_id);
        rec.gene_id = std::move(tt.gene_id);
        rec.gene_name = std::move(tt.gene_name);
        rec.chrom_id = tt.chrom_id;
        rec.strand = tt.strand;
        rec.flags = tt.flags;

        rec.exon_offset = static_cast<uint32_t>(exon_pool_.size());
        rec.exon_count = static_cast<uint32_t>(tt.exons.size());
        exon_pool_.insert(exon_pool_.end(), tt.exons.begin(), tt.exons.end());

        rec.cds_offset = static_cast<uint32_t>(cds_pool_.size());
        rec.cds_count = static_cast<uint32_t>(tt.cds.size());
        uint64_t cds_sum = 0;
        for (const auto& c : tt.cds) cds_sum += (c.end - c.start + 1);
        rec.cds_total_nt = static_cast<uint32_t>(cds_sum);
        cds_pool_.insert(cds_pool_.end(), tt.cds.begin(), tt.cds.end());

        uint32_t idx = static_cast<uint32_t>(transcripts_.size());
        transcript_to_idx_.emplace(rec.transcript_id, idx);

        if (!rec.protein_id.empty()) {
            auto pit = protein_to_tx_idx_.find(rec.protein_id);
            if (pit == protein_to_tx_idx_.end()) {
                protein_to_tx_idx_.emplace(rec.protein_id, idx);
            } else {
                // Order-independent primary placement selection (Bio #5):
                // prefer an unsuffixed primary transcript over a secondary
                // placement (_1, _2, _PAR_Y) regardless of GTF line order.
                const std::string& cur_tid = transcripts_[pit->second].transcript_id;
                if (is_secondary_placement(cur_tid) && !is_secondary_placement(rec.transcript_id)) {
                    pit->second = idx;
                }
            }
        }
        transcripts_.push_back(std::move(rec));
    }

    std::cerr << "Proteins indexed: " << protein_to_tx_idx_.size() << std::endl;
    std::cerr << "Estimated memory usage: " << estimate_memory_usage() / (1024 * 1024) << " MB" << std::endl;

    return ErrorCode::SUCCESS;
}

using utils::strip_version;

const TranscriptRecord* GTFParser::get_transcript_by_protein(const std::string& protein_id) const {
    auto it = protein_to_tx_idx_.find(strip_version(protein_id));
    return (it != protein_to_tx_idx_.end()) ? &transcripts_[it->second] : nullptr;
}

const TranscriptRecord* GTFParser::get_transcript_by_id(const std::string& transcript_id) const {
    auto it = transcript_to_idx_.find(strip_version(transcript_id));
    return (it != transcript_to_idx_.end()) ? &transcripts_[it->second] : nullptr;
}

std::vector<std::string> GTFParser::sample_ids(size_t n) const {
    std::vector<std::string> out;
    out.reserve(n * 2);
    for (const auto& kv : protein_to_tx_idx_) {
        if (out.size() >= n) break;
        out.push_back(kv.first);
    }
    size_t m = out.size() + n;
    for (const auto& kv : transcript_to_idx_) {
        if (out.size() >= m) break;
        out.push_back(kv.first);
    }
    return out;
}

TriBool GTFParser::is_mane_select(const TranscriptFlags& f) const {
    if (!gtf_has_tags_) return TriBool::NA;
    if (tag_vocab_stored_ && !gtf_has_mane_tag_) return TriBool::NA;
    return f.is_mane_select ? TriBool::TRUE_ : TriBool::FALSE_;
}

TriBool GTFParser::is_ensembl_canonical(const TranscriptFlags& f) const {
    if (!gtf_has_tags_) return TriBool::NA;
    if (tag_vocab_stored_ && !gtf_has_canonical_tag_) return TriBool::NA;
    return f.is_ensembl_canonical ? TriBool::TRUE_ : TriBool::FALSE_;
}

CdsEnds GTFParser::cds_ends(const TranscriptFlags& f) const {
    CdsEnds out;
    const bool partial_known = gtf_uses_partial_ && gtf_has_codon_lines_;
    auto end = [&](bool nf, bool has_codon) {
        if (gtf_uses_nf_tags_ && nf) return TriBool::TRUE_;
        if (partial_known && f.cds_partial) return has_codon ? TriBool::FALSE_ : TriBool::TRUE_;
        if (gtf_uses_partial_ && f.cds_partial) return TriBool::NA;
        if (gtf_uses_nf_tags_ || gtf_uses_partial_) return TriBool::FALSE_;
        return TriBool::NA;
    };
    out.start_missing = end(f.cds_start_nf, f.has_start_codon);
    out.end_missing = end(f.cds_end_nf, f.has_stop_codon);
    out.internal = partial_known && f.cds_partial && f.has_start_codon && f.has_stop_codon
                   && !(gtf_uses_nf_tags_ && (f.cds_start_nf || f.cds_end_nf));
    return out;
}

TriBool GTFParser::is_mane_select(const std::string& transcript_id) const {
    const TranscriptRecord* tx = get_transcript_by_id(transcript_id);
    if (!tx) {
        if (!gtf_has_tags_ || (tag_vocab_stored_ && !gtf_has_mane_tag_)) return TriBool::NA;
        return TriBool::FALSE_;
    }
    return is_mane_select(tx->flags);
}

TriBool GTFParser::is_ensembl_canonical(const std::string& transcript_id) const {
    const TranscriptRecord* tx = get_transcript_by_id(transcript_id);
    if (!tx) {
        if (!gtf_has_tags_ || (tag_vocab_stored_ && !gtf_has_canonical_tag_)) return TriBool::NA;
        return TriBool::FALSE_;
    }
    return is_ensembl_canonical(tx->flags);
}

TriBool GTFParser::cds_start_nf(const std::string& transcript_id) const {
    if (!gtf_has_tags_ || !nf_tags_stored_) return TriBool::NA;
    const TranscriptRecord* tx = get_transcript_by_id(transcript_id);
    return (tx && tx->flags.cds_start_nf) ? TriBool::TRUE_ : TriBool::FALSE_;
}

TriBool GTFParser::cds_end_nf(const std::string& transcript_id) const {
    if (!gtf_has_tags_ || !nf_tags_stored_) return TriBool::NA;
    const TranscriptRecord* tx = get_transcript_by_id(transcript_id);
    return (tx && tx->flags.cds_end_nf) ? TriBool::TRUE_ : TriBool::FALSE_;
}

CdsEnds GTFParser::cds_ends(const std::string& transcript_id) const {
    static const TranscriptFlags none;
    const TranscriptRecord* tx = get_transcript_by_id(transcript_id);
    return cds_ends(tx ? tx->flags : none);
}

size_t GTFParser::estimate_memory_usage() const {
    size_t total = exon_pool_.size() * sizeof(CompactInterval)
                 + cds_pool_.size() * sizeof(CompactInterval)
                 + transcripts_.size() * sizeof(TranscriptRecord);
    for (const auto& c : chroms_) total += c.size();
    for (const auto& t : transcripts_) {
        total += t.transcript_id.size() + t.protein_id.size()
               + t.gene_id.size() + t.gene_name.size();
    }
    return total;
}

ErrorCode GTFParser::save_index(const std::string& filename) const {
    std::vector<char> io_buf(kIoBufSize);
    std::ofstream file;
    file.rdbuf()->pubsetbuf(io_buf.data(), static_cast<std::streamsize>(io_buf.size()));
    file.open(filename, std::ios::binary);
    if (!file.is_open()) return ErrorCode::FILE_NOT_FOUND;

    uint32_t magic = INDEX_FORMAT_MAGIC;
    uint32_t version = INDEX_FORMAT_VERSION; // v6
    file.write(reinterpret_cast<const char*>(&magic), sizeof(magic));
    file.write(reinterpret_cast<const char*>(&version), sizeof(version));

    uint8_t has_tags = 0;
    if (gtf_has_tags_) {
        has_tags = 0x01u | 0x80u
                 | (gtf_has_mane_tag_      ? 0x02u : 0u)
                 | (gtf_has_canonical_tag_ ? 0x04u : 0u);
    }
    file.write(reinterpret_cast<const char*>(&has_tags), sizeof(has_tags));

    uint8_t incomplete_vocab = (gtf_uses_nf_tags_    ? 0x01u : 0u)
                             | (gtf_uses_partial_    ? 0x02u : 0u)
                             | (gtf_has_codon_lines_ ? 0x04u : 0u);
    file.write(reinterpret_cast<const char*>(&incomplete_vocab), sizeof(incomplete_vocab));

    auto write_str = [&](const std::string& s) {
        uint16_t len = static_cast<uint16_t>(s.size());
        file.write(reinterpret_cast<const char*>(&len), sizeof(len));
        if (len) file.write(s.data(), len);
    };

    // Section 1: chromosome string table
    uint32_t num_chroms = static_cast<uint32_t>(chroms_.size());
    file.write(reinterpret_cast<const char*>(&num_chroms), sizeof(num_chroms));
    for (const auto& c : chroms_) write_str(c);

    // Section 2: deduplicated transcripts (one entry per transcript)
    uint32_t num_tx = static_cast<uint32_t>(transcripts_.size());
    file.write(reinterpret_cast<const char*>(&num_tx), sizeof(num_tx));
    for (const auto& tx : transcripts_) {
        write_str(tx.transcript_id);
        write_str(tx.protein_id);
        write_str(tx.gene_id);
        write_str(tx.gene_name);
        file.write(reinterpret_cast<const char*>(&tx.chrom_id), sizeof(tx.chrom_id));
        file.write(&tx.strand, 1);

        const auto& tf = tx.flags;
        uint8_t f1 = (tf.is_mane_select  ? 1u : 0u)
                   | (tf.cds_start_nf    ? 2u : 0u)
                   | (tf.cds_end_nf      ? 4u : 0u)
                   | (tf.cds_partial     ? 8u : 0u)
                   | (tf.has_start_codon ? 16u : 0u)
                   | (tf.has_stop_codon  ? 32u : 0u);
        uint8_t f2 = (tf.is_ensembl_canonical   ? 1u : 0u)
                   | (tf.has_selenocysteine     ? 2u : 0u)
                   | (tf.has_ribosomal_slippage ? 4u : 0u)
                   | (tf.has_rna_editing        ? 8u : 0u)
                   | (tf.has_transl_except      ? 16u : 0u);
        file.write(reinterpret_cast<const char*>(&f1), 1);
        file.write(reinterpret_cast<const char*>(&f2), 1);

        file.write(reinterpret_cast<const char*>(&tx.cds_total_nt), sizeof(tx.cds_total_nt));
        file.write(reinterpret_cast<const char*>(&tx.exon_count), sizeof(tx.exon_count));
        file.write(reinterpret_cast<const char*>(&tx.cds_count), sizeof(tx.cds_count));
    }

    // Section 3: protein_id -> primary transcript index
    uint32_t num_prot = static_cast<uint32_t>(protein_to_tx_idx_.size());
    file.write(reinterpret_cast<const char*>(&num_prot), sizeof(num_prot));
    for (const auto& [pid, idx] : protein_to_tx_idx_) {
        write_str(pid);
        file.write(reinterpret_cast<const char*>(&idx), sizeof(idx));
    }

    // Section 4 & 5: flat POD exon and CDS pools (bulk write)
    uint32_t num_exons = static_cast<uint32_t>(exon_pool_.size());
    file.write(reinterpret_cast<const char*>(&num_exons), sizeof(num_exons));
    if (num_exons) {
        file.write(reinterpret_cast<const char*>(exon_pool_.data()),
                   static_cast<std::streamsize>(num_exons) * static_cast<std::streamsize>(sizeof(CompactInterval)));
    }

    uint32_t num_cds = static_cast<uint32_t>(cds_pool_.size());
    file.write(reinterpret_cast<const char*>(&num_cds), sizeof(num_cds));
    if (num_cds) {
        file.write(reinterpret_cast<const char*>(cds_pool_.data()),
                   static_cast<std::streamsize>(num_cds) * static_cast<std::streamsize>(sizeof(CompactInterval)));
    }

    file.close();
    if (file.fail()) return ErrorCode::WRITE_ERROR;
    return ErrorCode::SUCCESS;
}

ErrorCode GTFParser::load_index(const std::string& filename) {
    std::vector<char> io_buf(kIoBufSize);
    std::ifstream file;
    file.rdbuf()->pubsetbuf(io_buf.data(), static_cast<std::streamsize>(io_buf.size()));
    file.open(filename, std::ios::binary);
    if (!file.is_open()) return ErrorCode::FILE_NOT_FOUND;

    clear();

    uint32_t magic = 0, version = 0;
    file.read(reinterpret_cast<char*>(&magic), sizeof(magic));
    file.read(reinterpret_cast<char*>(&version), sizeof(version));
    if (magic != INDEX_FORMAT_MAGIC || version < INDEX_FORMAT_MIN_READABLE
            || version > INDEX_FORMAT_VERSION) {
        std::cerr << "Error: index file '" << filename
                  << "' is not in the expected format (magic=" << std::hex << magic
                  << " version=" << std::dec << version
                  << ", expected version " << INDEX_FORMAT_MIN_READABLE
                  << "-" << INDEX_FORMAT_VERSION
                  << "). Rebuild with --build-index." << std::endl;
        return ErrorCode::INDEX_VERSION_MISMATCH;
    }
    loaded_index_version_ = version;

    uint8_t has_tags = 0;
    file.read(reinterpret_cast<char*>(&has_tags), sizeof(has_tags));
    gtf_has_tags_ = (has_tags != 0);
    tag_vocab_stored_ = (has_tags & 0x80u) != 0;
    gtf_has_mane_tag_ = (has_tags & 0x02u) != 0;
    gtf_has_canonical_tag_ = (has_tags & 0x04u) != 0;
    nf_tags_stored_ = (version >= 4);
    gtf_uses_nf_tags_ = gtf_uses_partial_ = gtf_has_codon_lines_ = false;
    if (version >= 5) {
        uint8_t incomplete_vocab = 0;
        file.read(reinterpret_cast<char*>(&incomplete_vocab), sizeof(incomplete_vocab));
        gtf_uses_nf_tags_    = (incomplete_vocab & 0x01u) != 0;
        gtf_uses_partial_    = (incomplete_vocab & 0x02u) != 0;
        gtf_has_codon_lines_ = (incomplete_vocab & 0x04u) != 0;
    }

    auto read_str = [&]() {
        uint16_t len = 0;
        file.read(reinterpret_cast<char*>(&len), sizeof(len));
        std::string s(len, '\0');
        if (len) file.read(&s[0], len);
        return s;
    };

    if (version == 6) {
        uint32_t num_chroms = 0;
        file.read(reinterpret_cast<char*>(&num_chroms), sizeof(num_chroms));
        chroms_.reserve(num_chroms);
        chrom_to_id_.reserve(num_chroms);
        for (uint32_t i = 0; i < num_chroms; ++i) {
            std::string c = read_str();
            chrom_to_id_[c] = i;
            chroms_.push_back(std::move(c));
        }

        uint32_t num_tx = 0;
        file.read(reinterpret_cast<char*>(&num_tx), sizeof(num_tx));
        transcripts_.resize(num_tx);
        transcript_to_idx_.reserve(num_tx);
        uint32_t exon_off = 0, cds_off = 0;
        for (uint32_t i = 0; i < num_tx; ++i) {
            TranscriptRecord& tx = transcripts_[i];
            tx.transcript_id = read_str();
            tx.protein_id = read_str();
            tx.gene_id = read_str();
            tx.gene_name = read_str();
            file.read(reinterpret_cast<char*>(&tx.chrom_id), sizeof(tx.chrom_id));
            file.read(&tx.strand, 1);
            uint8_t f1 = 0, f2 = 0;
            file.read(reinterpret_cast<char*>(&f1), 1);
            file.read(reinterpret_cast<char*>(&f2), 1);
            tx.flags.is_mane_select         = (f1 & 1u) != 0;
            tx.flags.cds_start_nf           = (f1 & 2u) != 0;
            tx.flags.cds_end_nf             = (f1 & 4u) != 0;
            tx.flags.cds_partial            = (f1 & 8u) != 0;
            tx.flags.has_start_codon        = (f1 & 16u) != 0;
            tx.flags.has_stop_codon         = (f1 & 32u) != 0;
            tx.flags.is_ensembl_canonical   = (f2 & 1u) != 0;
            tx.flags.has_selenocysteine     = (f2 & 2u) != 0;
            tx.flags.has_ribosomal_slippage = (f2 & 4u) != 0;
            tx.flags.has_rna_editing        = (f2 & 8u) != 0;
            tx.flags.has_transl_except      = (f2 & 16u) != 0;

            file.read(reinterpret_cast<char*>(&tx.cds_total_nt), sizeof(tx.cds_total_nt));
            file.read(reinterpret_cast<char*>(&tx.exon_count), sizeof(tx.exon_count));
            file.read(reinterpret_cast<char*>(&tx.cds_count), sizeof(tx.cds_count));
            tx.exon_offset = exon_off;
            tx.cds_offset = cds_off;
            exon_off += tx.exon_count;
            cds_off += tx.cds_count;

            transcript_to_idx_.emplace(tx.transcript_id, i);
        }

        uint32_t num_prot = 0;
        file.read(reinterpret_cast<char*>(&num_prot), sizeof(num_prot));
        protein_to_tx_idx_.reserve(num_prot);
        for (uint32_t i = 0; i < num_prot; ++i) {
            std::string pid = read_str();
            uint32_t idx = 0;
            file.read(reinterpret_cast<char*>(&idx), sizeof(idx));
            if (idx < num_tx) protein_to_tx_idx_.emplace(std::move(pid), idx);
        }

        uint32_t num_exons = 0;
        file.read(reinterpret_cast<char*>(&num_exons), sizeof(num_exons));
        exon_pool_.resize(num_exons);
        if (num_exons) {
            file.read(reinterpret_cast<char*>(exon_pool_.data()),
                      static_cast<std::streamsize>(num_exons) * static_cast<std::streamsize>(sizeof(CompactInterval)));
        }

        uint32_t num_cds = 0;
        file.read(reinterpret_cast<char*>(&num_cds), sizeof(num_cds));
        cds_pool_.resize(num_cds);
        if (num_cds) {
            file.read(reinterpret_cast<char*>(cds_pool_.data()),
                      static_cast<std::streamsize>(num_cds) * static_cast<std::streamsize>(sizeof(CompactInterval)));
        }

        return file.fail() ? ErrorCode::INVALID_FORMAT : ErrorCode::SUCCESS;
    }

    // Backward-compatible loader for v3 / v4 / v5 indices into the same
    // compact in-memory CSR layout.
    std::unordered_map<std::string, std::string> legacy_prot_to_tx;
    uint32_t num_proteins = 0;
    file.read(reinterpret_cast<char*>(&num_proteins), sizeof(num_proteins));
    legacy_prot_to_tx.reserve(num_proteins);
    for (uint32_t i = 0; i < num_proteins; ++i) {
        std::string protein_id = read_str();
        std::string transcript_id = read_str();
        (void)read_str(); // gene_name
        (void)read_str(); // gene_id
        uint32_t cds_total = 0;
        file.read(reinterpret_cast<char*>(&cds_total), sizeof(cds_total));
        legacy_prot_to_tx.emplace(std::move(protein_id), std::move(transcript_id));

        uint32_t num_intervals = 0;
        file.read(reinterpret_cast<char*>(&num_intervals), sizeof(num_intervals));
        for (uint32_t j = 0; j < num_intervals; ++j) {
            uint16_t chr_len = 0;
            file.read(reinterpret_cast<char*>(&chr_len), sizeof(chr_len));
            file.ignore(static_cast<std::streamsize>(chr_len) + 18);
        }
    }

    uint32_t num_transcripts = 0;
    file.read(reinterpret_cast<char*>(&num_transcripts), sizeof(num_transcripts));
    transcripts_.reserve(num_transcripts);
    transcript_to_idx_.reserve(num_transcripts);
    std::vector<CompactInterval> tx_exons, tx_cds;
    for (uint32_t i = 0; i < num_transcripts; ++i) {
        TranscriptRecord tx;
        tx.transcript_id = read_str();
        tx.protein_id = read_str();
        tx.gene_name = read_str();
        tx.gene_id = read_str();

        uint8_t mane = 0, canon = 0;
        file.read(reinterpret_cast<char*>(&mane), sizeof(mane));
        file.read(reinterpret_cast<char*>(&canon), sizeof(canon));
        tx.flags.is_mane_select = (mane & 1u) != 0;
        tx.flags.cds_start_nf   = (mane & 2u) != 0;
        tx.flags.cds_end_nf     = (mane & 4u) != 0;
        if (version >= 5) {
            tx.flags.cds_partial     = (mane & 8u) != 0;
            tx.flags.has_start_codon = (mane & 16u) != 0;
            tx.flags.has_stop_codon  = (mane & 32u) != 0;
        } else if (version == 4 && (tx.flags.cds_start_nf || tx.flags.cds_end_nf)) {
            gtf_uses_nf_tags_ = true;
        }
        tx.flags.is_ensembl_canonical = (canon != 0);

        uint32_t num_intervals = 0;
        file.read(reinterpret_cast<char*>(&num_intervals), sizeof(num_intervals));
        tx_exons.clear();
        tx_cds.clear();
        bool got_meta = false;
        for (uint32_t j = 0; j < num_intervals; ++j) {
            std::string chr = read_str();
            uint32_t s = 0, e = 0, ex_num = 0;
            char strand = '+';
            uint8_t phase = 0;
            FeatureType ft = FeatureType::EXON;
            file.read(reinterpret_cast<char*>(&s), sizeof(s));
            file.read(reinterpret_cast<char*>(&e), sizeof(e));
            file.read(&strand, 1);
            file.read(reinterpret_cast<char*>(&phase), 1);
            file.read(reinterpret_cast<char*>(&ft), sizeof(ft));
            file.read(reinterpret_cast<char*>(&ex_num), sizeof(ex_num));
            if (!got_meta) {
                tx.chrom_id = intern_chrom(chr);
                tx.strand = strand;
                got_meta = true;
            }
            CompactInterval iv;
            iv.start = s; iv.end = e; iv.exon_number = ex_num; iv.phase = phase;
            iv.feature_type = static_cast<uint8_t>(ft);
            if (ft == FeatureType::EXON) tx_exons.push_back(iv);
            else if (ft == FeatureType::CDS) tx_cds.push_back(iv);
        }
        std::sort(tx_exons.begin(), tx_exons.end());
        std::sort(tx_cds.begin(), tx_cds.end());
        tx.exon_offset = static_cast<uint32_t>(exon_pool_.size());
        tx.exon_count = static_cast<uint32_t>(tx_exons.size());
        exon_pool_.insert(exon_pool_.end(), tx_exons.begin(), tx_exons.end());
        tx.cds_offset = static_cast<uint32_t>(cds_pool_.size());
        tx.cds_count = static_cast<uint32_t>(tx_cds.size());
        uint64_t cds_sum = 0;
        for (const auto& c : tx_cds) cds_sum += (c.end - c.start + 1);
        tx.cds_total_nt = static_cast<uint32_t>(cds_sum);
        cds_pool_.insert(cds_pool_.end(), tx_cds.begin(), tx_cds.end());

        uint32_t idx = static_cast<uint32_t>(transcripts_.size());
        transcript_to_idx_.emplace(tx.transcript_id, idx);
        transcripts_.push_back(std::move(tx));
    }

    protein_to_tx_idx_.reserve(legacy_prot_to_tx.size());
    for (const auto& [pid, tid] : legacy_prot_to_tx) {
        auto it = transcript_to_idx_.find(tid);
        if (it != transcript_to_idx_.end()) {
            protein_to_tx_idx_.emplace(pid, it->second);
        }
    }

    return file.fail() ? ErrorCode::INVALID_FORMAT : ErrorCode::SUCCESS;
}

std::string feature_type_to_string(FeatureType type) {
    switch (type) {
        case FeatureType::EXON: return "exon";
        case FeatureType::CDS: return "CDS";
        case FeatureType::INTRON: return "intron";
        case FeatureType::START_CODON: return "start_codon";
        case FeatureType::STOP_CODON: return "stop_codon";
        default: return "unknown";
    }
}

FeatureType string_to_feature_type(const std::string& str) {
    if (str == "exon") return FeatureType::EXON;
    if (str == "CDS" || str == "cds") return FeatureType::CDS;
    if (str == "intron") return FeatureType::INTRON;
    if (str == "start_codon") return FeatureType::START_CODON;
    if (str == "stop_codon") return FeatureType::STOP_CODON;
    if (str == "all") return FeatureType::ALL;
    return FeatureType::EXON;
}

FeatureType parse_feature_types(const std::string& types_str) {
    if (types_str == "all") return FeatureType::ALL;
    FeatureType result = static_cast<FeatureType>(0);
    std::istringstream iss(types_str);
    std::string type;
    while (std::getline(iss, type, ',')) {
        type.erase(0, type.find_first_not_of(" \t"));
        type.erase(type.find_last_not_of(" \t") + 1);
        if (type == "exon") result = result | FeatureType::EXON;
        else if (type == "cds" || type == "CDS") result = result | FeatureType::CDS;
        else if (type == "intron") result = result | FeatureType::INTRON;
        else if (type == "start_codon") result = result | FeatureType::START_CODON;
        else if (type == "stop_codon") result = result | FeatureType::STOP_CODON;
    }
    if (static_cast<int>(result) == 0) result = FeatureType::CDS;
    return result;
}

std::string get_feature_type_name(FeatureType type) {
    return feature_type_to_string(type);
}

std::string plot_feature_to_string(PlotFeatureType t) {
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

std::string overlap_kind_to_string(DomainOverlapKind k) {
    switch (k) {
        case DomainOverlapKind::NO:                         return "no";
        case DomainOverlapKind::CODING_OVERLAP:             return "coding_overlap";
        case DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN: return "inside_domain_genomic_span";
    }
    return "no";
}

std::string plot_group_for(PlotFeatureType t, DomainOverlapKind k) {
    switch (t) {
        case PlotFeatureType::FIVE_PRIME_UTR:  return "five_prime_UTR";
        case PlotFeatureType::THREE_PRIME_UTR: return "three_prime_UTR";
        case PlotFeatureType::FRAMESHIFT_GAP:  return "frameshift_gap";
        case PlotFeatureType::EXON:            return "exon";
        case PlotFeatureType::CDS:
            return (k == DomainOverlapKind::CODING_OVERLAP) ? "CDS_domain" : "CDS_no_domain";
        case PlotFeatureType::INTRON:
            return (k == DomainOverlapKind::INSIDE_DOMAIN_GENOMIC_SPAN)
                ? "intron_domain_span" : "intron";
    }
    return "unknown";
}
