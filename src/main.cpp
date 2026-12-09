#include "common.hpp"
#include "gtf_parser.hpp"
#include "domain_mapper.hpp"
#include "output_writer.hpp"
#include "utils.hpp"
#include "version.hpp"
#include <iostream>
#include <map>
#include <set>
#include <unordered_set>
#include <getopt.h>

#ifdef USE_OPENMP
#include <omp.h>
#endif

enum class Subcommand { NONE, INDEX, MAP };

struct Config {
    Subcommand subcommand = Subcommand::NONE;
    std::string gtf_file;
    std::string index_file;
    std::string bed_file;
    std::string out_dir;
    OutputKind output_kind = OutputKind::ALL;
    bool build_index = false;
    bool use_index = false;
    bool also_bed12 = false;  // map mode: --bed12, domain_blocks.bed with any --output
    bool verbose = false;
    int threads = 1;
    // 0 = process all queries at once (current default; lowest overhead,
    // highest peak RAM). > 0 = stream results to disk in chunks of N queries.
    size_t batch_size = 0;
};

void print_usage(const char* program_name) {
    std::cout
<< "fastCDS - map protein domain coordinates to genomic / transcript\n"
<< "structure using a GTF annotation.\n"
<< "\n"
<< "USAGE\n"
<< "  " << program_name << " index --gtf FILE --out FILE\n"
<< "  " << program_name << " map (--index FILE | --gtf FILE) --bed FILE --out-dir DIR\n"
<< "                          [--output KIND] [--bed12]\n"
<< "  " << program_name << " fetch ...   (download a pre-built index from Zenodo)\n"
<< "  " << program_name << " plot  ...   (render isoform_structure.tsv)\n"
<< "  " << program_name << " validate ... (check a map run against the genome + protein/mRNA FASTA)\n"
<< "\n"
<< "COMMANDS\n"
<< "  index   Build a binary index from a GTF (one-time per annotation).\n"
<< "  map     Map protein/domain queries against an index (or GTF).\n"
<< "  fetch   Download a pre-built index from Zenodo (sha256-checked); for\n"
<< "          any other GTF, use index. Run `" << program_name << " fetch --help`.\n"
<< "  plot    Render a static (PDF/PNG) or interactive (HTML) figure from\n"
<< "          isoform_structure.tsv. Run `" << program_name << " plot --help`.\n"
<< "  validate  Check a `map` run against the genome: compare the translated\n"
<< "          bases with the source proteins (--proteins) and/or align the\n"
<< "          real mRNAs to correct the coordinates (--transcripts). Run\n"
<< "          `" << program_name << " validate --help`.\n"
<< "\n"
<< "OPTIONS\n"
<< "  index:\n"
<< "    --gtf FILE       GTF annotation to index.\n"
<< "    --out FILE       Output index path (alias: --index).\n"
<< "\n"
<< "  map inputs (required):\n"
<< "    --bed FILE       Query file (TSV/BED-like). See BED INPUT FORMAT.\n"
<< "                     Rows can be:\n"
<< "                       id  aa_start  aa_end  [domain_id]\n"
<< "                     or, for whole-transcript structure with no domain:\n"
<< "                       id\n"
<< "                     `id` can be an ENSP (protein) or ENST (transcript).\n"
<< "    --out-dir DIR    Output directory (created if missing).\n"
<< "    --gtf FILE       GTF annotation, parsed on the fly.\n"
<< "    --index FILE     Pre-built binary index (faster, recommended).\n"
<< "                     Use --gtf or --index, not both.\n"
<< "\n"
<< "  Output selection:\n"
<< "    --output KIND    One of {coding, introns, span, isoform, all}.\n"
<< "                     Default: all. See OUTPUT MODES below.\n"
<< "    --bed12          Also write domain_blocks.bed (one BED12 row per domain)\n"
<< "                     with any --output; --output all always writes it.\n"
<< "\n"
<< "  Other:\n"
<< "    --threads NUM    Process queries in parallel via OpenMP. Default: 1.\n"
<< "    --batch-size N   Stream results to disk in chunks of N queries instead\n"
<< "                     of holding the full result set in RAM. Bounds peak\n"
<< "                     memory at roughly O(N * per-query result size).\n"
<< "                     0 (default) = process all queries at once.\n"
<< "    --verbose        Log progress to stderr.\n"
<< "    --version        Print version and exit.\n"
<< "    --help           This message.\n"
<< "\n"
<< "OUTPUT MODES\n"
<< "  Every mode emits all features of the requested type (e.g. every CDS or\n"
<< "  every intron of the transcript) and adds an overlap classification column\n"
<< "  that says which features intersect the domain. The companion BED is the\n"
<< "  subset that actually overlaps with the domain.\n"
<< "\n"
<< "  --output coding\n"
<< "    All CDS rows of the transcript, with domain overlap classification.\n"
<< "    Files written:\n"
<< "      domain_cds_segments.tsv   every CDS of the transcript + overlaps_domain\n"
<< "      domain_cds_segments.bed   subset: CDS rows with coding_overlap only\n"
<< "    A CDS exon that the domain only partially covers is split into multiple\n"
<< "    rows that share the same feature_id and differ by feature_part (1..K).\n"
<< "\n"
<< "  --output introns\n"
<< "    All introns of the transcript, with domain overlap classification.\n"
<< "    Files written:\n"
<< "      domain_introns.tsv        every intron of the transcript + overlaps_domain\n"
<< "      domain_introns.bed        subset: introns inside the domain genomic span\n"
<< "    An intron lying between two domain-coding CDS rows is labeled\n"
<< "    inside_domain_genomic_span (it does not encode the domain but is inside\n"
<< "    its envelope).\n"
<< "\n"
<< "  --output span\n"
<< "    Genomic envelope of the domain: first to last domain-coding base,\n"
<< "    introns included.\n"
<< "    Files written:\n"
<< "      domain_span_with_introns.bed   one BED row per domain (chrom, min..max)\n"
<< "      domain_span_with_introns.tsv   the same rows, 1-based, with the query's\n"
<< "                                     ids and aa range (span metrics: summary)\n"
<< "\n"
<< "  --output isoform\n"
<< "    Full transcript structure: 5'UTR / CDS / 3'UTR / intron, in one tidy table.\n"
<< "    Files written:\n"
<< "      isoform_structure.tsv   one row per structural segment of the transcript\n"
<< "      isoform_structure.bed   the transcript of each query as one BED12 row:\n"
<< "                              exons as blocks, CDS as the thick part\n"
<< "    Plot-ready. CDS rows that the domain partially covers are split, sharing\n"
<< "    the same feature_id with different feature_part.\n"
<< "\n"
<< "  --bed12 (a flag, combined with any --output)\n"
<< "    One BED12 row per domain, ready to drop into IGV / UCSC.\n"
<< "    Files written:\n"
<< "      domain_blocks.bed   chromStart..chromEnd is the genomic envelope\n"
<< "                            of the domain (introns included). Blocks are the\n"
<< "                            CDS slices that code the domain. thickStart and\n"
<< "                            thickEnd equal chromStart/chromEnd so the entire\n"
<< "                            feature is drawn thick. itemRgb defaults to red.\n"
<< "\n"
<< "  --output all\n"
<< "    Writes coding + introns + span + isoform + domain_blocks.bed.\n"
<< "    domain_cds_segments.tsv and domain_introns.tsv then repeat the CDS and\n"
<< "    intron rows of isoform_structure.tsv (same rows, same order); for large\n"
<< "    runs, --output isoform (or coding) writes them once.\n"
<< "\n"
<< "  Every mode also writes:\n"
<< "    domain_mapping_summary.tsv   one row per input query (success or partial)\n"
<< "    unmapped_domains.tsv         only present when at least one row failed\n"
<< "    run_metadata.json            the run: version, --output, annotation\n"
<< "\n"
<< "  No-domain mode: when a BED row provides only protein_id (or aa_start =\n"
<< "  aa_end = 0, both), the row is processed as 'just give me the structure of\n"
<< "  this transcript'. All overlap-related columns are NA, plot_group becomes\n"
<< "  the feature_type (e.g. CDS, intron), and the *.bed subset files are empty\n"
<< "  for those rows (there is no domain to subset to). Any other range must be\n"
<< "  two whole numbers 1 <= aa_start <= aa_end <= 1431655765; a row with one\n"
<< "  coordinate, a single 0, aa_start > aa_end, a negative or a non-number is\n"
<< "  refused as invalid_aa_range (in unmapped_domains.tsv; the batch goes on).\n"
<< "  Fields are split on tabs when the row has one (a field such as the\n"
<< "  domain_id may then contain spaces), else on whitespace.\n"
<< "\n"
<< "COORDINATE CONVENTIONS\n"
<< "  *.bed files : 0-based half-open (BED standard)\n"
<< "  *.tsv files : 1-based inclusive for genomic, CDS-nt, and aa coordinates\n"
<< "  Values reported as NA mean 'does not apply to this row'.\n"
<< "\n"
<< "SCHEMA: domain_mapping_summary.tsv\n"
<< "  One row per input query, refused ones included. Columns in reading order:\n"
<< "  the query and what it resolved to; the requested range and how much of it\n"
<< "  map projected onto the annotated CDS (from the GTF only, not whether the\n"
<< "  coordinates are biologically right: see validate); where; the annotated\n"
<< "  CDS of the transcript; the domain's exon / intron architecture.\n"
<< "  Query\n"
<< "    input_id              row label: column 4 of the BED, else\n"
<< "                          protein_id:aa_start-aa_end, or the id alone. Not\n"
<< "                          necessarily unique (one label on several queries):\n"
<< "                          a row is input_id + protein_id + aa_start / aa_end\n"
<< "    input_id_type         how the id resolved: protein | transcript | NA\n"
<< "                          (not resolved: protein_not_in_index,\n"
<< "                          invalid_aa_range)\n"
<< "    protein_id            protein, version stripped (as in every output\n"
<< "                          file); NA for a non-coding transcript query\n"
<< "    transcript_id         transcript, version stripped (RefSeq placement\n"
<< "                          suffixes such as _1 kept); NA if not resolved\n"
<< "    gene_id, gene_name    gene id and symbol from the GTF (RefSeq: both the\n"
<< "                          symbol)\n"
<< "    chrom, strand         contig and strand of the transcript\n"
<< "  Requested range and outcome\n"
<< "    aa_start, aa_end      requested residues (1-based, inclusive); NA\n"
<< "                          without a range or when invalid_aa_range\n"
<< "    requested_length_nt   3 x (aa_end - aa_start + 1), the nt asked for\n"
<< "    mapped_length_nt      nt of the range projected onto the annotated CDS\n"
<< "                          (= requested_length_nt when complete; 0 if\n"
<< "                          unmapped). Counted in CDS coordinates: with a\n"
<< "                          programmed frameshift (two CDS pieces sharing a\n"
<< "                          base) the shared base counts twice\n"
<< "    map_completeness      complete | partial | unmapped (refused: no row in\n"
<< "                          the feature tables, listed in unmapped_domains.tsv)\n"
<< "                          | structure_only (no aa range)\n"
<< "    map_incomplete_reason - (complete, structure_only); gtf_incomplete\n"
<< "                          (partial: the range runs past the CDS end or\n"
<< "                          covers the partial residue 1 of a 5'-incomplete\n"
<< "                          CDS); for unmapped, the refusal reason:\n"
<< "                          domain_beyond_protein_length, no_overlap,\n"
<< "                          no_CDS_for_protein, protein_not_in_index,\n"
<< "                          invalid_aa_range\n"
<< "  Coordinates\n"
<< "    mapped_genomic_start, mapped_genomic_end\n"
<< "                          genomic envelope of the projected nt (1-based,\n"
<< "                          introns included)\n"
<< "    n_coding_segments     CDS pieces of the GTF that code them (BED12 blocks)\n"
<< "  Annotated CDS of the transcript\n"
<< "    gtf_protein_length_aa protein length implied by the annotated CDS, in\n"
<< "                          whole codons (the partial first codon of a\n"
<< "                          5'-incomplete CDS counts, a trailing 1-2 nt does\n"
<< "                          not); may differ from the source protein\n"
<< "    cds_start_phase       GTF frame of the first CDS (non-zero on\n"
<< "                          5'-incomplete models; residue 1 is then partial)\n"
<< "    cds_incomplete        no | start | end | both | internal | NA: the end of\n"
<< "                          the CDS the GTF says is missing. GENCODE: the\n"
<< "                          cds_start_NF / cds_end_NF tags; RefSeq: partial\n"
<< "                          \"true\" on the CDS lines and which of the\n"
<< "                          start_codon / stop_codon lines are absent\n"
<< "                          (internal: partial with both codons, the missing\n"
<< "                          part is inside); any GTF: start if the first CDS\n"
<< "                          has frame 1-2. NA if the GTF uses neither\n"
<< "                          vocabulary (or does not say which end is missing)\n"
<< "    cds_length_mismatch   true if the CDS does not end on a codon boundary\n"
<< "                          and its 3' end is not known to be missing\n"
<< "    cds_nt_remainder      leftover nt after the last full codon (0-2)\n"
<< "    is_mane_select, is_ensembl_canonical\n"
<< "                          true | false | NA (the annotation does not use\n"
<< "                          that tag)\n"
<< "  Domain architecture (NA without a range or when unmapped)\n"
<< "    is_single_cds_segment one CDS segment (GTF CDS line) codes the range.\n"
<< "                          A segment is not always an exon: RefSeq writes\n"
<< "                          two CDS lines in one exon line at a programmed\n"
<< "                          frameshift (OAZ1-3 +1, PEG10 -1); an exon split\n"
<< "                          around an indel is two exon lines\n"
<< "    n_introns_spanned     introns (every space between exon lines, any\n"
<< "                          length) inside the genomic envelope. Exon lines\n"
<< "                          touched = n_introns_spanned + 1; fewer than\n"
<< "                          n_coding_segments only at a frameshift as above\n"
<< "    spanned_intron_nt     their summed length\n"
<< "    fraction_domain_in_largest_cds_segment\n"
<< "                          largest share of requested_length_nt coded by\n"
<< "                          one CDS segment, in [0, 1]. Per segment, not per\n"
<< "                          exon: across such a frameshift the largest exon\n"
<< "                          holds more of the range than the largest segment\n"
<< "  Refused queries keep what map resolved before refusing them: ids and\n"
<< "  input_id_type (all but protein_not_in_index), and for\n"
<< "  domain_beyond_protein_length / no_overlap also gene, contig, strand and\n"
<< "  the annotated CDS (gtf_protein_length_aa shows why a range was beyond the\n"
<< "  protein). Coordinates and architecture are NA; mapped_length_nt and\n"
<< "  n_coding_segments are 0.\n"
<< "\n"
<< "SCHEMA: feature TSV files (domain_cds_segments.tsv, domain_introns.tsv,\n"
<< "                          isoform_structure.tsv)\n"
<< "  All three share the same 26 columns and describe the whole transcript\n"
<< "  (not only the domain); they differ only in which feature types they hold:\n"
<< "    domain_cds_segments.tsv  -> CDS rows only\n"
<< "    domain_introns.tsv       -> intron rows only\n"
<< "    isoform_structure.tsv    -> 5'UTR + CDS + 3'UTR + intron rows\n"
<< "  Transcript-level CDS flags (cds_length_mismatch, cds_nt_remainder, ...)\n"
<< "  are in the summary; join on input_id.\n"
<< "\n"
<< "  Query and transcript (same value on every row of a query):\n"
<< "    input_id, protein_id, transcript_id, gene_id, gene_name, chrom, strand\n"
<< "    is_mane_select, is_ensembl_canonical   true | false | NA\n"
<< "  Feature:\n"
<< "    feature_type    five_prime_UTR | CDS | three_prime_UTR | intron\n"
<< "                    intron: any space between two exon lines of the GTF,\n"
<< "                    whatever its length (a few nt can be a transcript/\n"
<< "                    genome indel the annotation models by splitting the\n"
<< "                    exon; validate tells them apart by alignment)\n"
<< "    feature_id      stable across splits, e.g. CDS_3 for all parts of CDS\n"
<< "                    segment 3 (GTF CDS line, translation-order numbering)\n"
<< "    feature_part    1..K within rows sharing the same feature_id (a CDS\n"
<< "                    segment split at the domain borders), in translation\n"
<< "                    order. Always 1 for UTR and intron rows\n"
<< "    gtf_exon_number exon_number of the GTF line; NA for introns.\n"
<< "                    Not a real exon index: the GTF gives a new number to\n"
<< "                    each piece of an exon split by an indel\n"
<< "  Coordinates (of the row, i.e. of the part):\n"
<< "    feature_genomic_start, feature_genomic_end   1-based inclusive\n"
<< "    feature_length_nt                            end - start + 1\n"
<< "    feature_order_genomic     1..N along the chromosome\n"
<< "    feature_order_transcript  1..N in translation direction\n"
<< "                              (= feature_order_genomic on +, reversed on -)\n"
<< "                              N counts the parts, so it is per query\n"
<< "  CDS coordinates (NA for UTR / intron rows):\n"
<< "    cds_nt_start, cds_nt_end       CDS-relative nt offsets (1-based)\n"
<< "    aa_start_encoded, aa_end_encoded\n"
<< "                                   aa range that this row encodes; a codon\n"
<< "                                   split across two rows is in both\n"
<< "  Domain (NA without a range, i.e. structure_only):\n"
<< "    overlaps_domain   one of:\n"
<< "      no                          - the row does not intersect the domain\n"
<< "      coding_overlap              - CDS row that encodes part of the domain;\n"
<< "                                    rows are split at the domain borders,\n"
<< "                                    so the whole row is in the domain\n"
<< "      inside_domain_genomic_span  - intron between two\n"
<< "                                    coding_overlap rows\n"
<< "    fraction_of_domain_in_cds_segment\n"
<< "                      on coding_overlap rows: row length /\n"
<< "                      requested_length_nt (below 1 in total for a partial\n"
<< "                      range); NA on every other row\n"
<< "    fraction_of_cds_segment_in_domain\n"
<< "                      on coding_overlap rows: row length / length of the\n"
<< "                      whole CDS segment (all its feature_part rows), in\n"
<< "                      (0, 1]; 1 = the domain covers the segment. NA on\n"
<< "                      every other row\n"
<< "  Plotting:\n"
<< "    plot_group   color-coding shortcut, from feature_type + overlaps_domain:\n"
<< "      With a domain:\n"
<< "        five_prime_UTR | three_prime_UTR\n"
<< "        CDS_no_domain | CDS_domain\n"
<< "        intron | intron_domain_span\n"
<< "      No-domain mode (just the feature type, no overlap info):\n"
<< "        five_prime_UTR | three_prime_UTR | CDS | intron\n"
<< "\n"
<< "SCHEMA: companion BED files\n"
<< "  domain_cds_segments.bed     CDS rows with overlaps_domain == coding_overlap\n"
<< "  domain_introns.bed          intron rows inside_domain_genomic_span\n"
<< "  domain_span_with_introns.bed   single row per domain: first to last\n"
<< "                              domain-coding base, introns included\n"
<< "  All are 6-column BED: chrom, start_0based, end, name, score=0, strand.\n"
<< "  name = protein_id[_domain_id]_<aa_start>-<aa_end> (or '_no_domain' suffix\n"
<< "  in no-domain mode). All three BEDs are empty for no-domain queries.\n"
<< "\n"
<< "SCHEMA: unmapped_domains.tsv\n"
<< "  Only written when at least one BED row could not be mapped.\n"
<< "  Columns:\n"
<< "    input_id, protein_id, aa_start, aa_end, domain_id\n"
<< "    reason   one of:\n"
<< "      invalid_aa_range            the row's aa range is not valid (see\n"
<< "                                  No-domain mode); aa_start / aa_end NA\n"
<< "      protein_not_in_index        protein_id is absent from the GTF/index\n"
<< "      no_CDS_for_protein          protein has no CDS records (rare)\n"
<< "      domain_beyond_protein_length\n"
<< "                                  aa_start exceeds protein length\n"
<< "      no_overlap                  aa range does not intersect the CDS\n"
<< "\n"
<< "SCHEMA: run_metadata.json (every --output)\n"
<< "  Records tool version, command (map), output_kind, bed12 (whether\n"
<< "  domain_blocks.bed was written), the annotation loaded\n"
<< "  (annotation_source: absolute path; annotation_kind: index or gtf;\n"
<< "  annotation_size_bytes; index_format_version of that index, null for a\n"
<< "  GTF), coordinate conventions, total/mapped/unmapped/no_domain counts,\n"
<< "  timestamp, and the full CLI invocation. The size flags a replaced file;\n"
<< "  it does not prove two files are the same.\n"
<< "\n"
<< "BED INPUT FORMAT\n"
<< "  Whitespace-separated. Lines starting with '#' are comments.\n"
<< "    column 1   id: ENSP (protein) or ENST (transcript), with or without\n"
<< "               version suffix. ENST and ENSP that point to the same\n"
<< "               transcript produce identical mapping output.\n"
<< "    column 2   aa_start (1-based inclusive). Optional.\n"
<< "    column 3   aa_end   (1-based inclusive). Optional.\n"
<< "    column 4   domain_id (optional, used as input_id)\n"
<< "    column 5+  ignored\n"
<< "  No-domain mode: rows with only column 1, or with aa_start = aa_end = 0,\n"
<< "  are processed for whole-transcript structure (overlap columns are NA).\n"
<< "  Versions are stripped on both sides, so a BED with\n"
<< "  ENSP00000269305.4 (or ENST00000269305.9) will resolve against an index\n"
<< "  built from a GTF with unversioned ids (and vice versa).\n"
<< "  Non-coding ENST queries surface as 'no_CDS_for_protein' in\n"
<< "  unmapped_domains.tsv.\n"
<< "\n"
<< "EXIT STATUS\n"
<< "  0  success (unresolved queries are listed in unmapped_domains.tsv)\n"
<< "  1  bad arguments or unreadable input\n"
<< "  3  nothing mapped because the query ids belong to another annotation\n"
<< "     (e.g. UniProt or RefSeq ids against an Ensembl index)\n"
<< "\n"
<< "EXAMPLES\n"
<< "  Build the index once:\n"
<< "    " << program_name << " index --gtf gencode.v49.basic.annotation.gtf \\\n"
<< "                          --out human.idx\n"
<< "\n"
<< "  Map domains, all outputs:\n"
<< "    " << program_name << " map --index human.idx --bed domains.bed \\\n"
<< "                          --out-dir results --output all\n"
<< "\n"
<< "  Plot-ready table only:\n"
<< "    " << program_name << " map --index human.idx --bed domains.bed \\\n"
<< "                          --out-dir results --output isoform\n"
<< "\n"
<< "  Whole-transcript structure (no domain):\n"
<< "    printf 'ENSP00000269305\\nENSP00000306245\\n' > proteins.txt\n"
<< "    " << program_name << " map --index human.idx --bed proteins.txt \\\n"
<< "                          --out-dir results --output isoform\n"
        ;
}

// Explain query ids that resolve to nothing in the index. Returns true when
// nothing mapped and the ids come from another annotation family (UniProt
// accessions against an Ensembl index, RefSeq against Ensembl, ...): that is a
// setup error, not a set of missing proteins.
bool report_unresolved_ids(const GTFParser& parser, const DomainMapper& mapper) {
    std::unordered_set<std::string> seen;
    std::map<std::string, size_t> missing_kinds;
    std::vector<std::string> examples;
    size_t missing = 0;
    for (const auto& d : mapper.domains()) {
        if (!seen.insert(d.protein_id).second || parser.has_id(d.protein_id)) continue;
        ++missing;
        ++missing_kinds[utils::id_kind(d.protein_id)];
        if (examples.size() < 3) examples.push_back(d.protein_id);
    }
    if (missing == 0) return false;

    std::map<std::string, size_t> index_kinds;
    std::set<std::string> index_families;
    for (const auto& id : parser.sample_ids(2000)) {
        std::string k = utils::id_kind(id);
        ++index_kinds[k];
        index_families.insert(utils::id_family(k));
    }
    std::string top = std::max_element(missing_kinds.begin(), missing_kinds.end(),
        [](const auto& a, const auto& b) { return a.second < b.second; })->first;
    std::string family = utils::id_family(top);
    // "other" ids may be custom proteins on purpose: warn, never fail on them.
    bool foreign = family != "other" && index_families.count(family) == 0;
    double frac = static_cast<double>(missing) / seen.size();

    if (frac < 0.5 && !foreign) {
        std::cerr << "Note: " << missing << " of " << seen.size()
                  << " query ids are not in the index (see unmapped_domains.tsv)\n";
        return false;
    }
    std::string index_desc;
    for (const auto& [k, n] : index_kinds) {
        if (!index_desc.empty()) index_desc += ", ";
        index_desc += k;
    }
    std::cerr << "Warning: " << missing << " of " << seen.size()
              << " query ids are not in the index (e.g.";
    for (const auto& e : examples) std::cerr << " " << e;
    std::cerr << ").\n  Query ids look like: " << top
              << "\n  Index ids look like: " << index_desc << "\n  ";
    if (family == "UniProt") {
        std::cerr << "UniProt accessions must first be converted to the index's protein ids,\n"
                     "  e.g. with parsing/prepare_from_uniprot_features.py.\n";
    } else if (family == "other") {
        std::cerr << "These do not look like protein or transcript ids (gene symbols?).\n"
                     "  Use the protein_id / transcript_id of the GTF the index was built from.\n";
    } else if (foreign) {
        std::cerr << "The queries and the index come from different annotations.\n"
                     "  Map against an index built from the matching GTF.\n";
    } else {
        std::cerr << "Same kind of ids but absent: probably another release or species.\n";
    }
    return foreign && mapper.mapped_count() == 0;
}

void print_version() {
    std::cout << "fastCDS " << FASTCDS_VERSION << " (index format v" << INDEX_FORMAT_VERSION << ")\n";
}

bool parse_output_kind(const std::string& s, OutputKind& out) {
    if (s == "coding")  { out = OutputKind::CODING;  return true; }
    if (s == "introns") { out = OutputKind::INTRONS; return true; }
    if (s == "span")    { out = OutputKind::SPAN;    return true; }
    if (s == "isoform") { out = OutputKind::ISOFORM; return true; }
    if (s == "all")     { out = OutputKind::ALL;     return true; }
    return false;
}

int parse_arguments(int argc, char* argv[], Config& config) {
    static struct option long_options[] = {
        {"gtf",         required_argument, 0, 'g'},
        {"bed",         required_argument, 0, 'b'},
        {"out-dir",     required_argument, 0, 'O'},
        {"output",      required_argument, 0, 'o'},
        {"build-index", no_argument,       0, 'i'},
        {"index",       required_argument, 0, 'x'},
        {"out",         required_argument, 0, 'U'},
        {"bed12",       no_argument,       0, 'Z'},
        {"threads",     required_argument, 0, 't'},
        {"batch-size",  required_argument, 0, 'B'},
        {"verbose",     no_argument,       0, 'v'},
        {"help",        no_argument,       0, 'h'},
        {"version",     no_argument,       0, 'V'},
        {0, 0, 0, 0}
    };
    int option_index = 0;
    int c;
    while ((c = getopt_long(argc, argv, "g:b:O:o:ix:U:Zt:B:vhV", long_options, &option_index)) != -1) {
        switch (c) {
            case 'g': config.gtf_file = optarg; break;
            case 'b': config.bed_file = optarg; break;
            case 'O': config.out_dir = optarg; break;
            case 'o': {
                if (std::string(optarg) == "bed12") {
                    std::cerr << "Error: --output bed12 was removed in 2.5.0; use --bed12 "
                                 "with any --output (e.g. --output span --bed12)\n";
                    return 1;
                }
                if (!parse_output_kind(optarg, config.output_kind)) {
                    std::cerr << "Error: --output must be one of "
                                 "{coding,introns,span,isoform,all}\n";
                    return 1;
                }
                break;
            }
            case 'i': config.build_index = true; break;
            case 'x': config.index_file = optarg; config.use_index = true; break;
            case 'U': config.index_file = optarg; break;  // index output path (`index --out`)
            case 'Z': config.also_bed12 = true; break;
            case 't':
                config.threads = std::stoi(optarg);
                if (config.threads < 1) { std::cerr << "Error: --threads must be >= 1\n"; return 1; }
                break;
            case 'B': {
                long long b = std::stoll(optarg);
                if (b < 0) { std::cerr << "Error: --batch-size must be >= 0\n"; return 1; }
                config.batch_size = static_cast<size_t>(b);
                break;
            }
            case 'v': config.verbose = true; break;
            case 'h': print_usage(argv[0]); return 0;
            case 'V': print_version(); return 0;
            case '?': return 1;
            default:  return 1;
        }
    }
    return -1;
}

int validate_config(const Config& config) {
    if (config.build_index) {
        if (config.gtf_file.empty()) {
            std::cerr << "Error: --build-index requires --gtf\n"; return 1;
        }
        if (config.index_file.empty()) {
            std::cerr << "Error: --build-index requires --index\n"; return 1;
        }
        if (!utils::file_exists(config.gtf_file)) {
            std::cerr << "Error: GTF file not found: " << config.gtf_file << "\n"; return 1;
        }
        return 0;
    }

    // Mapping mode.
    if (config.gtf_file.empty() && !config.use_index) {
        std::cerr << "Error: provide --gtf or --index\n"; return 1;
    }
    if (config.bed_file.empty()) {
        std::cerr << "Error: --bed is required\n"; return 1;
    }
    if (config.out_dir.empty()) {
        std::cerr << "Error: --out-dir is required\n"; return 1;
    }
    if (!config.gtf_file.empty() && !utils::file_exists(config.gtf_file)) {
        std::cerr << "Error: GTF file not found: " << config.gtf_file << "\n"; return 1;
    }
    if (config.use_index && !utils::file_exists(config.index_file)) {
        std::cerr << "Error: index file not found: " << config.index_file << "\n"; return 1;
    }
    if (!utils::file_exists(config.bed_file)) {
        std::cerr << "Error: BED file not found: " << config.bed_file << "\n"; return 1;
    }
    return 0;
}

int main(int argc, char* argv[]) {
    Config config;

    // Subcommand dispatch: `fastCDS index ...` / `fastCDS map ...`.
    // A leading bare word (not starting with '-') selects the command; we then
    // hand getopt the tail (argv+1, whose [0] is the command word it ignores as
    // argv[0]). Anything else falls through to the legacy flag-only form, which
    // keeps older scripts and the test harness working unchanged.
    int shift = 0;
    if (argc > 1 && argv[1][0] != '-') {
        std::string sub = argv[1];
        if (sub == "index")      { config.subcommand = Subcommand::INDEX; shift = 1; }
        else if (sub == "map")   { config.subcommand = Subcommand::MAP;   shift = 1; }
        else {
            std::cerr << "Error: unknown command '" << sub
                      << "'. Expected one of: index, map, fetch, plot, validate.\n"
                      << "Run `" << argv[0] << " --help` for usage.\n";
            return 1;
        }
    }

    int parse_result = parse_arguments(argc - shift, argv + shift, config);
    if (parse_result >= 0) return parse_result;

    // Resolve subcommand intent onto the legacy flags the rest of main uses.
    if (config.subcommand == Subcommand::INDEX) {
        config.build_index = true;
        config.use_index = false;  // --index/--out here is the OUTPUT path
    }

    if (validate_config(config) != 0) return 1;

#ifdef USE_OPENMP
    omp_set_num_threads(config.threads);
    if (config.verbose) std::cerr << "Threads: " << config.threads << "\n";
#endif

    try {
        GTFParser parser;

        if (config.build_index) {
            Timer timer("Index building");
            ErrorCode rc = parser.load_gtf(config.gtf_file);
            if (rc != ErrorCode::SUCCESS) {
                std::cerr << "Error building index: " << utils::error_code_to_string(rc) << "\n";
                return 1;
            }
            rc = parser.save_index(config.index_file);
            if (rc != ErrorCode::SUCCESS) {
                std::cerr << "Error saving index: " << utils::error_code_to_string(rc) << "\n";
                return 1;
            }
            std::cerr << "Index saved to: " << config.index_file << "\n";
            MemoryTracker::print_memory_stats();
            // If no --bed was given, we're done.
            if (config.bed_file.empty()) return 0;
        } else if (config.use_index) {
            Timer timer("Index loading");
            ErrorCode rc = parser.load_index(config.index_file);
            if (rc != ErrorCode::SUCCESS) {
                std::cerr << "Error loading index: " << utils::error_code_to_string(rc) << "\n";
                return 1;
            }
        } else {
            Timer timer("GTF parsing");
            ErrorCode rc = parser.load_gtf(config.gtf_file);
            if (rc != ErrorCode::SUCCESS) {
                std::cerr << "Error parsing GTF: " << utils::error_code_to_string(rc) << "\n";
                return 1;
            }
        }

        DomainMapper mapper(parser, config.output_kind, config.also_bed12);
        {
            Timer t("Domain loading");
            ErrorCode rc = mapper.load_domains(config.bed_file);
            if (rc != ErrorCode::SUCCESS) return 1;
        }

        // What was loaded: an index (map --index) or a GTF (map --gtf, or
        // index --gtf ... --bed, which parses the GTF and maps from it).
        output::RunInfo info;
        for (int i = 0; i < argc; ++i) info.cli.emplace_back(argv[i]);
        const std::string& source = config.use_index ? config.index_file : config.gtf_file;
        info.annotation_source = output::absolute_path(source);
        info.annotation_kind = config.use_index ? "index" : "gtf";
        info.annotation_size_bytes = output::file_size_or_unknown(source);
        info.index_format_version = config.use_index ? parser.loaded_index_version() : 0;

        if (config.batch_size == 0) {
            {
                Timer t("Domain mapping");
                ErrorCode rc = mapper.process_domains();
                if (rc != ErrorCode::SUCCESS) return 1;
            }
            ErrorCode rc = output::write_all(config.out_dir, config.output_kind,
                                             mapper.results(), info, config.also_bed12);
            if (rc != ErrorCode::SUCCESS) return 1;
        } else {
            Timer t("Domain mapping (streaming)");
            output::StreamingWriter writer(config.out_dir, config.output_kind,
                                           config.also_bed12);
            ErrorCode rc = writer.open();
            if (rc != ErrorCode::SUCCESS) return 1;
            rc = mapper.process_domains_streaming(
                config.batch_size,
                [&writer](std::vector<DomainResult>& chunk) {
                    writer.append(chunk);
                });
            if (rc != ErrorCode::SUCCESS) return 1;
            rc = writer.finalize(info);
            if (rc != ErrorCode::SUCCESS) return 1;
        }

        if (report_unresolved_ids(parser, mapper)) {
            MemoryTracker::print_memory_stats();
            return 3;
        }

        if (config.verbose) {
            std::cerr << "\n=== Final ===\n"
                      << "Proteins in index: " << parser.get_protein_count() << "\n"
                      << "Queries processed: " << mapper.domain_count() << "\n"
                      << "Mapped: " << mapper.mapped_count()
                      << " / Unmapped: " << mapper.unmapped_count() << "\n";
        }
        // Always emit peak RSS so benchmarks can parse it without --verbose.
        MemoryTracker::print_memory_stats();
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
