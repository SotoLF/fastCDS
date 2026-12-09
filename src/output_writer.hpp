#ifndef OUTPUT_WRITER_HPP
#define OUTPUT_WRITER_HPP

#include "domain_mapper.hpp"

#include <fstream>
#include <memory>

namespace output {

// What run_metadata.json records about the run besides the query counts.
struct RunInfo {
    std::string annotation_source;          // absolute path of the GTF / index loaded
    std::string annotation_kind;            // "index" or "gtf": what was loaded
    long long annotation_size_bytes = -1;   // -1: unknown (written as null)
    uint32_t index_format_version = 0;      // of the index loaded; 0: GTF (null)
    std::vector<std::string> cli;           // argv
};

std::string absolute_path(const std::string& path);
long long file_size_or_unknown(const std::string& path);
std::string json_string(const std::string& s);

ErrorCode write_all(const std::string& out_dir,
                    OutputKind kind,
                    const std::vector<DomainResult>& results,
                    const RunInfo& info,
                    bool also_bed12 = false);

// Forward-declared buffered fast text writer (1 MiB in-memory buffer +
// std::to_chars formatting) shared by write_all and StreamingWriter.
class FastWriter;

class StreamingWriter {
public:
    StreamingWriter(std::string out_dir, OutputKind kind, bool also_bed12 = false);
    ~StreamingWriter();

    StreamingWriter(const StreamingWriter&) = delete;
    StreamingWriter& operator=(const StreamingWriter&) = delete;

    ErrorCode open();
    void append(const std::vector<DomainResult>& chunk);
    ErrorCode finalize(const RunInfo& info);

    size_t total_count() const     { return total_; }
    size_t mapped_count() const    { return mapped_; }
    size_t unmapped_count() const  { return n_unmapped_; }
    size_t no_domain_count() const { return no_domain_; }

private:
    void ensure_unmapped_stream();

    std::string out_dir_;
    OutputKind kind_;
    bool also_bed12_ = false;

    std::unique_ptr<FastWriter> summary_;
    std::unique_ptr<FastWriter> isoform_tsv_;
    std::unique_ptr<FastWriter> coding_tsv_;
    std::unique_ptr<FastWriter> introns_tsv_;
    std::unique_ptr<FastWriter> coding_bed_;
    std::unique_ptr<FastWriter> introns_bed_;
    std::unique_ptr<FastWriter> span_bed_;
    std::unique_ptr<FastWriter> span_tsv_;
    std::unique_ptr<FastWriter> isoform_bed_;
    std::unique_ptr<FastWriter> bed12_;
    std::unique_ptr<FastWriter> unmapped_;

    size_t total_ = 0;
    size_t mapped_ = 0;
    size_t n_unmapped_ = 0;
    size_t no_domain_ = 0;
    bool opened_ = false;
};

} // namespace output

#endif // OUTPUT_WRITER_HPP
