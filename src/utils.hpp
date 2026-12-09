#ifndef UTILS_HPP
#define UTILS_HPP

#include "common.hpp"
#include <chrono>

class Timer {
private:
    std::chrono::high_resolution_clock::time_point start_time_;
    std::string name_;
    
public:
    explicit Timer(const std::string& name = "Timer");
    ~Timer();
    
    void reset();
    double elapsed_ms() const;
    double elapsed_seconds() const;
};

class MemoryTracker {
public:
    static size_t get_peak_memory_usage();
    static size_t get_current_memory_usage();
    static void print_memory_stats();
};

namespace utils {
    // File utilities
    bool file_exists(const std::string& filename);
    
    // Error handling
    std::string error_code_to_string(ErrorCode code);

    // Drop a ".N" version (N numeric) but keep whatever follows it, so
    // ENSP00000269305.4 -> ENSP00000269305 while suffixed placements stay
    // distinct: NM_006883.2_1 -> NM_006883_1 (RefSeq PAR/alt-locus placement),
    // ENST00000381192.10_PAR_Y -> ENST00000381192_PAR_Y (GENCODE).
    std::string strip_version(const std::string& id);

    // Rough identifier family, used to explain why queries did not map:
    // "Ensembl protein", "Ensembl transcript", "RefSeq protein",
    // "RefSeq transcript", "UniProt accession" or "other".
    std::string id_kind(const std::string& id);
    // Ensembl / RefSeq / UniProt / other.
    std::string id_family(const std::string& kind);
}

#endif // UTILS_HPP
