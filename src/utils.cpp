#include "utils.hpp"
#include <iostream>
#include <fstream>
#include <algorithm>
#include <cctype>
#include <iomanip>
#include <sstream>
#include <sys/resource.h>
#ifdef __APPLE__
#include <mach/mach.h>
#endif

Timer::Timer(const std::string& name) : name_(name) {
    reset();
}

Timer::~Timer() {
    std::cerr << name_ << " completed in " << elapsed_ms() << "ms" << std::endl;
}

void Timer::reset() {
    start_time_ = std::chrono::high_resolution_clock::now();
}

double Timer::elapsed_ms() const {
    auto now = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(now - start_time_);
    return duration.count();
}

double Timer::elapsed_seconds() const {
    return elapsed_ms() / 1000.0;
}

size_t MemoryTracker::get_peak_memory_usage() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
    return static_cast<size_t>(usage.ru_maxrss); // bytes on macOS
#else
    return static_cast<size_t>(usage.ru_maxrss) * 1024; // KB -> bytes on Linux
#endif
}

size_t MemoryTracker::get_current_memory_usage() {
#ifdef __APPLE__
    mach_task_basic_info info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO,
                  reinterpret_cast<task_info_t>(&info), &count) == KERN_SUCCESS) {
        return static_cast<size_t>(info.resident_size);
    }
    return 0;
#else
    std::ifstream file("/proc/self/status");
    std::string line;
    
    while (std::getline(file, line)) {
        if (line.substr(0, 6) == "VmRSS:") {
            std::istringstream iss(line);
            std::string label, value, unit;
            iss >> label >> value >> unit;
            return std::stoul(value) * 1024; // Convert KB to bytes
        }
    }
    return 0;
#endif
}

void MemoryTracker::print_memory_stats() {
    size_t current = get_current_memory_usage();
    size_t peak = get_peak_memory_usage();
    std::cerr << "Memory: current=" << current / (1024 * 1024)
              << "MB peak=" << peak / (1024 * 1024) << "MB" << std::endl;
    // Machine-parseable line for benchmark scripts.
    std::cerr << "BENCH_PEAK_RSS_MB " << peak / (1024 * 1024) << std::endl;
}

namespace utils {

bool file_exists(const std::string& filename) {
    std::ifstream file(filename.c_str());
    return file.good();
}

std::string error_code_to_string(ErrorCode code) {
    switch (code) {
        case ErrorCode::SUCCESS: return "Success";
        case ErrorCode::FILE_NOT_FOUND: return "File not found";
        case ErrorCode::PARSE_ERROR: return "Parse error";
        case ErrorCode::MEMORY_ERROR: return "Memory error";
        case ErrorCode::INVALID_FORMAT: return "Invalid format";
        case ErrorCode::WRITE_ERROR: return "Write error (disk full or I/O error)";
        default: return "Unknown error";
    }
}

std::string strip_version(const std::string& id) {
    size_t dot = id.find('.');
    if (dot == std::string::npos) return id;
    size_t end = dot + 1;
    while (end < id.size() && id[end] >= '0' && id[end] <= '9') ++end;
    if (end == dot + 1) return id;
    return id.substr(0, dot) + id.substr(end);
}

namespace {
bool is_upper(char c) { return c >= 'A' && c <= 'Z'; }
bool is_digit(char c) { return c >= '0' && c <= '9'; }
bool is_alnum_upper(char c) { return is_upper(c) || is_digit(c); }

// UniProt accession, optionally with an isoform suffix (P04637, A0A024R161, P04637-2).
bool is_uniprot(const std::string& id) {
    std::string a = id.substr(0, id.find('-'));
    auto block = [&](size_t i) {   // [A-Z][A-Z0-9]{2}[0-9]
        return is_upper(a[i]) && is_alnum_upper(a[i + 1]) && is_alnum_upper(a[i + 2])
            && is_digit(a[i + 3]);
    };
    if (a.size() == 6 && (a[0] == 'O' || a[0] == 'P' || a[0] == 'Q')) {
        return is_digit(a[1]) && is_alnum_upper(a[2]) && is_alnum_upper(a[3])
            && is_alnum_upper(a[4]) && is_digit(a[5]);
    }
    if ((a.size() == 6 || a.size() == 10) && is_upper(a[0]) && is_digit(a[1])) {
        return block(2) && (a.size() == 6 || block(6));
    }
    return false;
}
} // namespace

std::string id_kind(const std::string& raw) {
    std::string id = strip_version(raw);
    if (id.rfind("ENS", 0) == 0) {
        size_t i = 3;
        while (i < id.size() && is_upper(id[i])) ++i;
        if (i > 3 && i < id.size() && is_digit(id[i])) {
            if (id[i - 1] == 'P') return "Ensembl protein";
            if (id[i - 1] == 'T') return "Ensembl transcript";
        }
    }
    if (id.size() > 3 && id[2] == '_') {
        std::string p = id.substr(0, 2);
        if (p == "NP" || p == "XP" || p == "YP" || p == "WP" || p == "AP") return "RefSeq protein";
        if (p == "NM" || p == "NR" || p == "XM" || p == "XR") return "RefSeq transcript";
    }
    if (is_uniprot(id)) return "UniProt accession";
    return "other";
}

std::string id_family(const std::string& kind) {
    if (kind.rfind("Ensembl", 0) == 0) return "Ensembl";
    if (kind.rfind("RefSeq", 0) == 0) return "RefSeq";
    if (kind.rfind("UniProt", 0) == 0) return "UniProt";
    return "other";
}

} // namespace utils
