#ifndef FASTCDS_VERSION_HPP
#define FASTCDS_VERSION_HPP

// Software version, defined by CMake from the VERSION file at the top of the
// repository (target_compile_definitions in CMakeLists.txt). The fallback only
// marks a build that bypassed CMake; it is never a real version number.
#ifndef FASTCDS_VERSION
#define FASTCDS_VERSION "unknown"
#endif

#endif // FASTCDS_VERSION_HPP
