cmake_minimum_required(VERSION 3.16)
# The software version has a single source: the VERSION file at the top of the
# repository (also read by pyproject.toml and the Python package).
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" FASTCDS_VERSION LIMIT_COUNT 1)
string(STRIP "${FASTCDS_VERSION}" FASTCDS_VERSION)
project(fastCDS VERSION ${FASTCDS_VERSION} LANGUAGES CXX)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Optimization flags. NOTE: do NOT bake in -march=native by default — the binary
# ships in pre-built PyPI wheels (cibuildwheel), so it must run on any CPU of the
# target architecture, not just the machine that compiled it. Opt in to
# host-specific tuning with -DFASTCDS_NATIVE=ON for a local source build.
option(FASTCDS_NATIVE "Tune the build for the host CPU (-march=native)" OFF)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
if(FASTCDS_NATIVE)
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -march=native -mtune=native")
endif()
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0 -Wall -Wextra")

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Find required packages
find_package(Threads REQUIRED)

# Include directories
include_directories(${CMAKE_SOURCE_DIR}/include)

# Source files
set(SOURCES
    src/gtf_parser.cpp
    src/domain_mapper.cpp
    src/output_writer.cpp
    src/utils.cpp
)

# Create executable
add_executable(fastCDS src/main.cpp ${SOURCES})

# Link libraries
target_link_libraries(fastCDS Threads::Threads)
# std::filesystem (run_metadata.json, src/output_writer.cpp) lives in a separate
# library, libstdc++fs, before GCC 9 (e.g. GCC 8 of RHEL / Rocky 8); later GCC
# has it in libstdc++ itself.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
    target_link_libraries(fastCDS stdc++fs)
endif()
# `fastCDS --version` and run_metadata.json print this (include/version.hpp).
target_compile_definitions(fastCDS PRIVATE FASTCDS_VERSION="${FASTCDS_VERSION}")

# Optional: Enable OpenMP for parallel processing
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(fastCDS OpenMP::OpenMP_CXX)
    target_compile_definitions(fastCDS PRIVATE USE_OPENMP)
endif()

# Optional: Enable zlib for direct reading of .gtf.gz / .gff3.gz files
find_package(ZLIB)
if(ZLIB_FOUND)
    target_link_libraries(fastCDS ZLIB::ZLIB)
    target_compile_definitions(fastCDS PRIVATE USE_ZLIB)
endif()

# When building the PyPI wheel on Linux, statically link the C++ / GCC runtime so
# the bundled executable doesn't depend on the build host's libstdc++ ABI — it
# must run on whatever (older) system the user pip-installs onto.
if(DEFINED SKBUILD AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
   AND CMAKE_CXX_COMPILER_ID MATCHES "GNU")
    target_link_options(fastCDS PRIVATE -static-libstdc++ -static-libgcc)
endif()

# Install
if(DEFINED SKBUILD)
    # Building a Python wheel (scikit-build-core): bundle the binary INSIDE the
    # package as fastCDS/_bin/fastCDS-core, so a `pip install` ships a ready
    # executable and the `fastCDS` console-script finds it with nothing on PATH.
    install(PROGRAMS $<TARGET_FILE:fastCDS>
            DESTINATION ${SKBUILD_PLATLIB_DIR}/fastCDS/_bin
            RENAME fastCDS-core)
else()
    # Source / conda install: drop it on PATH the usual way.
    install(TARGETS fastCDS DESTINATION bin)
endif()
