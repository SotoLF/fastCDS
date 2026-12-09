# Installation

fastCDS installs as one package containing both the C++ core (`index`, `map`) and the Python tools (`fetch`, `plot`, `validate`, and the Python API). All five CLI commands work right after install.

## pip

```bash
pip install fastCDS
```

Pre-built wheels cover **Linux** and **macOS** (Intel and Apple Silicon), Python 3.9+. On **Windows**, run fastCDS inside [WSL](https://learn.microsoft.com/windows/wsl/install).

Check your install:

```bash
fastCDS --version
fastCDS fetch list
```

## bioconda

```bash
conda install -c bioconda -c conda-forge fastCDS
# or faster with mamba
mamba install -c bioconda -c conda-forge fastCDS
```

## pixi

```bash
pixi add -c bioconda -c conda-forge fastCDS             # inside a project
pixi global install -c bioconda -c conda-forge fastCDS  # global install
```

## Build from source

Requirements:

- C++17 compiler (`g++ >= 8` or `clang >= 10`)
- CMake >= 3.16
- `zlib` development headers (optional; enables direct `.gz` annotation reading)
- OpenMP (optional; enables multi-threading)

```bash
git clone https://github.com/SotoLF/fastCDS.git
cd fastCDS
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)
cd ..
pip install -e .
```

## Docker

A `Dockerfile` is included at the repository root:

```bash
docker build -t fastCDS .
docker run --rm -v "$(pwd):/work" fastCDS \
    map --index /work/human.idx --bed /work/queries.bed --out-dir /work/out
```

Next step: [Building an index](Index).
