<p align="center">
  <img src="icon.png?v=2" alt="MCAAT" width="330"/>
</p>

<p align="center">
  <a href="https://www.gnu.org/licenses/gpl-3.0"><img src="https://img.shields.io/badge/License-GPLv3-blue.svg" alt="License: GPL v3"/></a>
  <a href="https://hub.docker.com/r/feeka94/mcaat"><img src="https://img.shields.io/docker/v/feeka94/mcaat?label=Docker%20Hub&color=2496ED" alt="Docker Hub"/></a>
  <a href="https://hub.docker.com/r/feeka94/mcaat"><img src="https://img.shields.io/docker/pulls/feeka94/mcaat" alt="Docker Pulls"/></a>
  <a href="https://github.com/RNABioInfo/mcaat/releases"><img src="https://img.shields.io/github/v/release/RNABioInfo/mcaat" alt="GitHub Release"/></a>
</p>

# metagenomic CRISPR analysis tool - MCAAT v1.0.0


****
Finds CRISPR arrays in raw, un-assembled metagenomic reads. Builds a succinct de Bruijn graph and detects multicycles - the structural signature of CRISPR repeat-spacer arrays - without any prior assembly step.

Outperforms assembly-based workflows and other assembly-free CRISPR detectors on synthetic and real metagenomes.

## Requirements

- CMake ≥ 3.16, C++17, OpenMP, zlib, bzip2 (`sudo apt-get install zlib1g-dev libbz2-dev`)
- Docker (recommended for production use)

## Build

```bash
git clone --recurse-submodules https://github.com/RNABioInfo/mcaat.git
cd mcaat

chmod +x ./install.sh
./install.sh
```

The `mcaat` binary will be at `build/mcaat`.

Optional flags:

```bash
./install.sh --install   # also installs to system
./install.sh --clean     # clean build artifacts
```

### Build options

| CMake option | Default | Effect |
|---|---|---|
| `MCAAT_BUILD_TESTS` | `OFF` | Build the unit tests |
| `MCAAT_NATIVE` | `ON` | Tune for the CPU of the build machine. Use `OFF` for a binary that runs elsewhere |
| `SANITIZER` | `OFF` | Address and undefined-behaviour checks |
| `STATIC_BUILD` | `OFF` | Static executable |

### Docker

> [!NOTE]
> A pre-built image is available on [Docker Hub](https://hub.docker.com/r/feeka94/mcaat) — no manual dependency setup required.
> ```bash
> docker pull feeka94/mcaat:1.0.0
> ```

```bash
docker build -t mcaat .

docker run --rm -v $(pwd):/data mcaat \
  --input-files /data/reads_R1.fastq /data/reads_R2.fastq \
  --output-folder /data/results
```

The image is based on `debian:bookworm-slim` and ships only the `mcaat` binary and runtime libs (`libomp5`, `zlib1g`).

## Usage

Detailed usage of the tool is outlined: [rnabioinfo.github.io/mcaat](https://rnabioinfo.github.io/mcaat/)

Exactly one input source is required — either raw reads or a pre-built graph:

```bash
# From reads (builds the graph internally)
mcaat --input-files <file1> [file2] [options]

# From a pre-built graph (skips graph construction)
mcaat --graph <path> [options]
```

**Required (one of):**

| Flag | Description |
|---|---|
| `--input-files <file1> [file2]` | One or two FASTA/FASTQ files — plain or gzipped. One file = single-end, two = paired-end |
| `--graph <path>` | Pre-built SDBG graph directory (or file prefix) from a previous run (skips graph construction) |

**Optional:**

| Flag | Default | Description |
|---|---|---|
| `--output-folder <path>` | `mcaat_run_YYYY-MM-DD_HH-MM-SS/` | Output directory |
| `--ram <amount>` | 95% of system RAM | Memory limit for graph construction, at least `1G`. Units: `B`, `K`, `M`, `G` (e.g. `--ram 8G`) |
| `--threads <num>`, `--thread <num>` | CPU threads − 2 | Thread count. It changes the speed, not the results |
| `--cycle-max-length <int>` | `100` | Maximum cycle length to search |
| `--cycle-min-length <int>` | `46` | Minimum cycle length to search |
| `--threshold-multiplicity <int>` | `20` | Min edge multiplicity for cycle start nodes |
| `--low-abundance <true\|false>` | `false` | Keep k-mers that were seen only once. Finds more spacers at very low coverage, but more false ones in reads with sequencing errors |
| `--min-spacer-len <int>`, `--max-spacer-len <int>` | `23`, `50` | Spacer length range |
| `--min-repeat-len <int>`, `--max-repeat-len <int>` | `23`, `55` | Repeat length range |
| `--benchmark <file>` | — | File with expected sequences. The path is stored in `parameters.json`, but the comparison is not connected yet |
| `--autoclean <true\|false>` | `true` | Remove the intermediate graph and cycle files that this run created. Files that existed before are kept. Set to `false` to keep everything |
| `--settings <path>` | — | Key=value settings file (CLI flags override it) |
| `--help`, `-h` | — | Show usage and exit |

Unknown options and invalid values stop the program with exit code 1 before anything is written.

## Output

```
<output-folder>/
├── CRISPR_Arrays_1.txt  # detected arrays (split into numbered files if large)
├── parameters.json      # settings of the run
├── graph/               # succinct de Bruijn graph files (only with --autoclean false)
└── cycles.txt           # raw cycles, one per line (only with --autoclean false)
```

Each `CRISPR_Arrays_N.txt` file has a short header followed by one block per array:

```
# MCAAT — CRISPR Array Output
# Generated : 2026-05-12 10:30:21
# Arrays    : 42
# Spacers   : 312

>Array_1  spacers=8
ATCGATCGATCGATCGATCGATCG
        --------------------    AACCCGGTTAATCGATCGTTTCGAGC
        --------------------    TTGGCCAATCGATCGATCAAAACGGG
        ATCGATCGATCGATCTATCG    GGAATTCCAATCGATCGAATACCCAC   ← repeat variant
```

The graph contains both strands, so an array usually appears twice, once as the reverse complement. The order of the spacers is not their genomic order.

The consensus repeat sequence is on its own line. Each spacer entry shows the repeat variant (or dashes when it matches the consensus exactly) followed by the spacer sequence.

## Settings file

Pass a `key=value` file with `--settings`. CLI flags override any value from the file.

```
input-files=/data/R1.fastq /data/R2.fastq
ram=128G
threads=26
output-folder=results/run_1
cycle-max-length=100
cycle-min-length=46
threshold-multiplicity=20
low-abundance=false
autoclean=true
```

`input-files` accepts one or two paths separated by spaces, commas, or semicolons.

## Development

```
src/             sources and headers, one folder per module
  main.cpp       program entry point
unit_test/       tests, same folders as src
data/            Cas subtype rules
tools/           developer reports and benchmark script
docs/            user manual and notes
skills/          development standards
cmake/           build modules
libs/            third-party code (submodules)
```

| Module in `src/` | Content |
|---|---|
| `commands` | the three commands and the steps of a run |
| `config` | settings and option parsing |
| `io` | reading FASTA/FASTQ |
| `graph` | build and query the de Bruijn graph |
| `crispr_arrays` | cycle search, array reconstruction, spacer order |
| `cas` | Cas gene detection |
| `protospacers` | protospacer and phage sequences |

```bash
cmake -S . -B build-test -DCMAKE_BUILD_TYPE=Release -DMCAAT_BUILD_TESTS=ON
cmake --build build-test -j
ctest --test-dir build-test --output-on-failure
```

Read [CONTRIBUTING.md](CONTRIBUTING.md) before you change code, and [unit_test/README.md](unit_test/README.md) for the tests.

## v2.0.0 (planned)
- **CAS detection**: identify and annotate CAS genes flanking detected CRISPR arrays
- **Protospacer detection**: map spacers back to reads/contigs to find protospacer sequences and PAM sites

## Citation

If you use MCAAT please cite: https://academic.oup.com/microlife/article/doi/10.1093/femsml/uqaf016/8205558

Contact: Please write an issue on our GitHub page if any problems occur.

