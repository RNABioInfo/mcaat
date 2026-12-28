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
MCAAT finds CRISPR arrays directly in metagenomic reads. You do not need to assemble the reads first. It builds a de Bruijn graph from the reads and looks for the cycles that CRISPR arrays form in it.

In our [publication](https://academic.oup.com/microlife/article/doi/10.1093/femsml/uqaf016/8205558), MCAAT found CRISPR arrays in synthetic and real metagenomes better than assembly-based workflows and other assembly-free tools.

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

The program is then in `build/mcaat`.

Optional flags:

```bash
./install.sh --install   # also copy mcaat to /usr/local/bin
./install.sh --clean     # delete the build folder
```

### Build options

| CMake option | Default | Effect |
|---|---|---|
| `MCAAT_BUILD_TESTS` | `OFF` | Build the unit tests |
| `MCAAT_NATIVE` | `ON` | Tune for the CPU of the build machine. Use `OFF` for a binary that runs elsewhere |
| `SANITIZER` | `OFF` | Address and undefined-behaviour checks. Turns `MCAAT_NATIVE` off |
| `STATIC_BUILD` | `OFF` | Static executable |

### Docker

> [!NOTE]
> You can also download a ready image from [Docker Hub](https://hub.docker.com/r/feeka94/mcaat).
> ```bash
> docker pull feeka94/mcaat:1.0.0
> ```

```bash
docker build -t mcaat .

docker run --rm -v $(pwd):/data mcaat \
  --input-files /data/reads_R1.fastq /data/reads_R2.fastq \
  --output-folder /data/results
```

The image is based on `debian:bookworm-slim` and contains `mcaat` and the libraries it needs.

## Usage

The full manual is at [rnabioinfo.github.io/mcaat](https://rnabioinfo.github.io/mcaat/).

MCAAT takes sequencing reads or an existing graph as input:

```bash
# Reads
mcaat --input-files <file1> [file2] [options]

# Existing graph
mcaat --graph <path> [options]
```

**Input:**

| Flag | Description |
|---|---|
| `--input-files <file1> [file2]` | One or two FASTA or FASTQ files, plain or gzipped. Give two files for paired-end reads |
| `--graph <path>` | Folder of a graph from an earlier run, or the path prefix of its files |

**Options:**

| Flag | Default | Description |
|---|---|---|
| `--output-folder <path>` | `mcaat_run_YYYY-MM-DD_HH-MM-SS/` | Folder for the results |
| `--ram <amount>` | 95% of system RAM | Memory limit for graph construction, at least `1G`. Units: `B`, `K`, `M`, `G` (e.g. `--ram 8G`) |
| `--threads <num>`, `--thread <num>` | CPU threads minus 2 | Number of threads. Does not affect the results |
| `--cycle-max-length <int>` | `100` | Maximum cycle length to search |
| `--cycle-min-length <int>` | `46` | Minimum cycle length to search |
| `--threshold-multiplicity <int>` | `20` | A search starts only at k-mers that occur more often than this |
| `--low-abundance <true\|false>` | `false` | Keep k-mers that were seen only once. Finds more spacers at very low coverage, but also more false ones in reads with sequencing errors |
| `--min-spacer-len <int>`, `--max-spacer-len <int>` | `23`, `50` | Spacer length range |
| `--min-repeat-len <int>`, `--max-repeat-len <int>` | `23`, `55` | Repeat length range |
| `--benchmark <file>` | none | File with expected sequences. MCAAT only saves the path in `parameters.json`; it does not compare anything yet |
| `--autoclean <true\|false>` | `true` | Remove the intermediate graph and cycle files that this run created. Files that existed before are kept. Set to `false` to keep everything |
| `--settings <path>` | none | Settings file, see below |
| `--help`, `-h` | | Show all options |

If an option is unknown or a value is invalid, MCAAT stops with exit code 1 and writes nothing.

## Output

```
<output-folder>/
├── CRISPR_Arrays_1.txt  # detected arrays (split into numbered files if large)
├── parameters.json      # settings of the run
├── graph/               # succinct de Bruijn graph files (only with --autoclean false)
└── cycles.txt           # raw cycles, one per line (only with --autoclean false)
```

Each `CRISPR_Arrays_N.txt` file starts with a short header. Then the arrays follow:

```
# MCAAT — CRISPR Array Output
# Generated : 2026-05-12 10:30:21
# Arrays    : 42
# Spacers   : 312

>Array_1  spacers=3
ATCGATCGATCGATCGATCGATCG
        ------------------------	AACCCGGTTAATCGATCGTTTCGAGC
        ------------------------	TTGGCCAATCGATCGATCAAAACGGG
        ------------------------	GGAATTCCAATCGATCGAATACCCAC
```

The line below the array name is the consensus repeat. Each line after it contains the repeat and one spacer, separated by a tab. Dashes mean that the repeat is the same as the consensus. If MCAAT moved bases from the ends of the spacers to the consensus, the lines show the repeat without these bases.

Most arrays appear twice, because MCAAT also finds the reverse complement. The spacers are not in their genomic order.

## Settings file

You can write the options into a text file and pass it with `--settings`. An option on the command line replaces the value in the file.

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

Separate two input files with a space, a comma or a semicolon.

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

If you have a problem or a question, please open an [issue](https://github.com/RNABioInfo/mcaat/issues).

