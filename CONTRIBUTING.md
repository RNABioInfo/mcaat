# Contributing to MCAAT

## Report a problem

Open an [issue](https://github.com/RNABioInfo/mcaat/issues) with the command line, the full output, the version or commit, and the operating system. Do not attach private sequence data.

## Build and test

You need CMake 3.20 or later (3.16 is enough without the tests), a C++17 compiler with OpenMP, zlib and bzip2 (`sudo apt-get install zlib1g-dev libbz2-dev`). The first configuration downloads GoogleTest and fmt.

```bash
git clone --recurse-submodules https://github.com/RNABioInfo/mcaat.git
cd mcaat
cmake -S . -B build-test -DCMAKE_BUILD_TYPE=Release -DMCAAT_BUILD_TESTS=ON
cmake --build build-test -j
ctest --test-dir build-test --output-on-failure
```

## Change the code

1. Create a branch: `fix/...`, `feat/...` or `refactor/...`.
2. Follow [the coding style](skills/07-cpp-coding-style.md) and put the file in [the matching module](skills/06-architecture-and-code-organization.md). The other standards are listed in [skills/README.md](skills/README.md).
3. Add or change the test in `unit_test/`. The test of `src/io/x.cpp` is `unit_test/io/x_test.cpp`. List new files in the `CMakeLists.txt` of `src/` or `unit_test/`.
4. Describe every public class, function and field with a `///` comment.
5. Add a line to `CHANGELOG.md` when users notice the change.

## Check before you push

```bash
clang-format -i $(git ls-files 'src/*.cpp' 'src/*.h' 'tools/*.cpp' 'tools/*.h' 'unit_test/*.cpp' 'unit_test/*.h')
clang-tidy -p build-test $(git ls-files 'src/*.cpp')
mkdir -p build-docs && doxygen docs/Doxyfile
```

Use clang-format 19, because other versions format some lines differently. clang-tidy needs `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON` when you configure. The API reference is then in `build-docs/html/index.html`.

GitHub repeats the build, the tests, the format check and Doxygen for every pull request. It also runs the tests with `-DSANITIZER=ON`.

MCAAT hides the log of MEGAHIT while it builds a graph. If a run stops there without a message, set `MCAAT_SHOW_MEGAHIT_LOG=1` and run it again to see the error.

## Pull request

State the problem, the solution, how you tested it, and whether results change. A change in results needs its own pull request.
