# Unit tests

The folders mirror `src/`: `unit_test/<module>/<file>_test.cpp` tests `src/<module>/<file>.cpp`.
`diagnostics/` tests `tools/diagnostics/`. `support/` holds shared helpers. The rules are in [skills/04-testing.md](../skills/04-testing.md).

```bash
cmake -S . -B build-test -DCMAKE_BUILD_TYPE=Release -DMCAAT_BUILD_TESTS=ON
cmake --build build-test -j
ctest --test-dir build-test --output-on-failure -j4
```

Run one module or one test:

```bash
./build-test/unit_test/mcaat_config_tests --gtest_filter='ArgumentParser.*'
```

Add `-DSANITIZER=ON` to check for memory errors and undefined behaviour.

The tests generate their data with fixed seeds. If a test covers a fixed bug, a comment gives
the ID of the bug (F1, F3, F4, F5, F6, F9, F12, `--thread`).
