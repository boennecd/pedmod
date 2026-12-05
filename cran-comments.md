## New version submission

CRAN archived pedmod 0.2.4 after GCC UBSan reported invalid references in graph construction.
Version 0.2.5 passes vector iterators to the graph routines so they can use unit vertex weights safely.

## Test environments

The standard checks reported zero errors or warnings. The sanitizer checks of an earlier 0.2.5 candidate reported no sanitizer diagnostics.

- **Archive**. An earlier candidate's incoming check listed the archive record for version 0.2.4.
- **Matrix attributes**. The GCC check of the earlier candidate noted deprecated matrix attribute names. The updated examples and tests use the current names.
- **OpenMP allocation**. Valgrind reported 384 bytes as possibly lost when OpenMP started a worker thread. A standalone OpenMP program reproduced the same allocation stack.

**Test environment**

- Debian 13 x86_64, R 4.5.0, GCC 14.2.0.
  The earlier candidate's `R CMD check --as-cran` reported **Archive**.
- Ubuntu 26.04.1 x86_64, R 4.5.3, 4.6.2, and R-devel, GCC 15.2.0.
  Each check used `--as-cran --no-manual` with incoming checks disabled.
  Zero errors, warnings, or notes.
- macOS Tahoe 26.7.2 arm64, R 4.6.2, Apple Clang 21.0.0.
  Windows Server x64 (build 26100), R 4.6.2, GCC 14.3.0.
  Both checks used `--as-cran --no-manual` with incoming checks disabled.
  Zero errors, warnings, or notes.
- Fedora 44 x86_64, R-devel, GCC 16.2.1 with `-fsanitize=address,undefined,bounds-strict`.
  The earlier candidate's check used `--as-cran --no-manual --no-build-vignettes` and reported one note, **Matrix attributes**.
- Ubuntu 26.04.1 x86_64, R-devel, Clang 23.1.6.
  The combined ASan and UBSan check and the separate UBSan check of the earlier candidate used
  `--no-manual --no-stop-on-test-error`. Both reported `OK`.
- Fedora 44 x86_64, R-devel, GCC 16.2.1, Valgrind 3.27.1.
  The earlier candidate's check used `--no-manual --use-valgrind --no-stop-on-test-error`.
  `R CMD check` reported `OK`. Valgrind reported **OpenMP allocation**.
- Windows win-builder (R-devel, release, and oldrelease) and macOS Sequoia on Apple M1.
  The maintainer reported zero errors or warnings and identified **Archive** as the only note where one occurred.
