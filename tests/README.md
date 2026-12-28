# Tests

```text
tests/
  stata/
    commands/<command>/   everything that tests one command (parity, options, errors, ...)
    commands/ctools/      the package itself: loader, update, threads, version
    shared/               one behaviour tested across unrelated commands
    shared/hdfe/          creghdfe, civreghdfe and cppmlhdfe tested together
    shared/io/            cimport and cexport tested together
    harness/              tests that the comparison helpers reject wrong results
    lib/                  what tests load: setup, comparisons, helpers
    lib/manual/           cases run by hand against a fault-injection plugin
  c/                      C tests by area, run without Stata
  repo/                   release, packaging, documentation and inventory checks
  harness/                Python: Stata launcher, C compiler driver, fixture makers
  data/                   checked-in fixtures; data/cache/ is downloaded
  test_options.py         option-by-option comparisons with the original commands
  test_examples.py        every example in the help files and guides
```

Timing comparisons live in [`benchmarks/`](../benchmarks); see the
[benchmark instructions](../docs/performance/README.md).

## Before you start

1. Install Python 3.10 or later and the packages the tests need, then
   [build ctools](../docs/development/PLATFORMS.md):

   ```sh
   python3 -m pip install -r tests/requirements.txt
   ```

2. In Stata, install `reghdfe`, `ivreghdfe`, `ppmlhdfe`, `psmatch2`,
   `binscatter`, `binsreg`, `rangestat`, `rangejoin`, `winsor2`, `cipolate`,
   `hdfe`, `distinct`, `gtools`, `ineqdeco`, `ineqdec0`, `pshare`, `reclink`,
   `matchit`, `strgroup`, `geonear` and `geodist`, along with any packages
   they require, and `boottest` (the bootstrap tests skip their comparisons
   without it, and a skip fails the test).
   [docs/ATTRIBUTION.md](../docs/ATTRIBUTION.md) lists the versions ctools is
   pinned to; `which <command>` shows the version you have. If you update
   ctools to a newer version of an original command, record the new version in
   `config/attribution.json` and run `python3 scripts/sync_attribution.py`.

   `binsreg` is not on SSC, and SSC's `distinct` is older than the 1.4.3 that
   `cdistinct` follows (remove it with `ado uninstall distinct` first):

   ```stata
   net install binsreg, from(https://raw.githubusercontent.com/nppackages/binsreg/main/stata) replace
   net install dm0042_5, from(http://www.stata-journal.com/software/sj23-4) replace
   ```

3. Set `CTOOLS_STATA_EXECUTABLE` to the Stata executable (required on Windows).
   Without it, macOS and Linux use the `stata` alias of `~/.zshrc`.

4. Download the example data:

   ```sh
   python3 scripts/fetch_test_data.py
   ```

Some tests compile a small plugin while they run (`shared/io/formats`,
`shared/strl_transfer`), so a C compiler must be on the path. The `csql` tests
need a DuckDB library (`csql, install`, or the file named in the Stata global
`CSQL_DUCKDB`). A few tests need StataNow 19 (`import parquet`, `rwgen`) or
Stata/MP (more than 32,767 variables); elsewhere they are skipped, and a skip
fails the test.

The C tests use `clang`; set `CC=gcc` where only GCC is installed. On macOS
their OpenMP versions need `brew install libomp`, or `LIBOMP_PREFIX`.

## Run tests

```sh
pytest                                  # everything
pytest -m "native or repo"              # no Stata needed
pytest -m stata                         # Stata only
pytest tests/stata/commands/cmerge      # one command
pytest tests/stata/commands/cmerge/rollback.do
pytest -k rollback                      # by name
pytest --collect-only -q                # list
```

The selected Stata tests run together the first time one of them is reported.
They share one Stata session, except `shared/strl_transfer` and the tests that
need files built for them (`FIXTURE_CASES` in `tests/harness/stata.py`), which
get their own. After each, the harness puts back `PLUS`, `PERSONAL`, the adopath and the
working directory. Logs are kept under `temp/tests/`. A test fails on a nonzero
return code, an unfinished file, any failed or skipped check, or no passed
check. `--stata-shuffle SEED` runs them in a random order,
to find a test that depends on another.

Set `CTOOLS_TEST_PLUGIN_DIR` to a folder containing the platform's plugin.
Relative paths resolve from the repository root. The runner checks which file
Stata finds before loading the plugin. Ado files in the selected folder take
precedence over those in `build/`. The thread settings suite runs in a
disposable home directory and checks persistence across two Stata sessions.

Set `CTOOLS_TEST_FINGERPRINT` to a file path to have every Stata check write
one line there, `P|case|name` (`F` failed, `S` skipped). Two such files show
whether a change to the tests runs the same checks as before, not just the
same number.

## Write a Stata test

Add a `.do` file under `commands/<command>/`, or under `shared/` when one file
tests the same behaviour across several commands; there is no list to update. Name it for what it checks, never for a date, an audit or a priority.
The usual topics are `parity`, `options`, `errors`, `rollback`, `metadata` and
`numerics`. A fix for a bug goes into the topic it concerns, with a comment
saying what went wrong.

```stata
do tests/stata/lib/validate_setup.do
set seed 12345                       // before the first random draw

sysuse auto, clear
assert_same_sort price, testname("one numeric key")

print_summary "my_topic"
global CTOOLS_TEST_COMPLETE "checks"
```

- Every check reports through `test_pass` or `test_fail` under a name that
  says what it checks, and the file goes on after a failure; wrap a bare
  `assert` in `capture` and report its result. The last line,
  `global CTOOLS_TEST_COMPLETE "checks"`, says the file ran to its end (at
  least one `test_pass` must be recorded).
- A test stands alone: its own data, seed and helpers. The seeds check
  (`python3 -m tests.repo.checks seeds`) enforces the seed.
- Compare with the original command where there is one. `assert_same_*` helpers
  (`tests/stata/lib/`) do that for data, estimates, files and return codes; for
  one value use `assert_scalar_equal` and friends from `validate_setup.do`, or
  `assert` followed by `test_pass`/`test_fail`.
- A helper that compares what two commands print reads it back from a log.
  Stata logs nothing while quiet, so such a helper calls `_ct_loud` first,
  which stops a quiet call with r(198); prefix the call with `noisily`.

The `cimport` and `cexport` tests compare with Stata's `import` and `export`
where the reference command exists, including values, names, storage types,
formats, labels, characteristics, sort order and the data left after an error.
Stata has no SAS export, so SAS export is tested by reading the files back.

## C tests

The C tests are in `tests/c/`, one folder per area (`sort`, `hdfe`,
`estimators`, `formats`, `transport`, `host`, `commands`) and the shared mock
headers in `support/`. Each folder's `test_*.py` compile and run its
programs; one file is one program (`sort/sort_work.c` holds three, picked by
`CTOOLS_CASE_*` selectors). The docstrings there say what each test covers.

Two kinds of program differ in how they are built. One that carries the text
`ctools-test: own-includes` is fetched by file name with `harness()` or
`unit()` (so these names are unique across folders), and the compiler driver
does not follow its `#include`s. The others are read by their test module, and
the driver adds the companion sources listed in `tests/harness/native.py` for
the production files they include.

Native tests always compile with C assertions on and sanitizer findings fatal.
They run under UBSan, some also under AddressSanitizer
(on Linux more of them, listed in `tests/conftest.py`); `CTOOLS_SANITIZERS` overrides the choice. Check that the
sanitizer runtime is active: a compiler can accept the flag without it.

## Checks that the tests reject incorrect results

```sh
pytest tests/stata/harness
pytest -k "test_harness_guards_native or test_repository"
```

They inject wrong values, missing codes, dropped columns, reordered rows,
stale estimates and graphs, and differences after a long identical file prefix;
every mutation must be rejected. When both the original command and ctools
fail, a comparison passes only if their return codes match. The runner itself
refuses Python optimization (`-O`), which disables assertions.

## Repository checks

```sh
python3 scripts/sync_release.py --check
python3 scripts/sync_architecture.py --check
python3 scripts/sync_attribution.py --check
pytest tests/repo
```

`python3 -m tests.repo.checks options --write` regenerates
[the option coverage table](../docs/OPTION_COVERAGE.md).

## Licensed fault-injection checks

These need a separate plugin built with a test-only source, which must never go
into `build/` or a release. Point `CTOOLS_TEST_PLUGIN_DIR` at its folder and run
the do-file from the repository root in Stata.

| Checks | Build the plugin with | Then run, with |
|---|---|---|
| Break during HDFE | `python3 tests/harness/hdfe_cancel_plugin.py --output temp/cancel/ctools_plugin.c` in place of `src/ctools_plugin.c` | `tests/stata/lib/manual/hdfe_cancel.do`, `CTOOLS_TEST_CANCEL_PLUGIN=1` |
| Interpolation, split and range-join rollback | a serial build including `tests/c/support/publication_fault.h` after the normal headers of `cinterpolate_impl.c`, `csplit_impl.c`, `crangejoin_impl.c` | `tests/stata/lib/manual/newcommands_publication.do`, `CTOOLS_TEST_PUBLICATION_PLUGIN=1` |
| `cdestring` staged outputs | the same header in `cdestring_impl.c` | `tests/stata/lib/manual/destring_publication.do`, same variable |
| `cencode`/`cdecode` rollback | the same header in `cencode_impl.c`, `cdecode_impl.c` | `tests/stata/lib/manual/labels_publication.do`, same variable |

Malformed Parquet files need no special plugin: generate a corpus with

```sh
python3 -c "from pathlib import Path; from tests.harness.parquet_native_fixtures import corpus; corpus(Path('temp/parquet-corpus'))"
```

set `CTOOLS_PARQUET_CORPUS` to its absolute path and run
`tests/stata/lib/manual/parquet_malformed.do`.


## Documentation checks

After editing documentation, run:

```sh
pytest tests/repo -k docs                                    # no Stata needed
pytest tests/test_examples.py tests/stata/commands/ctools/help_rendering.do
```

The first checks:

- links and headings within the repository, table widths, and that every
  command has a guide;
- help navigation, and directives that Stata would print as typed;
- that each help file documents every option its ado file accepts, with no
  abbreviation the ado file rejects;
- that files and functions named in the developer guides and in source comments
  exist;
- that guides copy no timings, and that generated pages and credits are current.

The second runs every example, except those marked as templates, and renders
every help page. No check can tell whether a description matches what a command
does: try the behavior in Stata.
