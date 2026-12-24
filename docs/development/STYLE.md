# Maintained-code conventions

Use `.clang-format` for new or extracted first-party C modules and Ruff's
`pyproject.toml` settings for Python. Apply formatting only to code being worked
on; do not sweep unrelated numerical routines. Vendor code, the Stata SDK,
generated tables and pinned generator inputs are excluded.

Give a helper shared between files its module's prefix and declare it in a
private header. Use `*_init` and `*_free` for zero initialization and idempotent cleanup. State
who owns each allocation and whether indices refer to zero-based C columns,
zero-based permutations or one-based Stata columns/observations. Adapter functions must pass
error codes through unchanged and check the status of every SPI write.

When refactoring numerical code, keep the order of arithmetic, precision,
stopping rules, missing-value handling and method-specific inference. Document
the layout, the inputs modified and the scratch needs of each factorization or
solve function. Do not merge two algorithms because they look alike.


## Documentation

Write in active, direct, plain language. State what the command does before
explaining how it works. Keep caveats that affect results, precision, missing
values, recovery, or changed defaults next to the relevant option or example.

- Use sentence-case headings. Put `See also` last.
- Describe options with direct verbs: sets, creates, keeps, drops.
- State each default once in its option reference. Explain expected behavior
  only when it helps someone use the command.
- Format commands, options, variables, paths, and stored results as code.
- Use observations for dataset sizes, bytes for string limits, seconds for
  timings, and `×` for speedups. Distinguish MiB/GiB from MB/GB.
- Keep examples short. Provide one runnable example per command. Reset data
  between examples that change them. `tests/test_examples.py` runs every example:
  in a guide, each block fenced as `stata`; in a help file, each command shown
  after a period. An example that needs the reader's own files or variables is a
  template: say so in the text, fence it as `stata template`, or put
  `{* template}{...}` on the line before it in a help file. Fence syntax diagrams
  as `text`.
- Keep implementation details in development references and test tolerances
  in validation notes. Link to benchmark results instead of copying numbers.
- Edit generated attribution through `scripts/sync_attribution.py` and
  `config/attribution.json`. Keep required legal notices intact.
- Remove empty sections and repeated compatibility assurances.

### What belongs in `docs/`

Tracked files describe the current code, not its history. Git keeps old text.

- Do not add dated files, run logs, driver do-files, patches or build
  identities under `docs/`, or dated narrative to a page.
  `python3 -m tests.repo.checks docs` rejects such files.
- `docs/benchmarks/` holds only results that a script regenerates in place at a
  fixed path: `readme_profile/` (`benchmarks/profiles.do`, through
  `python3 benchmarks/bench.py refresh-profile`) and `hdfe_datasets_*.csv`
  (`python3 benchmarks/bench.py hdfe --write-doc`). A new entry needs such a
  script, a page that cites it, and its path in `docs_BENCHMARKS` in
  `tests/repo/checks.py`.
- Audits, experiments and investigations go in the untracked `reports/`, logs
  and generated data in `temp/`. Do not cite either from a tracked page or a
  code comment: a clean clone does not have them.
- When a measurement justifies a threshold, state the numbers that matter where
  the threshold is (a code comment, or the page here that covers the code) and
  name the script in `benchmarks/` or `tests/` that reproduces them. The full
  story goes in the commit message.

### Command guides

Start with a one-sentence purpose and a runnable example. Follow with syntax,
common options, important differences, results or prediction, and advanced
methods. Simple commands need fewer sections. Use the help file for the full
option reference; link to detailed explanations shared across commands.

### Stata help

Use the common navigation entries: Syntax, Description, Options, Remarks,
Examples, Stored results, and Acknowledgments, where applicable. Add direct
links to long methods and inference sections. Put the command description
before the generated credit paragraph.

### Shared options

- `threads(#)`: maximum threads; `0` uses the ctools setting.
- `snapshot`: use `preserve` to protect the original dataset.
- `fast`: skip data recovery after an error or Break.
- `verbose`: display a timing breakdown, except where an estimator uses a
  numbered reporting level.

Check each command's implementation before applying shared wording. Support
and recovery behavior vary by command and file format.
