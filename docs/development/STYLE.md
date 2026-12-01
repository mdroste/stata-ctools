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
- Keep examples short. Provide one runnable example per command; label
  placeholders as templates. Reset data between examples that change them.
- Keep implementation details in development references and test tolerances
  in validation notes. Link to benchmark results instead of copying numbers.
- Edit generated attribution through `scripts/sync_attribution.py` and
  `config/attribution.json`. Keep required legal notices intact.
- Remove empty sections and repeated compatibility assurances.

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
