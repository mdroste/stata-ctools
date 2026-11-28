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
