# Developer guide

ctools wraps Stata commands around a shared C plugin. Start with the platform
instructions to build it, then use the references below for the code you are
changing.

| Task | Reference |
| --- | --- |
| Build for a supported platform | [Platform requirements](PLATFORMS.md) |
| Add a command or change an ado wrapper | [Adding and maintaining commands](ADDING_COMMANDS.md) |
| Load data, allocate memory, sort, or use threads | [Runtime and shared APIs](RUNTIME.md) |
| Restore data after an error or Break | [Recovery](RECOVERY.md) |
| Change estimation or bootstrap code | [Regression internals](REGRESSION.md) |
| Change a command-specific implementation | [Command internals](COMMANDS.md) |
| Write `.dta` output | [DTA writer](DTA_WRITER.md) |
| Understand data-transfer scheduling | [Data transfer](DATA_TRANSFER_TILES.md) |
| Measure a change | [Performance development](PERFORMANCE.md) |
| Run tests and build an installation package | [Tests](../../tests/README.md) and [release procedures](RELEASING.md) |
| Update documentation | [Documentation style](STYLE.md#documentation) |

## Repository layout

- `src/<command>/`: command implementations.
- `src/hdfe/`, `src/formats/`, and `src/io/`: shared estimation and file code.
- `src/ado/`: shared ado helpers, inlined by `scripts/sync_release.py`.
- `build/`: public ado files, help files, and installable plugins.
- `tests/`: Stata, native C, and repository checks.
- `benchmarks/`: reproducible timing workloads.
- `src/vendor/`: bundled libraries.
- `config/`: release identity and the reference versions of the original commands.
- `scripts/`: build, packaging and the generators of copied files.
- `tools/generation/`: generators of the tables in `src/`, with their inputs.
- `docs/`: user and developer documentation.

See the generated [command inventory](COMMAND_INVENTORY.md) for the plugin's
entry points.
Follow [code and documentation style](STYLE.md) when editing maintained files.

## Release references

- [macOS signing and notarization](MACOS_SIGNING.md)
- [Windows signing](WINDOWS_SIGNING.md)
- [Reference versions and attribution](../ATTRIBUTION.md)
- [Published benchmark workflow](../performance/README.md)
