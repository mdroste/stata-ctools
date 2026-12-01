# Installation and building

## Compatibility and Requirements

ctools requires Stata 14.1 or later (plugin interface 3.0) on macOS 11 or later (Apple Silicon or Intel), Windows 10 or later (x86-64), or x86-64 Linux with glibc 2.17 or later (RHEL/CentOS 7 and newer). The OpenMP runtime is built into the plugin. See the [platform requirements](development/PLATFORMS.md) for details.

The plugin supports at most 2,147,483,647 (2^31−1) observations. Some commands,
including `ctsfill`, fall back to Stata on larger datasets; see each command's
limits.

`csql` also requires a DuckDB shared library; `csql, install` downloads it.
Its Linux requirements are higher than the plugin's baseline. See
[DuckDB requirements](development/PLATFORMS.md#duckdb-for-csql).


## Installation

Choose an installation source:

| Source | Contents | How to install |
| --- | --- | --- |
| GitHub release | A tagged release | Download its ZIP from [Releases](https://github.com/mdroste/stata-ctools/releases); see manual installation below. |
| GitHub `main` | The current development build | Run the `net install` command below. |
| SSC | The version published on SSC | Run `ssc install ctools, replace`. |

### From GitHub main

```stata
net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace
```

### Updating an installation

`ctools, update` installs the latest GitHub release if it is newer than the
installed version; `ctools, update force` installs it even when the installed
version is the same or newer. After installing a release, `ctools, update`
uninstalls earlier ctools installs from GitHub, so `ado dir` lists ctools once;
files that the new release also contains are kept.

Restart Stata after replacing a loaded plugin. Earlier ctools releases installed
their own `cipolate.ado` and `cipolate.sthlp`; the command is now `cinterpolate`.
See [Upgrading](UPGRADING.md) for file cleanup and changes that affect existing do-files.

### Manual Installation

1. Download `ctools-<version>.zip` from [GitHub Releases](https://github.com/mdroste/stata-ctools/releases) and extract it.
2. In Stata, run `sysdir` to find your PERSONAL directory, or `adopath` to choose another directory already on the search path.
3. Copy the extracted files directly into that directory. The ado files, help files, and all four plugins belong together; there is no `build/` wrapper in the ZIP. Restart Stata if replacing an installed plugin.

Alternatively, run `net install ctools, from("/absolute/path/to/extracted/archive") replace`.
From a source checkout, verify the extracted package with
`python3 -m tests.repo.checks package /path/to/extracted/archive --integrity`.

GitHub Actions runs, including those for development branches and pull
requests, keep the install ZIP in the `ctools-<version>` artifact; the
downloaded artifact is a ZIP that contains it. Pull-request builds have
unsigned Windows plugins and Mac plugins without Developer ID signing or
notarization.

A source checkout's `build/` is not necessarily an installable distribution: it
may contain only the locally compiled binary. After building from source, use
`make package BUILD_REVISION=<revision> PACKAGE_DIR=dist/ctools-<revision>` to
produce a complete package for the host platform. Install from that staged
directory. `BUILD_INFO.json` in that directory records the version, date,
source revision, and file checksums. Full release
packages contain all four platform plugins, including the signed Windows plugin
and Developer ID signed, notarized Mac plugins. Mac plugins use Apple's online
notarization tickets; first use may require internet access. See
[macOS signing](development/MACOS_SIGNING.md) for verification and setup details.


### DuckDB for csql

`csql` needs the DuckDB library, which is not in the package. In Stata, `csql, install` downloads the pinned release (DuckDB 2.0.1, about 20 MB) from GitHub, checks its SHA-256 checksum and saves it in PLUS. Offline, download `duckdb-shared-libs-<platform>.tar.gz` from [DuckDB's release](https://github.com/duckdb/duckdb/releases/tag/v2.0.1) and type `csql, install from(<folder>)`. See [csql](commands/csql.md#installing-duckdb).

## Troubleshooting

### The plugin does not match the installed ado files

Each ctools command checks that the plugin and the ado-files come from
compatible releases. If they do not, the command exits before changing
anything, with an error that names both and asks you to reinstall:

```stata
net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace
```

Then restart Stata: a plugin stays loaded until Stata exits, so a reinstall in a
running session does not replace it. After a manual installation, copy every file
from one release ZIP. A plugin from an old release shows no protocol version
in that error.

### The plugin cannot be loaded

The error lists the plugin ctools selected, Stata's `c(os)` and `c(machine_type)`,
the path `findfile` found (or that the file is missing), and then the message from
Stata's plugin loader; the command exits with the loader's return code.

- **File not found:** reinstall ctools. A manual installation must include all four
  `ctools_*.plugin` files in the same directory as the ado files.
- **Linux:** the plugin needs x86-64 and glibc 2.17 or later (`ldd --version`); its
  OpenMP runtime is linked in, so no `libgomp` is required. A message such as
  ``version `GLIBC_2.xx' not found`` names the missing piece; `ldd -r` on the plugin
  path from the error lists every unresolved library and symbol.
- **macOS:** release plugins are signed with a Developer ID and notarized, and the
  first load may need internet access to check the notarization ticket. A plugin
  built locally, or one Gatekeeper has quarantined, can fail with a code-signature
  or "not valid mach-o file" message. `codesign --verify --verbose` on the plugin
  path checks the signature; reinstall from the release rather than overriding
  Gatekeeper for a file of unknown origin.
- **Windows:** the release plugin carries an Authenticode signature (see the file's
  Properties, Digital Signatures). SmartScreen does not screen plugins that Stata
  loads, but endpoint-security software can block a DLL; ask your administrator to
  allow the signed plugin.

## Building from Source Files

`ctools, version` reports version information for the installed ado files and plugin.


Release packages include compiled plugins. To build from source, follow
the [platform instructions](development/PLATFORMS.md).

```bash
make              # Build for current platform
make all          # Build all platform plugins (requires every toolchain)
make package      # Build and stage an installable host-platform package
make check        # Check build dependencies
make clean        # Remove compiled files
```

See [docs/development/README.md](development/README.md) for additional information on ctools' architecture and core logic.
