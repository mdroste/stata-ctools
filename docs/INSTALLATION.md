# Installation and building

## Compatibility and Requirements

ctools requires Stata 14.1 or later (plugin interface 3.0) on macOS 11 or later (Apple Silicon or Intel), Windows 10 or later (x86-64), or x86-64 Linux with glibc 2.17 or later (RHEL/CentOS 7 and newer). The OpenMP runtime is built into the plugin. See the [platform requirements](development/PLATFORMS.md) for details.

The plugin supports at most 2,147,483,647 (2^31−1) observations. On larger
datasets some commands use Stata's own; see
[observation limits](COMPATIBILITY.md#observation-limits).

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

`main` can be ahead of the latest release, and between releases its ado files can
be newer than its plugins. For exactly the latest release, use the ZIP, or type
`ctools, update` once ctools is installed.

### Updating an installation

`ctools, version` shows the versions of the installed ado files and plugin.

On Windows, restart Stata and run `ctools, update` before any other ctools
command. Windows cannot replace a loaded plugin. If installation is needed
and the plugin is loaded, the updater stops with error 498 before installing.

`ctools, update` installs the latest GitHub release if it is newer than the
installed ado version. Use `ctools, update force` to install that release
even over the same or a newer version. Restart Stata after installation.
If another version of `ctools.ado` still comes first on the ado-path, the
updater reports error 498 **after** installation. Run `which ctools, all`
and make sure Stata finds the new copy first.

When the new release has a package record, the updater tries to remove older
records from the same GitHub repository. Files listed in the new release
are kept. Other sources, such as SSC, can still appear in `ado dir`.
See [Upgrading](UPGRADING.md) for file cleanup and changes that affect existing do-files.

### Manual Installation

1. Download `ctools-<version>.zip` from [GitHub Releases](https://github.com/mdroste/stata-ctools/releases) and extract it.
2. In Stata, run `sysdir` to find your PERSONAL directory, or `adopath` to choose another directory already on the search path.
3. Copy the extracted files directly into that directory. The ado files, help files, and all four plugins belong together; there is no `build/` wrapper in the ZIP. Restart Stata if replacing an installed plugin.

Alternatively, run `net install ctools, from("/absolute/path/to/extracted/archive") replace`.
From a source checkout, verify the extracted package with
`python3 -m tests.repo.checks package /path/to/extracted/archive --integrity`.

GitHub Actions runs on `main`, `dev`, `develop` and pull requests to them keep the install ZIP in the `ctools-<version>` artifact; the
downloaded artifact is a ZIP that contains it. Pull-request builds have
unsigned Windows plugins and Mac plugins without Developer ID signing or
notarization.

A source checkout's `build/` is not necessarily consistent: a local build
replaces one of the four plugins, and the committed plugins can be older than the
ado files. After building from source, use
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

The loader returns error 9 if the plugin loads but its identity request
fails or its protocol is missing or differs from the one the ado-files
require. A difference in release numbers alone does not trigger this error.
Commands such as `cdecode` can fall back to Stata when the plugin is
unavailable. Reinstall the ado-files and plugins from the same release.

```stata
net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace
```

Restart Stata so it loads the new plugin. For a manual installation,
copy every file from one release ZIP.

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

Release packages include compiled plugins. To build from source, install the
[build tools for your platform](development/PLATFORMS.md#build-tools) and run
`make`. On a Mac, `make` stops when Homebrew's `libomp` targets a newer macOS
than 11; see [OpenMP on macOS](development/PLATFORMS.md#macos-runtime-build).

```bash
make              # Build for current platform
make all          # Build all platform plugins (requires every toolchain)
make package      # Build and stage an installable host-platform package
make check        # Check build dependencies
make clean        # Remove compiled files
```

See [docs/development/README.md](development/README.md) for additional information on ctools' architecture and core logic.
