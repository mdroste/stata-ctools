# Testing and packaging releases

[Developer guide](README.md) · [Style](STYLE.md)

- [Tests and installation packages](#tests-and-installation-packages)
- [Publish a release](#publish-a-release)
- [Repository conventions](#repository-conventions)

## Tests and installation packages

Follow the [test instructions](../../tests/README.md) to check ctools.
For timing comparisons, follow the [benchmark instructions](../performance/README.md).

### Create an installation package

`make package` prepares installation files for the current platform. The package
checker verifies that the required plugins and ado helpers are present.
Continuous integration (CI) builds packages for all four platforms and checks
the C code and required libraries. Windows plugins also need a valid signature
and timestamp, and both Mac plugins verified Developer ID signatures and
notarization; see [Windows signing](WINDOWS_SIGNING.md) and
[macOS signing](MACOS_SIGNING.md) for the credentials and GitHub configuration.
CI needs no self-hosted runners. Licensed Stata tests run separately from this
workflow.

`scripts/archive_package.py` checks the file checksums and all four plugins,
then creates `ctools-<version>.zip` using `config/release.json`. The ZIP's files
can be copied directly into a directory on Stata's ado-path. It contains the
files listed in the package, installation metadata and `BUILD_INFO.json`, which
records the version, date, source revision and file checksums.

CI saves the ZIP as a downloadable workflow artifact. Publishing a GitHub Release
starts a build that attaches the ZIP after checks pass. To update plugins in
`main/build`, run **Build Plugins** manually on `main` and select
**publish_plugins**, which is off by default. That update requires successful
package checks and `main` to still point to the commit that was built. Pushes to
`main`, `dev` and `develop`, and pull requests to them, run CI without creating
releases or committing plugins.

## Publish a release

Users get the plugins that are committed in `build/`, not those in the ZIP:
`ctools, update` installs from `build/` at the latest release's tag, and
`net install` from `build/` on `main`. The tag must therefore be on a commit
that already holds the new plugins.

Before you start, request every external link in the documentation once and fix
the dead ones; the automatic checks cover links within the repository only.

1. Edit `config/release.json`. Raise `protocol` if an ado-to-plugin argument or
   result format has changed since the last release. Run
   `python3 scripts/sync_release.py`, commit the regenerated files and merge to
   `main`. Add the changes that affect existing do-files to
   [Upgrading](../UPGRADING.md).
2. Run **Build Plugins** on `main` with **publish_plugins** selected. Do this
   soon after the merge: until its "Update compiled plugins" commit lands,
   `net install` from `main` combines the new ado files with the old plugins,
   and if the protocol has changed every command stops with error 9.
3. Pull that commit and run the Stata tests with its plugins.
4. Publish the GitHub Release with the tag `v<version>` on that commit. The tag
   must match `config/release.json` exactly, including the `v`: without it the
   signing jobs do not run and no ZIP is attached.
5. Merge `main` back into `dev`.

## Repository conventions

Build from the repository root with `make`. `make check` checks dependencies;
`make clean` removes compiled files.

Edit Stata ado and help files in `build/`, the directory used for installation.
Shared ado helpers are the exception: edit them in `src/ado/` and run
`scripts/sync_release.py`, which inlines them into `build/` (see
[Shared ado helpers](ADDING_COMMANDS.md#shared-ado-helpers-and-error-handling)).
ctools' C commands live in `src/<command>/`; shared fixed-effects and file-format
code lives in `src/hdfe/`, `src/formats/` and `src/io/`. Bundled libraries live
in `src/vendor/`, with compiler settings applied only to those libraries. Keep
Stata's SDK files `src/stplugin.c/h` unchanged.

Set the release version, date, minimum Stata version and ado/plugin protocol in
`config/release.json`. Run `python3 scripts/sync_release.py`, then run it with `--check`. Commit the
updated package files together. The script also copies `LICENSE` and
`docs/licenses/THIRD_PARTY_NOTICES` into `build/` and writes both texts into
the Licenses section of `build/ctools.sthlp`. After `net install`, use
`help ctools##licenses` to read them. The release ZIP also includes both plain
files with checksums. They take no entries in `ctools.pkg`.
`pytest tests/repo` checks that the notices include every
`src/vendor/*/LICENSE` or `COPYING`. Rebuild the plugin to update its
embedded version.

Keep tracked documentation about current behavior. See
[what belongs in `docs/`](STYLE.md#what-belongs-in-docs) for reports, benchmark
results and the evidence behind thresholds.
