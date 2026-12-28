# Platform requirements

The distribution plugins use Stata's 3.0 plugin interface and require Stata 14.1 or later. Stata's plugin API limits observations to 2^31−1.

| Plugin | CPU baseline | OS/runtime baseline | External dependencies |
|---|---|---|---|
| macOS ARM | Apple Silicon (M1) | macOS 11 | System Accelerate; static LLVM OpenMP bundled |
| macOS Intel | x86-64, without AVX2/FMA requirements | macOS 11 | System Accelerate; static LLVM OpenMP bundled |
| Linux | x86-64, without AVX2/FMA requirements | glibc 2.17 (manylinux2014, as on RHEL/CentOS 7) or newer | glibc only; static LLVM OpenMP bundled (no `libgomp`) |
| Windows | x86-64, without AVX2/FMA requirements | Windows 10 or newer | System DLLs; GCC/OpenMP/winpthreads linked statically |

The minimum versions above are build requirements. CI checks the binary format, target architecture, linked libraries and deployment settings. Each plugin must export exactly the two Stata entry points, `stata_call` and `pginit`. Release candidates must also be tested in Stata on the minimum supported systems. Custom builds using OpenBLAS or a dynamic llvm-mingw OpenMP runtime must supply those dependencies.

## Build tools

`make` builds the plugin for the platform it runs on. It first runs
`scripts/sync_release.py`, which can change tracked files in `build/` and
`src/ctools_version.h`. `make check` reports missing tools.

| Platform | Install |
|---|---|
| macOS | Xcode command-line tools and Python 3.9 or later. For OpenMP, the runtime built [below](#macos-runtime-build), which also needs CMake and Python 3.12 or later. |
| Linux | `gcc`, `make` and `python3`. `make linux-docker` needs only Docker and Python, and builds the plugin that is distributed. |
| Windows | [MSYS2](https://www.msys2.org) with `pacman -S make mingw-w64-x86_64-gcc mingw-w64-x86_64-libgomp mingw-w64-x86_64-winpthreads-git mingw-w64-x86_64-python` |

On Windows, run `make windows` in an MSYS2 MINGW64 shell, or from PowerShell:

```powershell
$env:MSYSTEM='MINGW64'
& C:\msys64\usr\bin\bash.exe -lc "cd /c/path/to/stata-ctools && make windows"
```

## macOS runtime build

When Homebrew's OpenMP archive targets a newer macOS than 11, `make` stops with
`deployment target must be macOS 11.0 or earlier`. Build the pinned LLVM runtime with the same deployment target (Python 3.12+, CMake, and a C/C++ compiler are needed):

```bash
python3 scripts/build_macos_openmp.py arm64 /tmp/ctools-libomp --work /tmp/ctools-llvm
make macos-arm LIBOMP_PREFIX=/tmp/ctools-libomp
python3 -m tests.repo.checks dependencies macos build/ctools_mac_arm.plugin --arch arm64
```

For Intel, substitute `x86_64` and `macos-intel`. The helper verifies source archive hashes and builds OpenMP 21.1.8 for macOS 11. Both Make targets check the archive's architecture and deployment version before linking. `make all` builds both architectures and takes the Intel archive from `LIBOMP_INTEL`. If the static OpenMP library is unavailable, the local build uses pthreads and does not link Homebrew's dynamic OpenMP library; `LIBOMP_PREFIX=/nonexistent` asks for that. Distribution CI builds the static runtime explicitly.

Linux distribution CI compiles inside the `quay.io/pypa/manylinux2014_x86_64` container (`make linux-docker`: CentOS 7's glibc 2.17 and devtoolset GCC) and disables optional OpenBLAS. `make linux-openmp` first builds the pinned LLVM OpenMP 21.1.8 runtime there as a static, position-independent archive (`scripts/build_linux_openmp.py`, cached by CI). The plugin links it in place of `libgomp`: GCC's `GOMP_*` calls resolve to libomp's GOMP layer inside the plugin, and the version script keeps the runtime's symbols local.

`python3 -m tests.repo.checks dependencies linux build/ctools_linux.plugin` rejects a plugin that:

- needs a symbol version newer than `GLIBC_2.17`;
- needs any `GOMP`/`OMP` symbol version or `libgomp.so.1`;
- does not link `libm.so.6`;
- is not an x86-64 ELF shared object, lacks either entry point or exports other symbols;
- has an undefined symbol bound to no library version;
- needs a shared library outside the allowed list, or one `ldd` cannot find.

`make linux-docker-load` loads the plugin with every symbol bound (`RTLD_NOW`) and a clean environment in manylinux2014, plain `centos:7` and `rockylinux:8`, and fails if `ldd` resolves an OpenMP runtime. A plugin built directly on a newer distribution (`make linux`, without `LIBOMP_LINUX`) links that host's `libgomp.so.1` and fails the dependency check. `USE_OPENBLAS=yes` enables detection for custom builds.

Windows distribution CI uses MSYS2 GCC; dependency validation rejects external compiler DLLs. MinGW's `exp()` and `log()` run on the x87 unit, so their last bit depends on the x87 precision control, and Stata's thread runs at 53-bit precision. The current winpthreads (under libgomp and the ctools thread pool) saves the creating thread's floating-point environment in `pthread_create` and restores it in the new thread, so every worker inherits Stata's precision and results do not depend on which thread computes them or on `threads()`. ctools does not set the precision itself: the `_fpreset()` fallback in `src/ctools_fpenv.c` is dropped by the `-flto` link and is not in the shipped plugin. A change of Windows toolchain or C runtime (for example a winpthreads that calls MinGW's `_fpreset()`, which selects 64 bits, at thread start) must keep the inheritance; `tests/stata/commands/cppmlhdfe/bootstrap.do` compares `draws(fast)` bootstrap results with `threads(1)` exactly.

macOS branch and release builds require Developer ID Application signing and
Apple notarization before packaging; see [macOS signing](MACOS_SIGNING.md) for
Apple credentials, GitHub environment configuration, and online ticket lookup.

Windows branch and release builds also require Azure Authenticode signing before
validation and packaging; see [Windows signing](WINDOWS_SIGNING.md) for the Azure
and GitHub environment configuration. Pull-request candidates remain unsigned.

## DuckDB for csql

`csql` loads the official DuckDB shared library at run time (`csql, install` downloads it); ctools does not link it. DuckDB 2.0.1's libraries need glibc 2.25 and `libstdc++` with `GLIBCXX_3.4.22` (GCC 6) or newer on Linux, above the plugin's glibc 2.17 baseline; macOS 11 on macOS, as the plugins do; and only system DLLs on Windows. A newer or older DuckDB (1.1 or later) can be used with `library()`.

## Worker and scratch limits

`threads(0)` uses the configured default; positive requests accept 1–256 workers and are clamped to the available CPUs and runtime limits. Without an override, the default cap is 16. See the [thread policy](RUNTIME.md#thread-count-management). `csample` limits workers to the number of groups, and `crangestat` allocates sorting scratch only for percentiles, the median and the interquartile range. These two commands, `ccollapse`'s percentiles, `cwinsor`'s sorts and `cfuzzyjoin match` cap concurrent sorting and shuffle work at a 256 MiB scratch target (`CTOOLS_WORKSPACE_BUDGET`, through `ctools_workspace_threads()`), and keep one worker when a single group needs more. The target does not cap the command's total memory.
