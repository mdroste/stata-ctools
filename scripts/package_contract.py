"""Shared package invariants for staging and validation."""

from pathlib import Path
import hashlib
import json
import re

NET_INSTALL_MAX_FILES = 100
# net's platform names for each plugin (help usersite). A "g <name> <file>" line
# installs the file only on that platform. GUI and console Stata for Mac have
# their own names. Stata 14 for Windows is WIN64A, later versions are WIN64.
# Before Stata 17, Stata for Linux with libpng 1.6 was the separate LINUX64P,
# which has not always accepted LINUX64 lines. Without its name a Stata
# installs no plugin and net reports no error.
NET_PLATFORMS = {
    "mac_arm": ("MACARM64", "OSX.ARM64"),
    "mac_x86": ("MACINTEL64", "OSX.X8664"),
    "windows": ("WIN64", "WIN64A"),
    "linux": ("LINUX64", "LINUX64P"),
}
# The release ZIP also carries these plain texts. net install gets both via ctools.sthlp.
ARCHIVE_FILES = ("LICENSE", "THIRD_PARTY_NOTICES")


def manifest_files(lines):
    """The (net platform, file) pairs of a manifest's f and g lines; f lines have platform None."""
    files = []
    for line in lines:
        if line.startswith("f "):
            files.append((None, line[2:].strip()))
        elif line.startswith("g "):
            platform, name = line[2:].split(maxsplit=1)
            files.append((platform, name.strip()))
    return files


def installed_count(files):
    """The most files net install counts on any one platform. Lines for other
    platforms do not count; all of a platform's names are taken to match."""
    shared = sum(platform is None for platform, _ in files)
    return shared + max(
        sum(platform in names for platform, _ in files) for names in NET_PLATFORMS.values()
    )


def check_package(directory, metadata_only=False, integrity=False):
    files = manifest_files((directory / "ctools.pkg").read_text().splitlines())
    entries = list(dict.fromkeys(name for _, name in files))
    errors = []
    platforms = set(NET_PLATFORMS)
    scope = [
        line.removeprefix("d Platforms: ").split()
        for line in (directory / "ctools.pkg").read_text().splitlines()
        if line.startswith("d Platforms: ")
    ]
    if scope:
        if len(scope) != 1 or not scope[0] or not set(scope[0]) <= platforms:
            errors.append("invalid explicit platform scope")
        else:
            platforms = set(scope[0])
    required_plugins = {f"ctools_{name}.plugin" for name in platforms}
    listed_plugins = {name for name in entries if name.endswith(".plugin")}
    for name in sorted(listed_plugins - required_plugins):
        errors.append(f"binary outside declared platform scope: {name}")
    for name in sorted(required_plugins - set(entries)):
        errors.append(f"platform binary not in manifest: {name}")
    for platform, name in files:
        if platform is None and name.endswith(".plugin"):
            errors.append(f"plugin on an f line, which installs it on every platform: {name}")
        if platform is not None and not name.endswith(".plugin"):
            errors.append(f"only plugins take platform lines: {name}")
    for target in sorted(platforms):
        name = f"ctools_{target}.plugin"
        named = {platform for platform, file in files if file == name and platform is not None}
        if name in listed_plugins and named != set(NET_PLATFORMS[target]):
            errors.append(f"{name}: g lines for {sorted(named)}, expected {sorted(NET_PLATFORMS[target])}")
    if "ctools.sthlp" not in entries:
        errors.append("package help with licenses missing from manifest")
    if len(files) != len(set(files)):
        errors.append("duplicate manifest entries")
    # net install stops with r(640) "package file too long" above this
    # (Stata 19.5; 1.3.2 first listed 107 files)
    count = installed_count(files)
    if count > NET_INSTALL_MAX_FILES:
        errors.append(f"{count} files for one platform in the manifest; net install takes at most "
                      f"{NET_INSTALL_MAX_FILES}: fold a helper into its only caller")
    inventory = {p.name for p in directory.iterdir() if p.suffix in {".ado", ".sthlp"}}
    for name in sorted(inventory - set(entries)):
        errors.append(f"not in manifest: {name}")
    for name in [*entries, "stata.toc", *ARCHIVE_FILES]:
        if metadata_only and name.endswith(".plugin"):
            continue
        if not (directory / name).is_file():
            errors.append(f"missing package file: {name}")
    if integrity:
        if metadata_only:
            errors.append('integrity validation cannot skip binary payloads')
        try:
            info = json.loads((directory / 'BUILD_INFO.json').read_text())
            hashes = info['sha256']
            expected = set(entries) | {'ctools.pkg', 'stata.toc', *ARCHIVE_FILES}
            if not isinstance(hashes, dict) or set(hashes) != expected:
                errors.append('checksum inventory does not match package manifest')
            if set(info['platforms']) != platforms or len(info['platforms']) != len(platforms):
                errors.append('checksum platform scope does not match package manifest')
            if not isinstance(info['revision'], str) or not info['revision']:
                errors.append('missing build revision')
            if isinstance(hashes, dict):
                for name, digest in hashes.items():
                    if Path(name).name != name or not isinstance(digest, str) or not re.fullmatch(r'[0-9a-f]{64}', digest):
                        errors.append(f'invalid checksum entry: {name}')
                    elif not (directory / name).is_file():
                        errors.append(f'missing checksummed file: {name}')
                    else:
                        with (directory / name).open('rb') as payload:
                            hasher = hashlib.sha256()
                            for chunk in iter(lambda: payload.read(1024 * 1024), b''):
                                hasher.update(chunk)
                            actual = hasher.hexdigest()
                        if actual != digest:
                            errors.append(f'checksum mismatch: {name}')
        except (OSError, ValueError, KeyError, TypeError) as error:
            errors.append(f'invalid or missing BUILD_INFO.json: {error}')
    return errors
