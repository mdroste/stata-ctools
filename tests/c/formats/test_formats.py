"""File formats: import and export codecs, Parquet, .dta and output files (C, no Stata)."""

import json
import os
import platform
import struct
import subprocess
import tempfile
import zipfile
from pathlib import Path

from tests import ROOT
from tests.harness.fixtures import codec_fixtures, shapefiles
from tests.harness.fixtures import excel_fixtures as fixtures
from tests.harness.native import compile_native, harness, run_import_scan, run_test, unit
from tests.harness.parquet_native_fixtures import corpus


def test_cimport_options_native():
    run_import_scan("cimport_options")


def test_cimport_stream_native():
    run_import_scan("cimport_stream")


def test_io_formats_native():
    SOURCE = harness("io_formats.c")
    vendor = ROOT / "src/vendor"
    with tempfile.TemporaryDirectory(prefix="ctools-binary-asan-") as tmp:
        directory = Path(tmp)
        shapefiles(directory)
        codec_fixtures(directory)
        fixtures(directory)
        cfile = directory / "test.c"
        cfile.write_text(SOURCE)
        sources = [
            *sorted((vendor / "readstat").rglob("*.c")),
            *sorted((vendor / "zlib").glob("*.c")),
            *sorted((vendor / "libxls/src").glob("*.c")),
            *sorted((ROOT / "src/vendor/miniz").glob("*.c")),
            *sorted((ROOT / "src/vendor/libdeflate").rglob("*.c")),
            ROOT / "src/cexport/cexport_parse.c",
            *[
                ROOT / "src" / name
                for name in [
                    "cimport/cimport_xlsx.c",
                    "cimport/cimport_encoding.c",
                    "formats/xlsx_xml.c",
                    "formats/xlsx_zip.c",
                    "ctools_types.c",
                    "ctools_arena.c",
                    "ctools_threads.c",
                ]
            ],
        ]
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DHAVE_ZLIB=1",
            "-DSD_FASTMODE",
            "-D_GNU_SOURCE",
            "-D_DARWIN_C_SOURCE",
            "-pthread",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-I",
            str(ROOT / "src"),
            "-I",
            str(vendor / "readstat"),
            "-I",
            str(vendor / "zlib"),
            "-I",
            str(vendor / "libxls/include"),
            "-I",
            str(vendor / "libxls/include/libxls"),
        ]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-liconv"]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
                "-lm",
            ]
        binary = directory / "test"
        compile_native(
            [os.environ.get("CC", "cc"), *flags, str(cfile), *map(str, sources), "-o", str(binary)],
            check=True,
            provided=("formats/excel_address.c",),
        )
        subprocess.run(
            [str(binary), str(directory)],
            check=True,
            timeout=60,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )
        print("PASS binary codecs, truncation, and cache cleanup (ASan/UBSan)")


def test_io_parity_native():
    SOURCE = harness("io_parity.c")
    with tempfile.TemporaryDirectory(prefix="ctools-io-parity-") as directory:
        run_test(Path(directory), "io_parity", SOURCE, modules=("ctools_types.c",))


def test_io_performance_native():
    CRC = harness("io_perf_crc.c")
    XML = harness("io_perf_xml.c")
    CSV = harness("io_perf_csv.c")
    EXPORT = harness("io_perf_export.c")
    PIPELINE = harness("xlsx_pipeline.c")
    mac = platform.system() == "Darwin"
    vendor = ROOT / "src/vendor"
    with tempfile.TemporaryDirectory(prefix="ctools-io-performance-") as tmp:
        directory = Path(tmp)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fno-strict-aliasing",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-pthread",
            "-I",
            str(ROOT / "src"),
        ]
        flags += (
            [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
            ]
            if mac
            else [
                "-DSYSTEM=STUNIX",
                "-D_GNU_SOURCE",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
            ]
        )
        crc_sources = [
            vendor / "libdeflate/lib/crc32.c",
            vendor / "miniz/miniz.c",
            vendor / "libdeflate/lib/arm/cpu_features.c",
            vendor / "libdeflate/lib/x86/cpu_features.c",
        ]
        xml_sources = [
            *(
                ROOT / "src" / p
                for p in (
                    "ctools_types.c",
                    "ctools_arena.c",
                    "ctools_threads.c",
                    "formats/xlsx_xml.c",
                    "formats/xlsx_zip.c",
                )
            ),
            *sorted((vendor / "miniz").glob("*.c")),
            *sorted((vendor / "libdeflate").rglob("*.c")),
        ]
        csv_sources = [
            ROOT / "src" / p
            for p in (
                "ctools_types.c",
                "ctools_arena.c",
                "ctools_threads.c",
                "cimport/cimport_parse.c",
                "cimport/cimport_mmap.c",
                "cimport/cimport_encoding.c",
            )
        ]
        for name, source, modules in [
            ("crc", CRC, crc_sources),
            ("xml", XML, xml_sources),
            ("csv", CSV, csv_sources),
            ("export", EXPORT, []),
            ("pipeline", PIPELINE, [*xml_sources, ROOT / "src/ctools_hash.c"]),
        ]:
            cfile = directory / (name + ".c")
            cfile.write_text(source)
            binary = directory / name
            compile_native(
                [
                    os.environ.get("CC", "cc"),
                    *flags,
                    str(cfile),
                    *map(str, modules),
                    *(["-liconv"] if mac else ["-lm"]),
                    "-o",
                    str(binary),
                ],
                check=True,
                # The pipeline program includes excel_address.c itself; without
                # this the driver adds it again as a companion of xlsx_xml.c.
                provided=("formats/excel_address.c",) if name == "pipeline" else (),
            )
            subprocess.run(
                [str(binary)], check=True, env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"}
            )
            print("PASS I/O performance " + name + " (ASan/UBSan)", flush=True)


def test_xlsx_integrity_output_rollback_native():
    """XLSX ZIP and worksheet XML integrity, and output-file rollback."""

    def xlsx_fixtures(folder):
        for name, method in [
            ("valid.xlsx", zipfile.ZIP_DEFLATED),
            ("stored.xlsx", zipfile.ZIP_STORED),
        ]:
            with zipfile.ZipFile(
                folder / name, "w", compression=method, compresslevel=0
            ) as archive:
                archive.writestr("sheet.xml", b"<v>123</v>")
        original = (folder / "valid.xlsx").read_bytes()
        data = bytearray(original)
        data[data.index(b"<v>123") + 3] ^= 8
        (folder / "bitflip.xlsx").write_bytes(data)
        for name, field in [("crc.xlsx", 16), ("length.xlsx", 24)]:
            data = bytearray(original)
            offset = data.index(b"PK\x01\x02") + field
            struct.pack_into("<I", data, offset, struct.unpack_from("<I", data, offset)[0] + 1)
            (folder / name).write_bytes(data)

    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-integrity-") as tmp:
        directory = Path(tmp)
        xlsx_fixtures(directory)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-D_GNU_SOURCE",
            "-D_DARWIN_C_SOURCE",
            "-pthread",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip"]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
                "-lm",
            ]
        sources = [
            unit(directory, "xlsx_zip_integrity"),
            *[
                ROOT / "src" / p
                for p in [
                    "formats/xlsx_xml.c",
                    "ctools_types.c",
                    "ctools_arena.c",
                    "ctools_threads.c",
                ]
            ],
            *sorted((ROOT / "src/vendor/miniz").glob("*.c")),
            *sorted((ROOT / "src/vendor/libdeflate").rglob("*.c")),
        ]
        binary = directory / "xlsx"
        compile_native(
            [os.environ.get("CC", "cc"), *flags, *map(str, sources), "-o", str(binary)], check=True
        )
        subprocess.run(
            [str(binary), str(directory)],
            check=True,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )
        output = directory / "output"
        compile_native(
            [
                os.environ.get("CC", "cc"),
                *flags,
                str(unit(directory, "output_rollback")),
                "-o",
                str(output),
            ],
            check=True,
        )
        subprocess.run(
            [str(output), str(directory)],
            check=True,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )


def test_xlsx_text_match_growth_range_sum_native():
    """XLSX text nodes and export strings, cpsmatch workspace growth and
    crangestat prefix sums."""
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-match-range-") as tmp:
        directory = Path(tmp)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-D_GNU_SOURCE",
            "-D_DARWIN_C_SOURCE",
            "-pthread",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip"]
            libraries = []
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
            ]
            libraries = ["-lm"]
        programs = {
            "xml": "xlsx_text_nodes",
            "export": "xlsx_export_strings",
            "match_oom": "cpsmatch_kdirect_growth",
            "range": "crangestat_prefix_cancellation",
        }
        for name in ["xml", "export", "match_oom", "range"]:
            sources = [unit(directory, programs[name])]
            if name == "xml":
                sources += [
                    ROOT / "src" / p
                    for p in [
                        "formats/xlsx_xml.c",
                        "ctools_types.c",
                        "ctools_arena.c",
                        "ctools_threads.c",
                    ]
                ]
                sources += sorted((ROOT / "src/vendor/miniz").glob("*.c")) + sorted(
                    (ROOT / "src/vendor/libdeflate").rglob("*.c")
                )
            if name == "export":
                sources += [ROOT / "src/ctools_hash.c", ROOT / "src/ctools_arena.c"]
            binary = directory / name
            compile_native(
                [
                    os.environ.get("CC", "cc"),
                    *flags,
                    *map(str, sources),
                    *libraries,
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run(
                [str(binary)], check=True, env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"}
            )


def test_xls_edit_native():
    SOURCE = harness("xls_edit.c")
    vendor = ROOT / "src/vendor"
    with tempfile.TemporaryDirectory(prefix="ctools-xls-edit-") as tmp:
        directory = Path(tmp)
        source = directory / "test.c"
        source.write_text(SOURCE)
        binary = directory / "test"
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-I",
            str(ROOT / "src"),
            "-I",
            str(vendor / "libxls/include"),
            "-I",
            str(vendor / "libxls/include/libxls"),
            "-D_DARWIN_C_SOURCE",
            "-D_GNU_SOURCE",
        ]
        if platform.system() == "Darwin":
            flags += [
                "-DSYSTEM=APPLEMAC",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
                "-liconv",
            ]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
                "-lm",
            ]
        compile_native(
            [
                os.environ.get("CC", "cc"),
                *flags,
                str(source),
                *map(str, sorted((vendor / "libxls/src").glob("*.c"))),
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run(
            [str(binary), str(directory)],
            check=True,
            timeout=60,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )
        print(
            "PASS XLS long SST continuations, formulas, preserved OLE streams, record bounds (ASan/UBSan)"
        )


def test_xlsx_edit_native():
    SOURCE = harness("xlsx_edit.c")
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-edit-") as tmp:
        directory = Path(tmp)
        source = directory / "test.c"
        source.write_text(SOURCE)
        binary = directory / "test"
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-pthread",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
            ]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-D_GNU_SOURCE",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
                "-lm",
            ]
        compile_native(
            [
                os.environ.get("CC", "cc"),
                *flags,
                str(source),
                str(ROOT / "src/formats/xlsx_xml.c"),
                str(ROOT / "src/ctools_types.c"),
                str(ROOT / "src/ctools_hash.c"),
                # cexport_xlsx.c compresses with miniz and checksums with
                # libdeflate; the macOS link hides their absence.
                *map(str, sorted((ROOT / "src/vendor/miniz").glob("*.c"))),
                *map(str, sorted((ROOT / "src/vendor/libdeflate").rglob("*.c"))),
                "-o",
                str(binary),
            ],
            check=True,
            provided=("formats/excel_address.c",),
        )
        subprocess.run(
            [str(binary)],
            check=True,
            timeout=60,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )
        print(
            "PASS XLSX edits preserve styles/formulas/XML, namespaces, truncated tags (ASan/UBSan)"
        )


def test_xlsx_strl_native():
    SOURCE = harness("xlsx_strl.c")
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-strl-") as tmp:
        directory = Path(tmp)
        source = directory / "test.c"
        source.write_text(SOURCE)
        binary = directory / "test"
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-DSD_FASTMODE",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fsanitize=address,undefined",
            "-fno-omit-frame-pointer",
            "-pthread",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
            ]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-D_GNU_SOURCE",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
                "-lm",
            ]
        modules = ["ctools_data_io.c", "ctools_types.c", "ctools_arena.c", "ctools_threads.c"]
        compile_native(
            [
                os.environ.get("CC", "cc"),
                *flags,
                str(source),
                *[str(ROOT / "src" / name) for name in modules],
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run(
            [str(binary)],
            check=True,
            timeout=60,
            env={**os.environ, "UBSAN_OPTIONS": "halt_on_error=1"},
        )
        print(
            "PASS XLSX long text, filtering, SPI failures, binary rejection, UTF-16 limit (ASan/UBSan)"
        )


PARQUET_READ_MODULES=('vendor/libdeflate/lib/deflate_decompress.c','vendor/libdeflate/lib/crc32.c',
         'vendor/libdeflate/lib/utils.c','vendor/libdeflate/lib/x86/cpu_features.c',
         'vendor/libdeflate/lib/arm/cpu_features.c')


def parquet_paths_source(folder):
    body=(ROOT/'tests/c/formats/parquet_paths.c').read_text(encoding='utf-8')
    body=body.replace('#include "../support/parquet_alloc.h"',
        '#include "'+(ROOT/'tests/c/support/parquet_alloc.h').as_posix()+'"')
    return ('#define PARQUET_FIXTURES "'+folder.as_posix()+'"\n'+
            '#define PARQUET_CASES "'+(folder/'cases.h').as_posix()+'"\n'+body)


def test_parquet_paths_native():
    """Complete native Parquet parser/decoder corpus and failure injection.

    Reads complete Parquet files from the repository writer and checked-in independent
    producers. It checks exact cells, row ranges, codecs, v1/v2 pages, dictionaries/nulls,
    malformed metadata and page bodies, allocation faults, cleanup and a bounded byte-
    mutation/truncation corpus.
    """
    with tempfile.TemporaryDirectory(prefix='ctools-parquet-paths-') as tmp:
        folder=corpus(Path(tmp)/'corpus')
        run_test(Path(tmp),'parquet_paths',parquet_paths_source(folder),modules=PARQUET_READ_MODULES)


PARQUET_WRITE_MODULES = ('vendor/libdeflate/lib/deflate_decompress.c', 'vendor/libdeflate/lib/crc32.c',
           'vendor/libdeflate/lib/utils.c', 'vendor/libdeflate/lib/x86/cpu_features.c',
           'vendor/libdeflate/lib/arm/cpu_features.c', 'vendor/miniz/miniz.c',
           'vendor/miniz/miniz_tdef.c', 'vendor/miniz/miniz_tinfl.c')


def parquet_write_source(folder):
    body = (ROOT / 'tests/c/formats/parquet_write.c').read_text(encoding='utf-8')
    return '#define PQW_TEST_DIR "' + folder.as_posix() + '"\n' + body


def test_parquet_write_native():
    """cexport parquet's writer: encoders and whole files read back by the reader.

    Checks cexport parquet's writer: its RLE, definition-level, Snappy and Gzip encoders against
    the reader's decoders, and whole files (every column type, nulls, several row groups,
    dictionary pages and the fallback past 1 MiB, each codec) read back by the same reader, with
    identical bytes at 1 and 4 threads. the cexport_parquet case of
    tests/stata/commands/cexport/ reads the files back with cimport parquet, StataNow's import
    parquet and csql. The Linux runner selects ASan/UBSan; CTOOLS_SANITIZERS can select an
    explicitly supported sanitizer combination. Check that the sanitizer runtime is active; a
    compiler can accept the flag without it.
    """
    with tempfile.TemporaryDirectory(prefix='ctools-parquet-write-') as tmp:
        run_test(Path(tmp), 'parquet_write', parquet_write_source(Path(tmp)), modules=PARQUET_WRITE_MODULES, openmp=True)


def test_dta_keeps_target_on_failure_native():
    """The dataset writer preserves an existing target after a producer fails."""
    with tempfile.TemporaryDirectory(prefix="ctools-dta-transaction-") as tmp:
        run_test(Path(tmp), "dta_keeps_target_on_failure",
                 (ROOT / "tests/c/formats/dta_keeps_target_on_failure.c").read_text())


def test_encoding_and_schema_bounds_native():
    """Encoding, schema bounds, and host-thread SPI checks."""
    # Give the unused plugin entry point internal linkage so MinGW can discard
    # it; exercise the production read_strl helper without linking a plugin.
    exporter = (ROOT / "src/io/parquet_export.c").read_text()
    exporter = exporter.replace('#include "cparquet.h"', '#include "io/cparquet.h"')
    exporter = exporter.replace('#include "parquet_write.h"', '#include "io/parquet_write.h"')
    exporter = exporter.replace("ST_retcode cparquet_write(", "static ST_retcode unused_cparquet_write(")
    source = (ROOT / "tests/c/formats/encoding_and_schema_bounds.c").read_text()
    source = source.replace('#include "io/parquet_export.c"', exporter)
    # Execute the real ZIP completion branches under controlled close errors.
    # The rest of the encoder is covered by end-to-end workbook roundtrips.
    xlsx = (ROOT / "src/cexport/cexport_xlsx.c").read_text()
    close_new = xlsx[xlsx.index("    /* Finalize ZIP */"):xlsx.index("/* ============================================================================", xlsx.index("    /* Finalize ZIP */"))]
    close_new = close_new[:close_new.rindex("}")]
    edit = (ROOT / "src/cexport/cexport_xlsx_edit.inc").read_text()
    start = edit.index("  if (out.m_pState && !mz_zip_writer_end")
    close_edit = edit[start:edit.index("  if (in.m_pState)", start)]
    zip_harness = r"""
typedef struct { int m_pState; } mock_zip;
typedef struct { char error_message[512]; } mock_context;
static int close_ok, finalize_ok, close_calls;
static int mz_zip_writer_end(mock_zip *zip) { zip->m_pState=0; close_calls++; return close_ok; }
static int mz_zip_writer_finalize_archive(mock_zip *zip) { (void)zip; return finalize_ok; }
static int complete_new(mock_context *ctx) {
    mock_zip zip = {1};
""" + close_new + r"""
}
static int complete_edit(mock_context *ctx, int rc) {
    mock_zip out = {1};
""" + close_edit + r"""
    return rc;
}
static void zip_close_failures(void) {
    mock_context ctx = {{0}};
    finalize_ok=1; close_ok=0; close_calls=0;
    assert(complete_new(&ctx)==603 && close_calls==1);
    assert(strstr(ctx.error_message,"close"));
    assert(complete_edit(&ctx,0)==603 && close_calls==2);
    assert(complete_edit(&ctx,920)==920 && close_calls==3);
    close_ok=1;
    assert(complete_new(&ctx)==0 && complete_edit(&ctx,0)==0);
    finalize_ok=0; close_calls=0;
    assert(complete_new(&ctx)==603 && close_calls==1);
}
"""
    source = source.replace("int main(void)", zip_harness + "\nint main(void)")
    source = source.replace("    strl_host_thread();", "    zip_close_failures();\n    strl_host_thread();")
    with tempfile.TemporaryDirectory(prefix="ctools-encoding-schema-") as tmp:
        source = "#define SCHEMA_DTA_PATH " + json.dumps((Path(tmp) / "damaged.dta").as_posix()) + "\n" + source
        run_test(Path(tmp), "encoding_and_schema_bounds", source, openmp=True)
