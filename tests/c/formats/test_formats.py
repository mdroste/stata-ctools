"""File formats: import and export codecs, Parquet, .dta and output files (C, no Stata)."""

import json
import struct
import tempfile
import zipfile
from pathlib import Path

from tests import ROOT
from tests.harness.fixtures import codec_fixtures, shapefiles
from tests.harness.fixtures import excel_fixtures as fixtures
from tests.harness.native import (SPI, SRC, UBSAN_HALT, build_and_run, compiler, harness, libm,
                                  memory_build, memory_run, release_ldflags, release_run, run_cleanup,
                                  replace_once, run_test, system, unit, xlsx_flags)
from tests.harness.parquet_native_fixtures import corpus

VENDOR = SRC / "vendor"
ZIP_CODECS = [*sorted((VENDOR / "miniz").glob("*.c")), *sorted((VENDOR / "libdeflate").rglob("*.c"))]


def asan(*extra, pthread=True):
    """-O1 -g under ASan and UBSan with src on the path; extra after the floating-point flags."""
    return ["-std=c11", "-O1", "-g", "-DSD_FASTMODE", "-fno-fast-math", "-ffp-contract=off", *extra,
            "-fsanitize=address,undefined", "-fno-omit-frame-pointer", *["-pthread"][: int(pthread)],
            "-I", str(SRC)]


def run_asan(directory, source, modules=(), *, flags, name="test", args=(), timeout=60, **compile_kw):
    """cc (CC) with the given flags; the program runs with UBSan halting."""
    build_and_run(directory, name, source, modules, flags=flags, cc=compiler("cc"), libs=(), args=args,
                  env=UBSAN_HALT, timeout=timeout, compile_kw=compile_kw)


def run_import_scan(name):
    """The CSV delimiter and bounded-scan programs with their common sanitizer recipe."""
    with tempfile.TemporaryDirectory(prefix="ctools-cimport-") as tmp:
        run_asan(tmp, unit(Path(tmp), name),
                 ["ctools_types.c", "ctools_arena.c", "ctools_threads.c", "cimport/cimport_parse.c",
                  "cimport/cimport_mmap.c", "cimport/cimport_encoding.c"],
                 flags=asan() + system() + libm(["-liconv"]))
    print(f"PASS {name} (ASan/UBSan)")


def test_cimport_options_native():
    run_import_scan("cimport_options")


def test_cimport_stream_native():
    run_import_scan("cimport_stream")


def test_io_formats_native():
    with tempfile.TemporaryDirectory(prefix="ctools-binary-asan-") as tmp:
        directory = Path(tmp)
        shapefiles(directory)
        codec_fixtures(directory)
        fixtures(directory)
        sources = [
            *sorted((VENDOR / "readstat").rglob("*.c")),
            *sorted((VENDOR / "zlib").glob("*.c")),
            *sorted((VENDOR / "libxls/src").glob("*.c")),
            *ZIP_CODECS,
            *(SRC / name for name in ["cexport/cexport_parse.c", "cimport/cimport_xlsx.c",
                                      "cimport/cimport_encoding.c", "formats/xlsx_xml.c",
                                      "formats/xlsx_zip.c", "ctools_types.c", "ctools_arena.c",
                                      "ctools_threads.c"]),
        ]
        flags = ["-std=c11", "-O1", "-g", "-DHAVE_ZLIB=1", "-DSD_FASTMODE", "-D_GNU_SOURCE",
                 "-D_DARWIN_C_SOURCE", "-pthread", "-fno-fast-math", "-ffp-contract=off",
                 "-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-I", str(SRC),
                 *(x for d in ("readstat", "zlib", "libxls/include", "libxls/include/libxls")
                   for x in ("-I", str(VENDOR / d))),
                 *system(gnu=False, lookup=False), *libm(["-liconv"])]
        run_asan(directory, harness("io_formats.c"), sources, flags=flags, args=[directory],
                 provided=("formats/excel_address.c",))
    print("PASS binary codecs, truncation, and cache cleanup (ASan/UBSan)")


def test_readstat_allocations_native():
    """SAS, SPSS and XPORT files written and read with each allocation failing once."""
    with tempfile.TemporaryDirectory(prefix="ctools-readstat-") as tmp:
        renamed = [f"-D{name}=test_{name}" for name in ("malloc", "calloc", "realloc")]
        run_asan(tmp, harness("readstat_allocations.c"),
                 [*sorted((VENDOR / "readstat").rglob("*.c")), *sorted((VENDOR / "zlib").glob("*.c")),
                  *sorted((VENDOR / "miniz").glob("*.c"))],
                 flags=[*asan("-DHAVE_ZLIB=1", "-D_GNU_SOURCE", "-D_DARWIN_C_SOURCE", *renamed),
                        "-I", str(VENDOR / "readstat"), "-I", str(VENDOR / "zlib"),
                        *system(gnu=False, lookup=False), *libm(["-liconv"])],
                 args=[tmp], timeout=600)
    print("PASS ReadStat allocation failures (ASan/UBSan)")


def test_io_parity_native():
    with tempfile.TemporaryDirectory(prefix="ctools-io-parity-") as directory:
        run_test(Path(directory), "io_parity", harness("io_parity.c"), modules=("ctools_types.c",))


def test_io_fast_paths_native():
    threads = ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"]
    xml_sources = [*threads, "formats/xlsx_xml.c", "formats/xlsx_zip.c", *ZIP_CODECS]
    with tempfile.TemporaryDirectory(prefix="ctools-io-performance-") as tmp:
        for name, program, modules in [
            ("crc", "io_perf_crc.c", [VENDOR / "libdeflate/lib/crc32.c", VENDOR / "miniz/miniz.c",
                                      VENDOR / "libdeflate/lib/arm/cpu_features.c",
                                      VENDOR / "libdeflate/lib/x86/cpu_features.c"]),
            ("xml", "io_perf_xml.c", xml_sources),
            ("csv", "io_perf_csv.c", [*threads, "cimport/cimport_parse.c", "cimport/cimport_mmap.c",
                                      "cimport/cimport_encoding.c"]),
            ("export", "io_perf_export.c", []),
            ("pipeline", "xlsx_pipeline.c", [*xml_sources, "ctools_hash.c"]),
        ]:
            # The pipeline program includes excel_address.c itself; without
            # this the driver adds it again as a companion of xlsx_xml.c.
            build_and_run(tmp, name, harness(program), modules, cc=compiler("cc"),
                          flags=asan("-fno-strict-aliasing") + system(), libs=libm(["-liconv"]),
                          compile_kw=dict(provided=("formats/excel_address.c",) if name == "pipeline" else ()),
                          env=UBSAN_HALT, timeout=600)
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
        with zipfile.ZipFile(folder / "slashes.xlsx", "w") as archive:
            for name in ("xl\\workbook.xml", "/xl/styles.xml", "xl\\both.xml", "xl/both.xml"):
                info = zipfile.ZipInfo("_")
                info.filename = name
                archive.writestr(info, b"<v>123</v>")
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
        flags = xlsx_flags() + libm([])
        run_asan(directory, unit(directory, "xlsx_zip_integrity"),
                 ["formats/xlsx_xml.c", "ctools_types.c", "ctools_arena.c", "ctools_threads.c", *ZIP_CODECS],
                 flags=flags, name="xlsx", args=[directory], timeout=600)
        run_asan(directory, unit(directory, "output_rollback"), flags=flags, name="output",
                 args=[directory], timeout=600)


def test_xlsx_text_nodes_export_strings_native():
    """XLSX text nodes and export strings."""
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-match-range-") as tmp:
        directory = Path(tmp)
        for name, program, modules in [
            ("xml", "xlsx_text_nodes",
             ["formats/xlsx_xml.c", "ctools_types.c", "ctools_arena.c", "ctools_threads.c", *ZIP_CODECS]),
            ("export", "xlsx_export_strings", ["ctools_hash.c", "ctools_arena.c"]),
        ]:
            build_and_run(directory, name, unit(directory, program), modules, flags=xlsx_flags(),
                          cc=compiler("cc"), env=UBSAN_HALT, timeout=600)


def test_xls_edit_native():
    flags = [*asan(pthread=False), "-I", str(VENDOR / "libxls/include"), "-I",
             str(VENDOR / "libxls/include/libxls"), "-D_DARWIN_C_SOURCE", "-D_GNU_SOURCE",
             *system(gnu=False), *libm(["-liconv"])]
    with tempfile.TemporaryDirectory(prefix="ctools-xls-edit-") as tmp:
        run_asan(tmp, harness("xls_edit.c"), sorted((VENDOR / "libxls/src").glob("*.c")), flags=flags,
                 args=[tmp])
    print("PASS XLS long SST continuations, formulas, preserved OLE streams, record bounds (ASan/UBSan)")


def test_xlsx_edit_native():
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-edit-") as tmp:
        # cexport_xlsx.c compresses with miniz and checksums with
        # libdeflate; the macOS link hides their absence.
        run_asan(tmp, harness("xlsx_edit.c"), ["formats/xlsx_xml.c", "ctools_types.c", "ctools_hash.c", *ZIP_CODECS],
                 flags=asan() + system() + libm(), provided=("formats/excel_address.c",))
    print("PASS XLSX edits preserve styles/formulas/XML, namespaces, truncated tags (ASan/UBSan)")


def test_xlsx_edit_failures_native():
    """An XLSX edit with every allocation of the editor failing in turn."""
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-edit-") as tmp:
        run_asan(tmp, harness("xlsx_edit_failures.c"),
                 ["formats/xlsx_xml.c", "ctools_types.c", "ctools_hash.c", "ctools_threads.c", *ZIP_CODECS],
                 flags=asan() + system() + libm(),
                 provided=("formats/excel_address.c",), args=[tmp])


def test_xlsx_strl_native():
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-strl-") as tmp:
        run_asan(tmp, harness("xlsx_strl.c"),
                 ["ctools_data_io.c", "ctools_types.c", "ctools_arena.c", "ctools_threads.c"],
                 flags=asan() + system() + libm())
    print("PASS XLSX long text, filtering, SPI failures, binary rejection, UTF-16 limit (ASan/UBSan)")


PARQUET_READ_MODULES=('vendor/libdeflate/lib/deflate_decompress.c','vendor/libdeflate/lib/crc32.c',
         'vendor/libdeflate/lib/utils.c','vendor/libdeflate/lib/x86/cpu_features.c',
         'vendor/libdeflate/lib/arm/cpu_features.c')


def parquet_paths_source(folder):
    return ('#define PARQUET_FIXTURES "'+folder.as_posix()+'"\n'+
            '#define PARQUET_CASES "'+(folder/'cases.h').as_posix()+'"\n'+harness('parquet_paths'))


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
    return '#define PQW_TEST_DIR "' + folder.as_posix() + '"\n' + harness('parquet_write')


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
        run_test(Path(tmp), "dta_keeps_target_on_failure", harness("dta_keeps_target_on_failure"))


def test_cappend_reader_native():
    """cappend's .dta record reader: every storage type and missing value, str#
    of full width, the schema's offsets, reads from four threads, a cut file."""
    with tempfile.TemporaryDirectory(prefix="ctools-cappend-reader-") as tmp:
        run_test(Path(tmp), "cappend_reader", harness("cappend_reader"))


def test_encoding_and_schema_bounds_native():
    """Encoding, schema bounds, and host-thread SPI checks."""
    # Give the unused plugin entry point internal linkage so MinGW can discard
    # it; exercise the production read_strl helper without linking a plugin.
    exporter = (ROOT / "src/io/parquet_export.c").read_text()
    exporter = replace_once(exporter, '#include "cparquet.h"', '#include "io/cparquet.h"')
    exporter = replace_once(exporter, '#include "parquet_write.h"', '#include "io/parquet_write.h"')
    exporter = replace_once(exporter, "ST_retcode cparquet_write(", "static ST_retcode unused_cparquet_write(")
    source = replace_once(harness("encoding_and_schema_bounds"), '#include "io/parquet_export.c"', exporter)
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
    source = replace_once(source, "int main(void)", zip_harness + "\nint main(void)")
    source = replace_once(source, "    strl_host_thread();", "    zip_close_failures();\n    strl_host_thread();")
    with tempfile.TemporaryDirectory(prefix="ctools-encoding-schema-") as tmp:
        source = "#define SCHEMA_DTA_PATH " + json.dumps((Path(tmp) / "damaged.dta").as_posix()) + "\n" + source
        run_test(Path(tmp), "encoding_and_schema_bounds", source, openmp=True)


def test_parquet_page_bounds_native():
    """Host errors and allocation failures propagate from the Parquet page decoder (release flags)."""
    with tempfile.TemporaryDirectory(prefix="ctools-command-failures-") as tmp:
        release_run(tmp, "parquet_page_bounds", unit(Path(tmp), "parquet_page_bounds"), libs=release_ldflags())
        print("PASS parquet_page_bounds", flush=True)


def test_encoding_bom_native():
    """Encoding marks through the store."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "encoding_bom", harness("encoding_bom.c"))


def test_csv_store_failures_native():
    """CSV import's stores fail cleanly."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "csv_store_failures", SPI + harness("csv_store_failures.c"),
                 ["ctools_types.c", "cimport/cimport_parse.c"])


def test_xlsx_store_failures_native():
    """XLSX import's stores fail cleanly."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "xlsx_store_failures", SPI + harness("xlsx_store_failures.c"))


def test_atomic_output_native():
    """Output files are written atomically, also under a path with literal option text."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        tmp = Path(directory)
        run_cleanup(tmp, "atomic_output", harness("atomic_output.c"), args=[tmp / "literal threads(2) path"])


def test_memory_styles_native():
    """XLSX style parsing under every parser and growth failure (memory_styles.c)."""
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        exe = memory_build(tmp, "styles")
        for failure in range(5):
            memory_run(exe, failure)
        print("styles: all parser/growth failures passed", flush=True)


def test_memory_xls_native():
    """.xls reading with every allocation failing in turn (memory_xls.c)."""
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        fixtures(Path(tmp))
        exe = memory_build(tmp, "xls", flags=["-D_DARWIN_C_SOURCE", "-D_GNU_SOURCE", *libm(["-liconv"])])
        memory_run(exe, *(Path(tmp) / f"{name}.xls" for name in ("string_numbers", "display_formats", "legacy")))
