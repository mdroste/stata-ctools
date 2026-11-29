"""Encoding, schema bounds, and host-thread SPI regressions from the audit."""
import json
import tempfile
from pathlib import Path
from validation import ROOT
from validation.native import run_test


def test_audit_io_native():
    # Give the unused plugin entry point internal linkage so MinGW can discard
    # it; exercise the production read_strl helper without linking a plugin.
    exporter = (ROOT / "src/io/parquet_export.c").read_text()
    exporter = exporter.replace('#include "cparquet.h"', '#include "io/cparquet.h"')
    exporter = exporter.replace('#include "parquet_write.h"', '#include "io/parquet_write.h"')
    exporter = exporter.replace("ST_retcode cparquet_write(", "static ST_retcode unused_cparquet_write(")
    source = (ROOT / "validation/native/audit_io.c").read_text()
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
    with tempfile.TemporaryDirectory(prefix="ctools-audit-io-") as tmp:
        source = "#define AUDIT_DTA_PATH " + json.dumps((Path(tmp) / "damaged.dta").as_posix()) + "\n" + source
        run_test(Path(tmp), "audit_io", source, openmp=True)
