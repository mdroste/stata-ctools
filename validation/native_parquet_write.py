"""cexport parquet's writer: encoders and whole files read back by the reader."""
import tempfile
from pathlib import Path
from validation import ROOT
from validation.native import run_test

MODULES = ('vendor/libdeflate/lib/deflate_decompress.c', 'vendor/libdeflate/lib/crc32.c',
           'vendor/libdeflate/lib/utils.c', 'vendor/libdeflate/lib/x86/cpu_features.c',
           'vendor/libdeflate/lib/arm/cpu_features.c', 'vendor/miniz/miniz.c',
           'vendor/miniz/miniz_tdef.c', 'vendor/miniz/miniz_tinfl.c')


def source(folder):
    body = (ROOT / 'validation/native/parquet_write.c').read_text(encoding='utf-8')
    return '#define PQW_TEST_DIR "' + folder.as_posix() + '"\n' + body


def test_parquet_write_native():
    with tempfile.TemporaryDirectory(prefix='ctools-parquet-write-') as tmp:
        run_test(Path(tmp), 'parquet_write', source(Path(tmp)), modules=MODULES, openmp=True)
