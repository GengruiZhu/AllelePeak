"""ctypes ABI for the optional C++17/OpenMP kernels; NumPy owns all arrays."""
import ctypes as C, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
I64 = np.ctypeslib.ndpointer(dtype=np.int64, ndim=1, flags='C_CONTIGUOUS')
I32 = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags='C_CONTIGUOUS')
F64 = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS')


class Native:
    def __init__(self, path=None):
        suffix = '.dll' if sys.platform == 'win32' else ('.dylib' if sys.platform == 'darwin' else '.so')
        self.path = Path(path) if path else ROOT / 'native' / ('allelepeak_core' + suffix)
        self.lib = C.CDLL(str(self.path))
        abi = self.lib.ap_abi_version()
        if abi != 2:
            raise RuntimeError(f'Native ABI mismatch (got {abi}, expected 2); run python build_native.py.')
        self.lib.ap_expect.argtypes = [
            C.c_int64, C.c_int64, I64, I64, F64, F64, F64, F64, F64,
            C.c_int, C.c_void_p, C.POINTER(C.c_double)
        ]
        self.lib.ap_expect.restype = C.c_int

        self.lib.ap_batch_count.argtypes = [
            C.c_int64, I64, I64, I64, I64,
            C.c_int64, I32, I64, I64,
            C.c_int64, C.c_int, C.c_int, I64
        ]
        self.lib.ap_batch_count.restype = C.c_int

        self.lib.ap_batch_fill.argtypes = [
            C.c_int64, I64, I64, I64, I64, I64,
            C.c_int64, I32, I64, I64,
            C.c_int64, C.c_int, C.c_int, I64, I64
        ]
        self.lib.ap_batch_fill.restype = C.c_int

        self.openmp = bool(self.lib.ap_openmp())

    def evaluate(self, data, alpha, counts, single, threads, expect=True):
        out = np.empty_like(alpha) if expect else None
        ll = C.c_double()
        rc = self.lib.ap_expect(
            len(alpha), len(counts), data.ptr, data.idx, data.weight, counts, single,
            alpha, data.inv_eff, threads, None if out is None else out.ctypes.data, C.byref(ll)
        )
        if rc:
            raise RuntimeError('Native kernel error code ' + str(rc))
        return out, ll.value

    def batch_query(self, chrom_ptr, feat_start, feat_end, feat_id, chrom_max_len,
                    q_chrom, q_start, q_end, min_overlap, tn5_mode, threads):
        n_q = len(q_chrom)
        if n_q == 0:
            return np.zeros(1, dtype=np.int64), np.empty(0, dtype=np.int64)
        n_chrom = len(chrom_max_len)
        counts = np.empty(n_q, dtype=np.int64)
        rc = self.lib.ap_batch_count(
            n_chrom, chrom_ptr, feat_start, feat_end, chrom_max_len,
            n_q, q_chrom, q_start, q_end, int(min_overlap), int(bool(tn5_mode)), int(max(1, threads)), counts
        )
        if rc:
            raise RuntimeError('Native ap_batch_count error ' + str(rc))
        ptr = np.empty(n_q + 1, dtype=np.int64)
        ptr[0] = 0
        np.cumsum(counts, out=ptr[1:])
        total = int(ptr[-1])
        hits = np.empty(total, dtype=np.int64)
        if total > 0:
            rc = self.lib.ap_batch_fill(
                n_chrom, chrom_ptr, feat_start, feat_end, feat_id, chrom_max_len,
                n_q, q_chrom, q_start, q_end, int(min_overlap), int(bool(tn5_mode)), int(max(1, threads)), ptr, hits
            )
            if rc:
                raise RuntimeError('Native ap_batch_fill error ' + str(rc))
        return ptr, hits
