"""Checked 64-by-64 bit products accumulated in signed 128-bit bins."""
import ctypes as ct
import operator
import os
import sys
from pathlib import Path
import numpy as np

def kernel(directory):
    if sys.byteorder != "little" or ct.sizeof(ct.c_size_t) < 8:
        raise RuntimeError("64-bit little-endian system required")
    lib = ct.CDLL(str(Path(directory).resolve() /
                      ("polyconv.dll" if os.name == "nt" else "polyconv.so")))
    fn = lib.addconv_checked
    flags = ("C_CONTIGUOUS", "ALIGNED")
    signed = np.ctypeslib.ndpointer(dtype=np.int64, ndim=2, flags=flags)
    words = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=2, flags=flags+("WRITEABLE",))
    size = ct.c_size_t
    fn.argtypes = [signed, signed, size, size, words, size, size]
    fn.restype = ct.c_int

    def add(x, y, out, center):
        center = operator.index(center)
        for a, t in ((x, np.int64), (y, np.int64), (out, np.uint64)):
            if (not isinstance(a, np.ndarray) or a.dtype != t or a.ndim != 2 or
                a.shape[1] != 2 or not a.flags.c_contiguous or not a.flags.aligned
                or not 0 < len(a) <= 2**31-1):
                raise ValueError("expected a nonempty contiguous two-column array of the specified type")
        if not out.flags.writeable or np.may_share_memory(x, out) or np.may_share_memory(y, out):
            raise ValueError("output must be writable and separate from the inputs")
        if not 0 <= center < len(out):
            raise ValueError("invalid center")
        status = fn(x, y, len(x), len(y), out, len(out), center)
        if status == 2:
            raise IndexError("convolution would exceed its allocated bins")
        if status == 3:
            raise OverflowError("signed 128-bit convolution overflow")
        if status:
            raise ValueError("invalid native convolution dimensions")
    return add
