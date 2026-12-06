"""Sparse double-precision CPU readout using the upstream potential."""

import ctypes
import numpy as np
from pathlib import Path


class NativeDoubleReadout:
    def __init__(self, r, lib):
        self.library = ctypes.CDLL(str((Path(lib) / "review_cpu.so").resolve()))
        self.call = self.library.selected_fp64
        self.call.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 8
        self.call.restype = None

        def array(key, dtype):
            return np.ascontiguousarray(r[key], dtype=dtype)

        self.src = np.ascontiguousarray(r["keys"][:, 0], dtype=np.int32)
        off = array("offset", np.int32)
        dst = array("partner_atom", np.int32)
        xyz = array("xyz", np.float64)
        q = array("charge", np.float64)
        p = array("parameters", np.float64)
        if (
            xyz.ndim != 2
            or xyz.shape[1] != 3
            or q.shape != (len(xyz),)
            or p.shape != (11,)
            or off.shape != (len(self.src) + 1,)
            or dst.ndim != 1
            or off[0] != 0
            or off[-1] != len(dst)
            or np.any(off < 0)
            or np.any(off > len(dst))
            or np.any(off[1:] < off[:-1])
            or np.any(self.src < 0)
            or np.any(self.src >= len(xyz))
            or np.any(dst < 0)
            or np.any(dst >= len(xyz))
            or len(xyz) >= 2**31 // 3
        ):
            raise ValueError("invalid fixed input layout")
        self.buffers = (self.src, off, dst, xyz, q, p)
        self.ptr = [a.ctypes.data for a in self.buffers]

    def selected(self, rows):
        idx = np.asarray(rows)
        if not len(idx):
            return np.empty(0, dtype=np.float64)
        if (
            idx.ndim != 1
            or idx.dtype.kind not in "iu"
            or np.any(idx < 0)
            or np.any(idx >= len(self.src))
        ):
            raise ValueError("invalid endpoint row")
        idx = np.ascontiguousarray(idx, dtype=np.int32)
        y = np.empty(len(idx))
        self.call(len(idx), idx.ctypes.data, *self.ptr, y.ctypes.data)
        return y
