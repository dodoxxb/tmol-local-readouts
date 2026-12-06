"""Read specified atom-to-partner-block endpoints on a fixed prepared snapshot."""

import ctypes
from pathlib import Path
import numpy as np
import torch

PARAMETERS = (
    "D",
    "D0",
    "S",
    "min_dis",
    "max_dis",
    "cutoff_offset",
    "min_score",
    "low_score",
    "low_deriv",
    "high_score",
    "high_deriv",
)


class EndpointSnapshot:
    """One native output per (source atom, partner block), in requested order.

    The positions, cutoff neighbors, charges and preparation are owned together.
    Reconstruct the snapshot when the structure or query set changes.
    """

    def __init__(self, coords, params, pairs, keys, device, library_dir):
        if (
            coords.ndim not in (2, 3)
            or coords.shape[-1] != 3
            or (coords.ndim == 3 and coords.shape[0] != 1)
        ):
            raise ValueError(
                "expected [atoms, 3] or [1, atoms, 3] coordinates for one prepared pose"
            )
        self.device = torch.device(device)
        if self.device.type not in ("cpu", "cuda"):
            raise ValueError("supported devices are CPU and CUDA")
        keys = tuple(keys)
        self._library = ctypes.CDLL(
            str(
                Path(library_dir).resolve()
                / ("direct_cuda.so" if self.device.type == "cuda" else "direct_cpu.so")
            )
        )
        self._call = self._library.direct
        self._call.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 10
        self._call.restype = ctypes.c_int
        self._x = (
            coords.detach()
            .reshape(-1, 3)
            .to(dtype=torch.float32, device=self.device, copy=True)
            .contiguous()
        )
        n = len(self._x)
        charges = np.zeros(n, dtype=np.float32)
        by_key = {}
        requested = set(keys)
        for (_, j), cell in pairs.items():
            for a, b, _, qa, qb in cell:
                if (a, j) not in requested:
                    continue
                if not (0 <= a < n and 0 <= b < n):
                    raise ValueError("invalid prepared index")
                by_key.setdefault((a, j), []).append(b)
                charges[a], charges[b] = qa, qb
        off = [0]
        targets = []
        for key in keys:
            if key not in by_key:
                raise ValueError(f"unavailable endpoint {key}")
            targets.extend(by_key[key])
            off.append(len(targets))
        if max(3 * n, len(keys), len(targets)) >= 2**31:
            raise ValueError("snapshot exceeds the native 32-bit index range")

        def tensor(x, dtype):
            return torch.as_tensor(x, dtype=dtype, device=self.device).contiguous()

        self.keys = tuple(keys)
        self._arrays = (
            self._x,
            tensor(charges, torch.float32),
            tensor([params[k] for k in PARAMETERS], torch.float32),
            tensor([k[0] for k in keys], torch.int32),
            tensor(off, torch.int32),
            tensor(targets, torch.int32),
        )
        if self.device.type == "cuda":
            self._producer = torch.cuda.current_stream(self._x.device)
            self._ready = self._producer.record_event()
        self.resident_bytes = sum(t.numel() * t.element_size() for t in self._arrays)

    def evaluate(self, weights=None):
        """Return values and optional coordinate VJP. Weights follow the query order."""
        n = len(self.keys)
        if weights is not None and (
            weights.dtype != torch.float32
            or weights.device != self._x.device
            or weights.shape != (n,)
        ):
            raise ValueError(
                "expected one float32 coefficient on the snapshot device per endpoint"
            )
        weights = weights.contiguous() if weights is not None else None
        value = self._x.new_empty(n)
        grad = torch.zeros_like(self._x) if weights is not None else None
        ptrs = [t.data_ptr() for t in self._arrays] + [
            weights.data_ptr() if weights is not None else None,
            value.data_ptr(),
            grad.data_ptr() if grad is not None else None,
        ]
        if self.device.type == "cuda":
            with torch.cuda.device(self._x.device):
                stream = torch.cuda.current_stream(self._x.device)
                if stream != self._producer:
                    stream.wait_event(self._ready)
                error = self._call(n, *ptrs, stream.cuda_stream)
                for tensor in self._arrays:
                    tensor.record_stream(stream)
                if weights is not None:
                    weights.record_stream(stream)
        else:
            error = self._call(n, *ptrs, None)
        if error:
            raise RuntimeError(f"native readout launch returned CUDA error {error}")
        return value, grad
