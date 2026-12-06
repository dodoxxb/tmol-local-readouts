"""Fixed-support electrostatic endpoint values and Cartesian VJP in Jittor."""

import jittor as jt
import numpy as np


class JittorEndpoints:
    def __init__(self, record):
        keys = np.asarray(record["keys"])
        off = np.asarray(record["offset"])
        dst = np.asarray(record["partner_atom"])
        q = np.asarray(record["charge"])
        if (
            q.ndim != 1
            or q.dtype != np.float32
            or keys.ndim != 2
            or keys.shape[1] != 2
            or keys.dtype.kind not in "iu"
            or not len(keys)
        ):
            raise ValueError(
                "expected nonempty endpoint keys and float32 atomic charges"
            )
        if (
            off.shape != (len(keys) + 1,)
            or off.dtype.kind not in "iu"
            or dst.ndim != 1
            or dst.dtype.kind not in "iu"
            or off[0] != 0
            or off[-1] != len(dst)
            or np.any(off[1:] <= off[:-1])
            or np.any(dst < 0)
            or np.any(dst >= len(q))
            or np.any(keys[:, 0] < 0)
            or np.any(keys[:, 0] >= len(q))
            or max(len(dst), 3 * len(q), len(keys)) >= 2**31
            or np.shape(record["parameters"]) != (11,)
            or not np.isfinite(record["parameters"]).all()
        ):
            raise ValueError("invalid fixed endpoint support or parameters")
        self.atoms = len(q)
        self.device = int(jt.flags.use_cuda)
        self.n = len(keys)
        lengths = np.diff(record["offset"])
        self.group = jt.array(
            np.repeat(np.arange(self.n, dtype=np.int32), lengths)
        ).stop_grad()
        a = np.repeat(record["keys"][:, 0], lengths)
        b = record["partner_atom"]
        self.a, self.b = jt.array(a).stop_grad(), jt.array(b).stop_grad()
        self.qq = jt.array(record["charge"][a] * record["charge"][b]).stop_grad()
        self.params = [float(v) for v in record["parameters"]]
        jt.sync_all(True)

    def values(self, x):
        d_inf, d0, s, minimum, maximum, offset, flat, low, low_d, high, high_d = (
            self.params
        )
        d = ((x[self.a] - x[self.b]).sqr().sum(1).maximum(1e-20)).sqrt()
        u = (d - (minimum - 0.25)) * 2.0
        short = flat + u * u * (
            3 * (low - flat) - 0.5 * low_d + u * (2 * (flat - low) + 0.5 * low_d)
        )
        ds = d * s
        eps = d_inf - 0.5 * (d_inf - d0) * (2 + 2 * ds + ds * ds) * (-ds).exp()
        central = 322.0637 / (d * eps) - offset
        t = d - (maximum - 1.0)
        long = high + t * (
            high_d + t * (-2 * high_d - 3 * high + t * (high_d + 2 * high))
        )
        e = jt.where(
            d < minimum - 0.25,
            flat,
            jt.where(
                d < minimum + 0.25,
                short,
                jt.where(d < maximum - 1.0, central, jt.where(d < maximum, long, 0.0)),
            ),
        )
        return (e * self.qq).reindex_reduce(
            "add", [self.n], ["@e0(i0)"], extras=[self.group]
        )

    def host_read(self, coords, weights):
        if (
            coords.shape != (self.atoms, 3)
            or coords.dtype != np.float32
            or weights.shape != (self.n,)
            or weights.dtype != np.float32
            or self.device != int(jt.flags.use_cuda)
        ):
            raise ValueError(
                "expected one float32 coordinate per prepared atom and one coefficient per query on the plan device"
            )
        x = jt.array(coords).start_grad()
        y = self.values(x)
        g = jt.grad((y * jt.array(weights)).sum(), x)
        return y.numpy(), g.numpy()
