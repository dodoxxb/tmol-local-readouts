"""Fixed-support archive helpers shared by numerical review and issue reduction."""

import numpy as np
from reference_elec import PARAMETERS, elec_pair_v_dv


def read_capsule(path):
    with np.load(path, allow_pickle=False) as f:
        if (
            str(f["schema"]) != "tmol-electrostatic-endpoints/1"
            or str(f["channel"]) != "fa_elec"
        ):
            raise ValueError("unsupported capsule")
        return {k: f[k] for k in f.files}


def native_snapshot(r, lib, device):
    import torch
    from direct_readout import EndpointSnapshot

    keys = [tuple(map(int, k)) for k in r["keys"]]
    cells = {}
    for i, (a, j) in enumerate(keys):
        dest = cells.setdefault((int(r["src_block"][i]), j), [])
        for b in r["partner_atom"][r["offset"][i] : r["offset"][i + 1]]:
            dest.append((a, int(b), 0.0, r["charge"][a], r["charge"][b]))
    return EndpointSnapshot(
        torch.from_numpy(r["xyz"]),
        dict(zip(PARAMETERS, r["parameters"])),
        cells,
        keys,
        device,
        lib,
    )


class DoubleReadout:
    """Calculate only the requested rows. Positions are promoted before subtraction."""

    def __init__(self, r):
        self.x = np.asarray(r["xyz"], dtype=np.float64)
        self.q = np.asarray(r["charge"], dtype=np.float64)
        self.p = dict(zip(PARAMETERS, map(float, r["parameters"])))
        self.offset = r["offset"]
        self.ends = r["partner_atom"]
        self.keys = r["keys"]

    def selected(self, indices):
        out = []
        for i in indices:
            a = int(self.keys[i, 0])
            b = self.ends[self.offset[i] : self.offset[i + 1]]
            ds = np.linalg.norm(self.x[a] - self.x[b], axis=1)
            out.append(
                sum(
                    elec_pair_v_dv(d, self.q[a], self.q[j], self.p)[0]
                    for d, j in zip(ds, b)
                )
            )
        return np.asarray(out, dtype=np.float64)
