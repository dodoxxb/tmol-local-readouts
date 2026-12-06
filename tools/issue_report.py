"""Reduce a fixed scoring problem to a portable, human-readable issue attachment."""

import argparse
import hashlib
import json
import math
import platform
import re
from pathlib import Path
from reference_elec import PARAMETERS, elec_pair_v_dv

SCHEMA = "tmol-issue/1"


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def vec(x, n):
    return isinstance(x, list) and len(x) == n and all(finite(v) for v in x)


def idx(x, n):
    return type(x) is int and 0 <= x < n


def validated(d):
    if d.get("schema") != SCHEMA or d.get("channel") != "fa_elec":
        raise ValueError("unsupported schema or channel")
    s = d["source"]
    a = d["atoms"]
    q = d["queries"]
    p = d["parameters"]
    w = d["witness"]
    if (
        not isinstance(s["case"], str)
        or not isinstance(s["occurrence"], list)
        or len(s["occurrence"]) != 5
        or not all(
            re.fullmatch(r"[0-9a-f]{64}", s[k])
            for k in ("structure_sha256", "capsule_sha256")
        )
    ):
        raise ValueError("invalid source identity")
    if not a or not q or not vec(p, 11) or not 0 < p[3] < p[4] - 1.25:
        raise ValueError("invalid score parameters or empty input")
    if any(
        type(t["id"]) is not int
        or t["id"] < 0
        or not vec(t["xyz"], 3)
        or not finite(t["charge"])
        for t in a
    ) or len({t["id"] for t in a}) != len(a):
        raise ValueError("invalid atom record")
    if len({t["row"] for t in q}) != len(q):
        raise ValueError("duplicated endpoint row")
    if len({(t["source"], t["partner_block"]) for t in q}) != len(q):
        raise ValueError("repeated source/block key")
    touched = set()
    for t in q:
        if (
            not idx(t["source"], len(a))
            or type(t["row"]) is not int
            or t["row"] < 0
            or type(t["partner_block"]) is not int
            or t["partner_block"] < 0
            or not finite(t["weight"])
            or not isinstance(t["targets"], list)
            or not t["targets"]
            or any(not idx(j, len(a)) or j == t["source"] for j in t["targets"])
            or len(set(t["targets"])) != len(t["targets"])
        ):
            raise ValueError("invalid endpoint list")
        touched.update([t["source"], *t["targets"]])
    if len(touched) != len(a):
        raise ValueError("orphaned prepared atom")
    for mode in ("reference", "observed"):
        data = d[mode]
        if (
            not vec(data["values"], len(q))
            or len(data["gradient"]) != len(a)
            or not all(vec(v, 3) for v in data["gradient"])
        ):
            raise ValueError("invalid saved outputs")
    if w["kind"] == "gradient":
        if not idx(w["index"], len(a)):
            raise ValueError("invalid gradient witness")
    elif w["kind"] == "score":
        if not idx(w["index"], len(q)):
            raise ValueError("invalid score witness")
    else:
        raise ValueError("unsupported witness")
    return d


def reference(d):
    p = dict(zip(PARAMETERS, d["parameters"]))
    atoms = d["atoms"]
    grad = [[0.0, 0.0, 0.0] for _ in atoms]
    values = []
    for row in d["queries"]:
        a = row["source"]
        v = 0.0
        for b in row["targets"]:
            diff = [x - y for x, y in zip(atoms[a]["xyz"], atoms[b]["xyz"])]
            dist = math.sqrt(sum(x * x for x in diff))
            e, de = elec_pair_v_dv(dist, atoms[a]["charge"], atoms[b]["charge"], p)
            v += e
            if dist:
                for k, dx in enumerate(diff):
                    step = row["weight"] * de * dx / dist
                    grad[a][k] += step
                    grad[b][k] -= step
        values.append(v)
    return dict(values=values, gradient=grad)


def native(d, lib, device):
    import torch
    from direct_readout import EndpointSnapshot

    atoms = d["atoms"]
    cells = {}
    keys = []
    for row in d["queries"]:
        a, j = row["source"], row["partner_block"]
        keys.append((a, j))
        cell = cells.setdefault((0, j), [])
        for b in row["targets"]:
            cell.append((a, b, 0.0, atoms[a]["charge"], atoms[b]["charge"]))
    if len(set(keys)) != len(keys):
        raise ValueError("repeated source/block key")
    snap = EndpointSnapshot(
        torch.tensor([t["xyz"] for t in atoms], dtype=torch.float32),
        dict(zip(PARAMETERS, d["parameters"])),
        cells,
        keys,
        device,
        lib,
    )
    y, g = snap.evaluate(
        torch.tensor(
            [q["weight"] for q in d["queries"]], device=device, dtype=torch.float32
        )
    )
    return dict(
        backend=str(device),
        version=str(torch.__version__),
        hardware=torch.cuda.get_device_name(device)
        if str(device).startswith("cuda")
        else platform.machine(),
        values=y.cpu().tolist(),
        gradient=g.cpu().tolist(),
    )


def witness(d, outputs):
    w = d["witness"]
    value = outputs["values" if w["kind"] == "score" else "gradient"][w["index"]]
    return value if isinstance(value, list) else [value]


def make(path, lib, device, rows, atom, observation=None):
    import numpy as np
    import torch
    from fixed_inputs import read_capsule, native_snapshot

    r = read_capsule(path)
    keys = r["keys"]
    off = r["offset"]
    ends = r["partner_atom"]
    snap = native_snapshot(r, lib, device)
    full_y, full_g = snap.evaluate(torch.tensor(r["weights"], device=device))
    full_y, full_g = full_y.cpu().numpy(), full_g.cpu().numpy()
    source_version = str(torch.__version__)
    source_backend = device
    if observation:
        external = json.loads(Path(observation).read_text())
        if external["capsule_sha256"] != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError("observation refers to a different capsule")
        full_y, full_g = (
            np.asarray(external["values"]),
            np.asarray(external["gradient"]),
        )
        if (
            full_y.shape != r["reference"].shape
            or full_g.shape != r["reference_gradient"].shape
            or not np.isfinite(full_y).all()
            or not np.isfinite(full_g).all()
        ):
            raise ValueError("invalid full observation")
        source_version, source_backend = external["version"], external["backend"]
    if atom is not None:
        if not idx(atom, len(r["xyz"])):
            raise ValueError("invalid prepared atom")
        rows = [
            i
            for i, (a, _) in enumerate(keys)
            if atom == a or atom in ends[off[i] : off[i + 1]]
        ]
        if not rows:
            raise ValueError("this atom has no incident endpoint")
    elif rows is None:
        rows = [int(np.argmax(np.abs(full_y - r["reference"])))]
    if len(rows) != len(set(rows)) or any(not idx(i, len(keys)) for i in rows):
        raise ValueError("invalid row selection")
    used = sorted(
        {int(a) for i in rows for a in [keys[i, 0], *ends[off[i] : off[i + 1]]]}
    )
    local = {a: i for i, a in enumerate(used)}
    blocks = json.loads(str(r["prepared_blocks"]))
    queries = []
    for i in rows:
        a, b = map(int, keys[i])
        sb = int(r["src_block"][i])
        queries.append(
            dict(
                row=i,
                source=local[a],
                partner_block=b,
                source_atom=blocks[sb][4][a - int(r["block_atom_offsets"][sb])],
                partner_label=blocks[b][:4],
                targets=[local[int(v)] for v in ends[off[i] : off[i + 1]]],
                weight=float(r["weights"][i]),
            )
        )
    d = dict(
        schema=SCHEMA,
        channel="fa_elec",
        source=dict(
            case=path.stem,
            structure_sha256=str(r["structure_sha256"]),
            capsule_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            occurrence=json.loads(str(r["occurrence"])),
        ),
        parameters=r["parameters"].tolist(),
        atoms=[
            dict(id=a, xyz=r["xyz"][a].tolist(), charge=float(r["charge"][a]))
            for a in used
        ],
        queries=queries,
        witness=dict(
            kind="score" if atom is None else "gradient",
            index=0 if atom is None else local[atom],
        ),
    )
    d["reference"] = reference(d)
    if not np.allclose(
        d["reference"]["values"], r["reference"][rows], atol=1e-12, rtol=1e-12
    ):
        raise ValueError("reduced reference does not match source")
    if atom is not None and not np.allclose(
        witness(d, d["reference"]),
        r["reference_gradient"][atom],
        atol=1e-12,
        rtol=1e-12,
    ):
        raise ValueError("gradient witness changed")
    d["observed"] = native(d, lib, device)
    d["source_observation"] = dict(
        backend=source_backend,
        version=source_version,
        witness=[float(full_y[rows[0]])] if atom is None else full_g[atom].tolist(),
    )
    return validated(d)


def check(d, lib=None, device="cpu"):
    validated(d)
    ref = reference(d)
    out = native(d, lib, device) if lib else ref

    def residual(first, second):
        v = max(abs(a - b) for a, b in zip(first["values"], second["values"]))
        g = max(
            abs(a - b)
            for i, j in zip(first["gradient"], second["gradient"])
            for a, b in zip(i, j)
        )
        return dict(value_max=v, gradient_max=g)

    a = residual(ref, d["reference"])
    b = residual(out, ref)

    def within(obs, expected):
        def close(u, v, atol):
            return all(abs(x - y) <= atol + 3e-5 * abs(y) for x, y in zip(u, v))

        g = [x for row in obs["gradient"] for x in row]
        h = [x for row in expected["gradient"] for x in row]
        return (
            close(obs["values"], expected["values"], 3e-5)
            and close(g, h, 3e-4)
            and math.dist(g, h) <= 2e-5 * max(math.hypot(*h), 1e-10)
        )

    wref = witness(d, ref)
    pub = d.get("source_observation", {}).get("witness")

    def witness_agrees(value):
        atol = 3e-5 if d["witness"]["kind"] == "score" else 3e-4
        return len(value) == len(wref) and all(
            abs(x - y) <= atol + 3e-5 * abs(y) for x, y in zip(value, wref)
        )

    return dict(
        reference_consistent=max(a.values()) < 1e-10,
        replay_passed=within(out, ref),
        archived_observation_passed=within(d["observed"], ref),
        replay_error=b,
        reference_witness=witness(d, ref),
        replay_witness=witness(d, out),
        original_witness=pub,
        source_witness_agrees=None if pub is None else witness_agrees(pub),
        reduced_witness_agrees=witness_agrees(witness(d, out)),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    ex = sub.add_parser("export")
    ex.add_argument("capsule", type=Path)
    ex.add_argument("--out", type=Path, required=True)
    ex.add_argument("--observation", type=Path)
    by = ex.add_mutually_exclusive_group()
    by.add_argument("--rows", nargs="+", type=int)
    by.add_argument("--gradient-atom", type=int)
    ck = sub.add_parser("check")
    ck.add_argument("report", type=Path)
    for parser in (ex, ck):
        parser.add_argument("--device", default="cpu")
        parser.add_argument("--lib", type=Path, required=parser is ex)
    args = ap.parse_args()
    if args.cmd == "export":
        args.out.write_text(
            json.dumps(
                make(
                    args.capsule,
                    args.lib,
                    args.device,
                    args.rows,
                    args.gradient_atom,
                    args.observation,
                ),
                indent=2,
                allow_nan=False,
            )
            + "\n"
        )
    else:
        result = check(json.loads(args.report.read_text()), args.lib, args.device)
        print(json.dumps(result, indent=2))
        if not result["reference_consistent"] or not result["replay_passed"]:
            raise SystemExit(1)
