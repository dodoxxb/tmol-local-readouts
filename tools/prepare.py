"""Prepare eligible off-diagonal fa_elec pairs for one deposited occurrence."""
import hashlib
import math

import numpy as np
import tmol

from components import archive_sites, pose_blocks, trace


def elec_global_params(gp):
    D = float(gp.elec_sigmoidal_die_D)
    D0 = float(gp.elec_sigmoidal_die_D0)
    S = float(gp.elec_sigmoidal_die_S)
    min_dis = float(gp.elec_min_dis)
    max_dis = float(gp.elec_max_dis)

    def eps(d):
        return D - 0.5 * (D - D0) * (2 + 2 * d * S + d * d * S * S) * math.exp(-d * S)

    def deps(d):
        return 0.5 * (D - D0) * d * d * S * S * S * math.exp(-d * S)

    cutoff_offset = 322.0637 / (max_dis * eps(max_dis))
    low_end = min_dis + 0.25
    high_start = max_dis - 1.0
    return dict(
        D=D,
        D0=D0,
        S=S,
        min_dis=min_dis,
        max_dis=max_dis,
        cutoff_offset=cutoff_offset,
        min_score=322.0637 / (min_dis * eps(min_dis)) - cutoff_offset,
        low_score=322.0637 / (low_end * eps(low_end)) - cutoff_offset,
        low_deriv=-322.0637
        * (eps(low_end) + low_end * deps(low_end))
        / (low_end**2 * eps(low_end) ** 2),
        high_score=322.0637 / (high_start * eps(high_start)) - cutoff_offset,
        high_deriv=-322.0637
        * (eps(high_start) + high_start * deps(high_start))
        / (high_start**2 * eps(high_start) ** 2),
    )


class ComponentRefusal(ValueError):
    def __init__(self, code, record):
        self.record = record
        super().__init__(f"{code}: {record['state'] if record else 'not deposited'}")


def prepare_cells(path, dev, seed, code=None, occurrence=None):
    raw = path.read_bytes()
    pose, ctx = tmol.pose_stack_from_file(
        str(path),
        dev,
        prepare_ligands=True,
        packer_seed=seed,
        ligand_seed=seed,
        return_context=True,
    )
    sites, targets = archive_sites(path)
    records = trace(sites, targets, pose_blocks(pose, ctx.parameter_database.chemical))
    if code is None:
        comp = max(
            (r for r in records if r["state"] == "complete" and r["deposited"] >= 5),
            key=lambda r: r["deposited"],
        )
    else:
        comp = next(
            iter(
                sorted(
                    (
                        r
                        for r in records
                        if r["key"][3] == code
                        and (occurrence is None or tuple(r["key"]) == tuple(occurrence))
                    ),
                    key=lambda r: r["key"],
                )
            ),
            None,
        )
        if comp is None or comp["state"] != "complete":
            raise ComponentRefusal(code, comp)
    sf = tmol.beta2016_score_function(dev, param_db=ctx.parameter_database)
    sf.pre_work_initialization(pose)
    elec = next(t for t in sf.all_terms() if type(t).__name__ == "ElecEnergyTerm")
    params = elec_global_params(elec.elec_database.global_parameters)
    types = pose.block_type_ind[0].cpu().tolist()
    offsets = pose.block_coord_offset[0].cpu().tolist()
    xyz = pose.coords[0, :, :3].detach().cpu().double().numpy()
    charges = elec.get_score_term_attributes(pose)[3].detach().cpu().double().numpy()
    near = pose.inter_block_bondsep.near_blocks[0].cpu().numpy()
    source = set(comp["blocks"])
    cells, omitted = {}, []
    for i in comp["blocks"]:
        ni = len(pose.packed_block_types.active_block_types[types[i]].atoms)
        ai = np.arange(offsets[i], offsets[i] + ni)
        short_path = set(near[i, :, 0].tolist())
        for j, kind in enumerate(types):
            if j in source or kind < 0:
                continue
            nj = len(pose.packed_block_types.active_block_types[kind].atoms)
            aj = np.arange(offsets[j], offsets[j] + nj)
            dist = np.linalg.norm(xyz[ai, None, :] - xyz[aj, :], axis=2)
            ia, ja = np.nonzero(
                (dist < params["max_dis"])
                & (charges[types[i], :ni, None] != 0)
                & (charges[kind, None, :nj] != 0)
            )
            if not len(ia):
                continue
            if j in short_path or kind == types[i]:
                omitted.append(
                    [
                        i,
                        j,
                        "short bond path" if j in short_path else "shared charge row",
                    ]
                )
                continue
            cells[i, j] = [
                (
                    int(ai[a]),
                    int(aj[b]),
                    dist[a, b],
                    charges[types[i], a],
                    charges[kind, b],
                )
                for a, b in zip(ia, ja)
            ]
    if hashlib.sha256(raw).digest() != hashlib.sha256(path.read_bytes()).digest():
        raise ValueError("input changed during preparation")
    return pose, elec, comp, params, cells, omitted
