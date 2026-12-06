"""Inspect one deposited occurrence and a named atom-to-partner query."""

import argparse
import json
from pathlib import Path
import torch
from deposited_sites import inventory_of, verify_identity
from components import archive_sites
from direct_readout import EndpointSnapshot
from prepare import ComponentRefusal, prepare_cells


def inspect(path, code, atom, chain, number, insert, component_key, lib, dev):
    dev = torch.device(dev)
    _, targets = archive_sites(path)
    keys = sorted(k for k in targets if k[3] == code)
    if component_key is not None:
        keys = [k for k in keys if tuple(component_key) == k]
    if len(keys) != 1:
        return dict(status="select one deposited occurrence", candidates=keys)
    try:
        pose, _, comp, params, cells, excluded = prepare_cells(
            path, dev, 17, code, keys[0]
        )
    except ComponentRefusal as ex:
        return dict(
            status="refused by preparation", reason=str(ex), component=ex.record
        )
    identity = verify_identity(
        comp, inventory_of(path, {}), pose.coords[0].detach().cpu().double().numpy()
    )
    if not identity["verified"]:
        return dict(status="source identity unresolved", identity=identity)
    named = [a for a in comp["atom_map"] if a["name"] == atom]
    info = pose.pdb_info
    partners = [
        b
        for b in range(pose.max_n_blocks)
        if str(info.chain_labels[0, b]) == chain
        and int(info.residue_labels[0, b]) == number
        and str(info.residue_insertion_codes[0, b]).strip() == insert
    ]
    if len(named) != 1 or len(partners) != 1:
        return dict(
            status="source atom or partner block unresolved",
            identity=identity,
            source_matches=len(named),
            partner_blocks=partners,
        )
    src = named[0]
    b = partners[0]
    i = src["block"]
    a = src["prepared_atom"]
    rejected = next((reason for ib, j, reason in excluded if (ib, j) == (i, b)), None)
    if rejected or (i, b) not in cells:
        return dict(
            status="outside validated cell support",
            reason=rejected or "no eligible off-diagonal cell",
            identity=identity,
        )
    sources = {t[0] for t in cells[i, b]}
    if a not in sources:
        return dict(
            status="no in-range charged pair for this endpoint", identity=identity
        )
    snap = EndpointSnapshot(pose.coords, params, cells, [(a, b)], dev, lib)
    return dict(
        status="ok",
        identity=identity,
        source_atom=atom,
        partner=[chain, number, insert],
        contributing_sources_in_cell=len(sources),
        recoverable_from_existing_table=len(sources) == 1,
        direct_unweighted_electrostatics=float(snap.evaluate()[0].cpu()[0]),
        device=str(dev),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("file", type=Path)
    ap.add_argument("code")
    ap.add_argument("atom")
    ap.add_argument("partner_chain")
    ap.add_argument("partner_number", type=int)
    ap.add_argument("--insertion", default="")
    ap.add_argument(
        "--component-key",
        type=json.loads,
        help="complete five-field occurrence key as JSON",
    )
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--lib", type=Path, required=True)
    a = ap.parse_args()
    torch.set_num_threads(2)
    print(
        json.dumps(
            inspect(
                a.file,
                a.code,
                a.atom,
                a.partner_chain,
                a.partner_number,
                a.insertion,
                a.component_key,
                a.lib,
                a.device,
            ),
            indent=2,
        )
    )
