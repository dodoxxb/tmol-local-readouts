"""Read model-one heavy sites and compare them with the prepared component."""
from collections import defaultdict

import numpy as np

WATER = {"HOH", "DOD"}


def _atom_rows(path):
    from biotite.structure.io.pdbx import CIFFile

    cif = CIFFile.read(path)
    cat = cif.block["atom_site"]
    names = [
        "group_PDB", "label_atom_id", "label_comp_id", "label_asym_id",
        "label_alt_id", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code",
        "type_symbol", "occupancy", "pdbx_PDB_model_num",
        "Cartn_x", "Cartn_y", "Cartn_z",
    ]
    cols = {n: cat[n].as_array() for n in names}
    for i in range(len(cols["label_atom_id"])):
        if cols["pdbx_PDB_model_num"][i] != "1":
            continue
        row = {k: cols[k][i] for k in names}
        try:
            row["occupancy"] = float(row["occupancy"])
        except (TypeError, ValueError):
            row["occupancy"] = 1.0
        yield row


def norm(s):
    return "" if s in {".", "?"} else str(s)


def inventory_of(path, ccd_by_comp):
    """Occurrences keyed by (auth chain, auth number, icode, comp, label asym)."""
    occ = {}
    for r in _atom_rows(path):
        comp = str(r["label_comp_id"])
        if r["group_PDB"] != "HETATM" or comp in WATER or str(r["type_symbol"]) in ("H", "D"):
            continue
        if r["occupancy"] is not None and r["occupancy"] <= 0:
            continue
        key = (
            str(r["auth_asym_id"]),
            int(r["auth_seq_id"]),
            norm(r["pdbx_PDB_ins_code"]),
            comp,
            str(r["label_asym_id"]),
        )
        site = occ.setdefault(
            key,
            dict(
                key=dict(zip(("chain", "num", "icode", "comp", "label_asym"), key)),
                sites=defaultdict(lambda: dict(element="", alternates=[])),
                altconf=[],
            ),
        )
        name = str(r["label_atom_id"])
        record = site["sites"][name]
        record["element"] = str(r["type_symbol"]).upper()
        record["alternates"].append(
            dict(altloc=norm(r["label_alt_id"]), occupancy=r["occupancy"],
                 xyz=[float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])])
        )
        if norm(r["label_alt_id"]):
            site["altconf"].append(name)
    out = []
    for key in sorted(occ):
        site = occ[key]
        comp = key[3]
        deposited = sorted(site["sites"])
        ccd = sorted(ccd_by_comp.get(comp, []))
        out.append(dict(
            key=site["key"],
            n_sites=len(deposited),
            sites={n: dict(element=d["element"], alternates=d["alternates"]) for n, d in site["sites"].items()},
            altconf_names=sorted(set(site["altconf"])),
            ccd_heavy_names=ccd,
            ccd_missing_in_deposited=sorted(set(ccd) - set(deposited)),
            deposited_not_in_ccd=sorted(set(deposited) - set(ccd)),
        ))
    return out


def verify_identity(comp, inventory, xyz):
    key = tuple(comp["key"])
    matches = [
        r
        for r in inventory
        if tuple(
            r["key"][field] for field in ("chain", "num", "icode", "comp", "label_asym")
        )
        == key
    ]
    if len(matches) != 1:
        return dict(verified=False, reason="independent occurrence key mismatch")
    sites = matches[0]["sites"]
    mapping = comp["atom_map"]
    labels = [(a["name"], a["element"]) for a in mapping]
    if (
        len({a["prepared_atom"] for a in mapping}) != len(mapping)
        or len(labels) != len(sites)
        or set(labels) != {(n, v["element"]) for n, v in sites.items()}
    ):
        return dict(verified=False, reason="heavy-site bijection failed")
    distances = [
        min(
            np.linalg.norm(xyz[a["prepared_atom"]] - alt["xyz"])
            for alt in sites[a["name"]]["alternates"]
        )
        for a in mapping
    ]
    return dict(
        verified=bool(max(distances) <= 2.0),
        heavy_atoms=len(mapping),
        max_site_A=float(max(distances)),
        key=key,
    )
