"""Map deposited heavy-atom sites to complete tmol scoring blocks in model one."""

from collections import defaultdict
from dataclasses import dataclass
import numpy as np
from biotite.structure.io.pdbx import CIFFile


def norm(s):
    return "" if s in {".", "?"} else s


def archive_sites(path):
    tab = CIFFile.read(path).block["atom_site"]
    fields = "group_PDB auth_asym_id auth_seq_id pdbx_PDB_ins_code label_asym_id label_comp_id label_atom_id type_symbol pdbx_PDB_model_num Cartn_x Cartn_y Cartn_z".split()
    sites = defaultdict(lambda: defaultdict(list))
    targets = set()
    for group, ch, num, ins, asym, code, name, el, model, x, y, z in zip(
        *(tab[n].as_array(str) for n in fields)
    ):
        if model != "1" or code in {"HOH", "DOD"} or el in {"H", "D"}:
            continue
        key = (ch, int(num), norm(ins), code, asym)
        sites[key][(name, el.upper())].append((float(x), float(y), float(z)))
        if group == "HETATM":
            targets.add(key)
    return sites, targets


@dataclass
class Block:
    index: int
    identity: tuple
    names: list
    evidence: str


def pose_blocks(pose, chemical):
    if pose.n_poses != 1:
        raise ValueError("Trace each pose before forming a batch")
    elems = {a.name: a.element.upper() for a in chemical.atom_types}
    info = pose.pdb_info
    types = pose.packed_block_types.active_block_types
    split = {
        e.block_ind: e
        for e in getattr(pose.split_block_mapping, "entries", ())
        if e.pose_ind == 0
    }
    coords = pose.coords[0].detach().cpu().numpy()
    result = []
    for i, ti in enumerate(pose.block_type_ind[0].tolist()):
        if ti < 0:
            continue
        rt = types[ti]
        ch = str(info.chain_labels[0, i])
        num = int(info.residue_labels[0, i])
        ins = str(info.residue_insertion_codes[0, i])
        code = rt.name3
        source = None
        origin = info.metal_origins[0, i] if info.metal_origins is not None else None
        fragment = split.get(i)
        if fragment is not None and origin is not None:
            raise ValueError("conflicting fragment and metal provenance")
        if origin is not None:
            num, ins, code, source = origin
        elif fragment is not None:
            ch, num, ins = (
                fragment.orig_chain_label,
                fragment.orig_residue_label,
                fragment.orig_ins_code,
            )
            original = types[fragment.orig_block_type_ind]
            code = original.name3
        start = int(pose.block_coord_offset[0, i])
        named = []
        for j, atom in enumerate(rt.atoms):
            el = elems[atom.atom_type]
            if (
                atom.name in rt.properties.virtual
                or el in {"H", "D", "X", "VIRT"}
                or atom.atom_type == "Vrt"
            ):
                continue
            name = source if origin is not None else atom.name
            if fragment is not None:
                orig = int(fragment.split_to_orig_atom_inds[j])
                if not 0 <= orig < len(original.atoms):
                    raise ValueError("fragment has unmapped heavy atom")
                name = original.atoms[orig].name
            named.append((name, el, start + j, coords[start + j]))
        # A split ion origin describes just one physical atom.
        if origin is not None and len(named) != 1:
            raise ValueError("metal origin has multiple physical atoms")
        result.append(
            Block(
                i,
                (str(ch), int(num), norm(str(ins)), str(code)),
                named,
                (
                    "split_metal"
                    if origin is not None
                    else "split_fragment" if fragment is not None else "direct"
                ),
            )
        )
    return result


def trace(sites, targets, blocks):
    buckets = defaultdict(list)
    aliases = defaultdict(list)
    for block in blocks:
        buckets[block.identity].append(block)
    for key in sites:
        aliases[key[:4]].append(key)
    results = []
    for key in sorted(targets):
        raw = sites[key]
        selected = buckets[key[:4]]
        matched = defaultdict(list)
        distances = []
        for block in selected:
            for name, el, index, xyz in block.names:
                matched[(name, el)].append((block.index, index))
                if (name, el) in raw:
                    distances.append(
                        float(
                            np.linalg.norm(
                                np.asarray(raw[(name, el)]) - xyz, axis=1
                            ).min()
                        )
                    )
        missing = sorted(set(raw) - set(matched))
        extra = sorted(set(matched) - set(raw))
        duplicates = sorted(k for k, ids in matched.items() if len(ids) > 1)
        if len(aliases[key[:4]]) != 1 or duplicates:
            state = "ambiguous"
        elif not selected:
            state = "absent"
        elif missing or extra:
            state = "partial"
        else:
            state = "complete"
        direct = {
            (n, e)
            for block in selected
            if block.evidence == "direct"
            for n, e, _, _ in block.names
        }
        results.append(
            dict(
                key=key,
                state=state,
                blocks=[b.index for b in selected],
                provenance=[b.evidence for b in selected],
                deposited=len(raw),
                single_path_matches=len(set(raw) & direct),
                single_direct_complete=len(selected) == 1
                and selected[0].evidence == "direct"
                and state == "complete",
                matched=len(set(raw) & set(matched)),
                missing=missing,
                extra=extra,
                duplicates=duplicates,
                max_site_displacement_A=max(distances, default=None),
                atom_map=[
                    dict(name=k[0], element=k[1], block=b, prepared_atom=i)
                    for k in sorted(raw.keys() & matched.keys())
                    for b, i in matched[k]
                ],
            )
        )
    return results
