"""Audit best-first top-k reads on fixed electrostatic inputs, including the summary-building pass."""
import argparse
import heapq
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from fixed_inputs import DoubleReadout, read_capsule
from reference_elec import elec_pair_v_dv


class PairReader(DoubleReadout):
    def terms(self, row):
        source = int(self.keys[row, 0])
        partners = self.ends[self.offset[row]:self.offset[row + 1]]
        distances = np.linalg.norm(self.x[source] - self.x[partners], axis=1)
        return [elec_pair_v_dv(float(d), self.q[source], self.q[other], self.p)[0]
                for d, other in zip(distances, partners, strict=True)]

    def magnitude(self, row):
        return abs(math.fsum(self.terms(row)))


@dataclass
class Cell:
    key: tuple
    rows: list
    edges: int
    net: float
    triangle: float
    signed_mass: float
    endpoint_max: float


def upward_sum(values):
    # If the preceding partial sum is an upper bound, rounding this addition up preserves it.
    total = 0.
    for value in values:
        if value > 0:
            total = math.nextafter(total + float(value), math.inf)
    return total


def summarize_cells(capsule, reader):
    groups = defaultdict(list)
    for i, (source_block, (_, partner)) in enumerate(zip(capsule["src_block"], reader.keys, strict=True)):
        groups[int(source_block), int(partner)].append(i)
    cells = []
    for key, rows in sorted(groups.items()):
        per_row = [reader.terms(row) for row in rows]
        terms = [term for values in per_row for term in values]
        # This separate comparator needs completed endpoint sums at index construction.
        endpoint_max = max(abs(math.fsum(values)) for values in per_row)
        if not all(map(math.isfinite, terms)):
            raise ValueError("Nonfinite elementary score")
        net = abs(math.fsum(terms))
        positive = upward_sum(terms)
        negative = upward_sum(-v for v in terms)
        triangle = math.nextafter(positive + negative, math.inf)
        mass = max(positive, negative)
        if len(rows) == 1:
            triangle = mass = net
        cells.append(Cell(key, rows, len(terms), net, triangle, mass, endpoint_max))
    return cells


def best_first(cells, k, field, get_magnitude):
    """Return row ids, using descending magnitude and then ascending row id for exact ties."""
    if not 1 <= k <= sum(len(cell.rows) for cell in cells):
        raise ValueError("k is outside the stored endpoint range")
    heap = []
    nrows = nedges = 0
    for cell in sorted(cells, key=lambda c: (-getattr(c, field), c.key)):
        if len(heap) == k and getattr(cell, field) < heap[0][0]:
            break
        nrows += len(cell.rows)
        nedges += cell.edges
        for i in cell.rows:
            candidate = (get_magnitude(i), -i)
            if len(heap) < k:
                heapq.heappush(heap, candidate)
            else:
                heapq.heappushpop(heap, candidate)
    return [-row for _, row in sorted(heap, reverse=True)], nrows, nedges


def measure(path, group):
    r = read_capsule(path)
    reader = PairReader(r)
    cells = summarize_cells(r, reader)
    values = [reader.magnitude(i) for i in range(len(reader.keys))]
    ordered = sorted(range(len(values)), key=lambda i: (-values[i], i))
    saved = np.abs(r["reference"])
    if not np.allclose(values, saved, rtol=1e-11, atol=1e-12):
        raise ValueError("Independent saved endpoint scores disagree")
    unsafe_cells = sum(max(values[i] for i in c.rows) > c.net + 1e-12 for c in cells)
    for c in cells:
        if max(values[i] for i in c.rows) > c.signed_mass or c.signed_mass > c.triangle:
            raise ValueError("Invalid bound")
    record = dict(entry=path.stem, panel=group, endpoints=len(values), cells=len(cells),
                  edges=len(reader.ends), net_underestimates_cells=unsafe_cells,
                  single_source_cells=sum(len(c.rows) == 1 for c in cells), top={})
    for k in (1, 5, 10):
        if k > len(values):
            continue
        target = ordered[:k]
        saved_top = sorted(range(len(saved)), key=lambda i: (-saved[i], i))[:k]
        methods = {}
        for field in ("net", "triangle", "signed_mass", "endpoint_max"):
            ids, rows, edges = best_first(cells, k, field, reader.magnitude)
            if field != "net" and ids != target:
                raise ValueError(f"Bounded selection failed on {path.stem}")
            methods[field] = dict(rows=rows, edges=edges, missed=len(set(target)-set(ids)))
        record["top"][str(k)] = dict(methods=methods, saved_reference_set_agrees=set(target)==set(saved_top))
    return record

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compare four top-k search rules with exhaustive evaluation on one saved snapshot.")
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    print(json.dumps(measure(args.snapshot, "user"), indent=2, allow_nan=False))
