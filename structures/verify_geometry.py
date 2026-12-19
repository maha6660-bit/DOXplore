#!/usr/bin/env python3
"""Compare DOXplore's three neutral isomeric SMILES to the explicit-H 3D SDF.

Python 3.9+, standard library only. Usage:
    python3 -B verify_geometry.py inputs/DOX_DOX1_DOX2.sdf evidence/reference.csv

The CSV must have compound and report_smiles columns. If present, formula
and heavy are also checked. SDF property tags (including keys) are ignored.
This narrow, independent test covers this project's C/H/N/O structures only.
It is not a general chemistry toolkit, a CIP assignment, or an energy check.
"""

import argparse
from collections import Counter
import csv
from math import acos, degrees, sqrt
from pathlib import Path
import re
import sys

VALENCE = {"C": 4, "N": 3, "O": 2, "H": 1}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_sdf(path):
    for block in Path(path).read_text(encoding="utf-8-sig").split("$$$$"):
        if not block.strip():
            continue
        lines = block.strip().splitlines()
        name = lines[0].strip()
        check("V2000" in lines[3] and "3D" in lines[1], "expected 3D V2000")
        n, m = int(lines[3][:3]), int(lines[3][3:6])
        check(lines[4 + n + m].strip() == "M  END", "unexpected SDF property block")
        labels, xyz, adj = [], [], [{} for _ in range(n)]
        for line in lines[4 : 4 + n]:
            atom = line[31:34].strip()
            check(
                atom in VALENCE and int(line[34:36]) == int(line[36:39]) == 0,
                "expected neutral, non-isotopic C/H/N/O",
            )
            labels.append(atom)
            xyz.append(tuple(float(line[j : j + 10]) for j in (0, 10, 20)))
        for line in lines[4 + n : 4 + n + m]:
            i, j = int(line[:3]) - 1, int(line[3:6]) - 1
            order = int(line[6:9])
            check(
                0 <= i < n and 0 <= j < n and i != j and j not in adj[i] and order in (1, 2),
                "unexpected SDF bond",
            )
            adj[i][j] = adj[j][i] = order
        for i, x in enumerate(labels):
            check(
                sum(adj[i].values()) == VALENCE[x],
                f"{name} SDF atom {i + 1}: unexpected valence or missing hydrogen",
            )
        yield name, labels, xyz, adj


def parse_smiles(s):
    # Record neighbors in SMILES order, reserving a slot at each ring opening.
    tokens = re.findall(r"\[C@@?H?\]|[CONcn0-9()=/]", s)
    check("".join(tokens) == s, "SMILES outside supported project subset")
    atoms, nbrs, chiral, alkenes, rings, stack = [], [], {}, [], {}, []
    prev, pending = None, None
    for token in tokens:
        if token == "(":
            stack.append(prev)
        elif token == ")":
            prev = stack.pop()
        elif token in ("=", "/"):
            check(pending is None, "unexpected consecutive bond tokens")
            pending = token
        elif token.isdigit():
            if token in rings:
                j, slot, bond = rings.pop(token)
                check(pending is None or bond is None, "bond declared twice")
                order = pending or bond
                nbrs[j][slot] = (prev, order)
                nbrs[prev].append((j, order))
            else:
                rings[token] = (prev, len(nbrs[prev]), pending)
                nbrs[prev].append(None)
            pending = None
        else:
            i = len(atoms)
            atoms.append("C" if token.startswith("[") else token)
            if token.startswith("["):
                chiral[i] = ("@@" if "@@" in token else "@", int("H" in token))
            nbrs.append([])
            if prev is not None:
                nbrs[i].append((prev, pending))
                nbrs[prev].append((i, pending))
                if pending == "/":
                    alkenes.append((prev, i))
            prev, pending = i, None
    check(not rings and not stack and pending is None, "unfinished SMILES")
    adj, hydrogens = [], []
    for i, x in enumerate(atoms):
        # Each aromatic atom in these pyridine and benzene substructures
        # has exactly one incident double bond in a Kekule representation.
        edges = {}
        for j, bond in nbrs[i]:
            edges[j] = (
                2
                if bond == "="
                else 0
                if x.islower() and atoms[j].islower() and bond is None
                else 1
            )
        h = VALENCE[x.upper()] - sum(max(1, b) for b in edges.values()) - int(x.islower())
        check(h >= 0 and (i not in chiral or h == chiral[i][1]), "SMILES valence error")
        adj.append(edges)
        hydrogens.append(h)
    if alkenes:
        check(
            len(alkenes) == 2 and adj[alkenes[0][1]][alkenes[1][0]] == 2, "expected one /C=C/ group"
        )
    # PubChem encodes the two six-carbon aromatic rings with alternate
    # single and double bonds. This limited test recognises a six-carbon
    # alternating cycle, so switching the Kekule pattern is allowed.
    cycles = set()

    def trace(path):
        i = path[-1]
        for j, order in adj[i].items():
            if atoms[j] != "C" or order != 1 + (len(path) - 1) % 2:
                continue
            if len(path) == 6:
                if j == path[0]:
                    cycles.add(
                        tuple(
                            sorted(tuple(sorted(pair)) for pair in zip(path, path[1:] + path[:1]))
                        )
                    )
            elif j not in path:
                trace(path + [j])

    for i, x in enumerate(atoms):
        if x == "C":
            trace([i])
    for cycle in cycles:
        for i, j in cycle:
            atoms[i] = atoms[j] = "c"
            adj[i][j] = adj[j][i] = 0
    return atoms, adj, hydrogens, chiral, alkenes


def find_mapping(atoms, graph, h, labels, sdf):
    # Match by element, attached H count and heavy neighbors. Bond order 0
    # accepts either Kekule choice, subject to the one-double-bond test below.
    heavy = [j for j, a in enumerate(labels) if a != "H"]
    check(len(heavy) == len(atoms), "heavy-atom count mismatch")
    possible = {}
    for i, atom in enumerate(atoms):
        env = sorted([atoms[k].upper() for k in graph[i]] + ["H"] * h[i])
        possible[i] = [
            j
            for j in heavy
            if labels[j] == atom.upper() and env == sorted(labels[k] for k in sdf[j])
        ]
    mapping, used = {}, set()

    def match():
        if len(mapping) == len(atoms):
            return True
        i = min(
            (k for k in possible if k not in mapping),
            key=lambda k: (-sum(v in mapping for v in graph[k]), len(possible[k])),
        )
        for j in possible[i]:
            if j in used:
                continue
            if any(
                mapping[k] not in sdf[j] or (order and sdf[j][mapping[k]] != order)
                for k, order in graph[i].items()
                if k in mapping
            ):
                continue
            mapping[i] = j
            used.add(j)
            if match():
                return True
            used.remove(j)
            del mapping[i]
        return False

    check(match(), "no heavy-atom mapping preserves connectivity, H counts and bond orders")
    for i, x in enumerate(atoms):
        if x.islower():
            check(
                sum(sdf[mapping[i]][mapping[k]] == 2 for k, b in graph[i].items() if not b) == 1,
                "invalid aromatic bonds",
            )
    return mapping


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def projected_angle(a, b, c, d):
    # Unsigned angle (degrees) between the terminal substituents after
    # projection orthogonal to the double bond. E approaches 180, Z zero.
    axis = sub(c, b)
    p, q = cross(axis, sub(a, b)), cross(axis, sub(d, c))
    cos_angle = dot(p, q) / sqrt(dot(p, p) * dot(q, q))
    return degrees(acos(max(-1.0, min(1.0, cos_angle))))


def verify(record, row):
    name, labels, xyz, sdf = record
    atoms, graph, h, stereo, alkene = parse_smiles(row["report_smiles"])
    counts = Counter(labels)
    formula = "".join(k + (str(counts[k]) if counts[k] != 1 else "") for k in sorted(counts))
    check(not row.get("formula") or row["formula"] == formula, "formula mismatch")
    check(not row.get("heavy") or int(row["heavy"]) == len(atoms), "heavy count mismatch")
    mapping = find_mapping(atoms, graph, h, labels, sdf)
    check(len(stereo) == 6, "expected six explicitly marked tetrahedral carbons")
    positions = []
    for i, (tag, nh) in stereo.items():
        j = mapping[i]
        # For these noninitial tetrahedral atoms, implicit H may be placed
        # last instead of just after the previous atom (even permutation).
        order = [mapping[k] for k in graph[i]] + [k for k in sdf[j] if labels[k] == "H"]
        check(len(order) == 4 and all(v == 1 for v in sdf[j].values()), "non-tetrahedral atom")
        a, b, c, d = [xyz[k] for k in order]
        # Viewed from neighbor 1, @ orders 2,3,4 anticlockwise, @@ clockwise.
        volume6 = dot(sub(a, d), cross(sub(b, d), sub(c, d)))
        check(
            abs(volume6) > 1e-5 and (volume6 > 0) == (tag == "@"),
            f"{name} SDF atom {j + 1}: coordinate parity contradicts {tag} or is degenerate",
        )
        positions.append(str(j + 1))
    check(bool(alkene) == (name == "DOX-2"), "DOX-2 alone must carry /C=C/")
    angle = ""
    if alkene:
        a, b, c, d = (v for pair in alkene for v in pair)
        check(h[b] == h[c] == 1, "expected one H on each alkene carbon")
        angle = projected_angle(*(xyz[mapping[i]] for i in (a, b, c, d)))
        check(angle > 90, "DOX-2 geometry contradicts E stereochemistry")
        angle = round(angle, 3)
    return [
        name,
        formula,
        len(atoms),
        sum(len(nb) for nb in graph) // 2,
        len(positions),
        " ".join(positions),
        "E" if alkene else "n/a",
        angle,
        "PASS",
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sdf")
    parser.add_argument("csv")
    args = parser.parse_args()
    with open(args.csv, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    records = list(read_sdf(args.sdf))
    expected = ["DOX", "DOX-1", "DOX-2"]
    check(
        sorted(r["compound"] for r in rows) == sorted(r[0] for r in records) == expected,
        "each file must contain each of DOX, DOX-1, DOX-2 exactly once",
    )
    by_name = {r["compound"]: r for r in rows}
    results = [verify(r, by_name[r[0]]) for r in records]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "compound",
            "formula",
            "heavy_atoms",
            "heavy_bonds",
            "matched_tetrahedral_centres",
            "sdf_atom_ids_1_based_in_smiles_order",
            "linker_alkene",
            "linker_angle_degrees",
            "result",
        ]
    )
    out.writerows(results)


if __name__ == "__main__":
    main()
