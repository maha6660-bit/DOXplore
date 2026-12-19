#!/usr/bin/env python3
"""Reproduce the DOXplore structure checks in report sections 2.2 and 3.1.

This combines the project's verify.py and reconstruct.py routines. The offline
checks compare archived InChI records. They do not run the InChI algorithm.
"""

import csv
from pathlib import Path
import re

from verify_geometry import check, find_mapping, parse_smiles, read_sdf, verify

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
OUT = ROOT / "results"
SDF = INPUTS / "DOX_DOX1_DOX2.sdf"
NAMES = ["DOX", "DOX-1", "DOX-2"]

# The nitrogen is the existing sugar amine. Ring indices 2 and 3 are free at
# this position in both DOX strings. Karwt et al., Fig. 1, compounds 4 and 8.
RING = "c2cnc(C)c3c2COC(C)(C)O3"
BRANCH = {"DOX": "N", "DOX-1": "NC(=O)" + RING, "DOX-2": "NC(=O)/C=C/" + RING}


def read_table(name, delimiter=","):
    with (ROOT / "evidence" / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def save_csv(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


def save_text(name, value):
    (OUT / name).write_bytes(value.encode("ascii"))


def check_inputs(refs, sources):
    bare = [row["report_smiles"] for row in refs]
    labels = [f"{smi} {name}" for smi, name in zip(bare, NAMES)]
    check(
        (INPUTS / "report.smi").read_text("ascii").splitlines() == labels,
        "labeled report SMILES mismatch",
    )
    check(
        (INPUTS / "report_smiles.txt").read_text("ascii").splitlines() == bare,
        "unlabeled report SMILES mismatch",
    )
    alternate, compound = (INPUTS / "project_dox.smi").read_text("ascii").split()
    check(compound == "DOX" and alternate != bare[0], "expected a distinct project DOX string")
    for label, expected in [("PubChem CID 31703", bare[0]), ("Handover table", alternate)]:
        archived = [r["smiles"] for r in sources if r["source"] == label and r["compound"] == "DOX"]
        check(archived == [expected], f"parent mismatch in {label}")
    return {"pubchem": bare[0], "project": alternate}


def check_identifiers(refs, records):
    saved = read_table("inchi_1.07.5.tsv", "\t")
    check([r["compound"] for r in saved] == NAMES, "unexpected InChI record order")
    raw = SDF.read_text(encoding="ascii")
    # Remove the pre-existing identifier tags for a separate InChI conversion.
    tag = re.compile(r"^>  <InChIKey>  \(\d+\) *\n([A-Z-]+)\n\n", re.MULTILINE)
    keys = tag.findall(raw)
    check(len(set(keys)) == len(keys) == 3, "expected three unique SDF keys")
    save_text("untagged.sdf", tag.sub("", raw))
    check(list(read_sdf(OUT / "untagged.sdf")) == records, "SDF changed during tag removal")
    rows = [
        [
            "compound",
            "formula",
            "report_key",
            "sdf_tag",
            "saved_converter_key",
            "saved_identifier_check",
        ]
    ]
    for ref, obs, key in zip(refs, saved, keys):
        name = ref["compound"]
        check(
            obs["standard_inchi"].split("/")[:2] == ["InChI=1S", ref["formula"]],
            f"{name} saved InChI formula mismatch",
        )
        check(key == ref["InChIKey"] == obs["standard_inchikey"], f"{name} key mismatch")
        rows.append([name, ref["formula"], ref["InChIKey"], key, obs["standard_inchikey"], "PASS"])
    save_csv("identifiers.csv", rows)


def reconstruct(parents, refs, records):
    rows = [
        [
            "parent_form",
            "compound",
            "formula",
            "heavy_atoms",
            "stereocentres",
            "linker_alkene",
            "coordinate_check",
        ]
    ]
    for form, parent in parents.items():
        check(parent.count("N") == 1 and "n" not in parent, "expected one sugar amine")
        text = []
        for ref, record in zip(refs, records):
            name = ref["compound"]
            smi = parent.replace("N", BRANCH[name], 1)
            if form == "project" and name != "DOX":
                check(smi == ref["report_smiles"], f"{name} differs from the report")
                check(
                    smi.count(BRANCH[name]) == 1 and smi.replace(BRANCH[name], "N") == parent,
                    f"{name} parent restoration failed",
                )
            result = verify(record, dict(ref, report_smiles=smi))
            rows.append([form, name, result[1], result[2], result[4], result[6], result[-1]])
            text.append(f"{smi} {name}\n")
        save_text(f"rebuilt_{form}.smi", "".join(text))
    save_csv("reconstruction.csv", rows)


def compare_sources(sources, refs, records):
    check(
        len(sources) == 23 and len({r["smiles"] for r in sources}) == 8,
        "unexpected representation count",
    )
    rows = [
        [
            "source",
            "field",
            "compound",
            "exact_report_string",
            "formula",
            "matched_stereocentres",
            "linker_alkene",
            "graph_and_3d_match",
        ]
    ]
    for row in sources:
        name = row["compound"]
        i = NAMES.index(name)
        ref = refs[i]
        result = verify(records[i], dict(ref, report_smiles=row["smiles"]))
        rows.append(
            [
                row["source"],
                row["field"],
                name,
                row["smiles"] == ref["report_smiles"],
                result[1],
                result[4],
                result[6],
                result[-1],
            ]
        )
    save_csv("source_comparison.csv", rows)


def negative_controls(refs, records):
    rows = [["compound", "change", "outcome"]]

    def expect_failure(record, row, change, expected):
        try:
            verify(record, row)
        except ValueError as exc:
            check(expected in str(exc), f"unexpected control failure {exc}")
            rows.append([row["compound"], change, "REJECTED"])
        else:
            raise ValueError("negative control accepted: " + change)

    # Change exactly one tetrahedral orientation at a time.
    for ref, record in zip(refs, records):
        s = ref["report_smiles"]
        for j, m in enumerate(re.finditer("@@?", s), 1):
            alt = s[: m.start()] + ("@" if m.group() == "@@" else "@@") + s[m.end() :]
            expect_failure(
                record, dict(ref, report_smiles=alt), f"invert centre {j}", "coordinate parity"
            )
    # Move a substituent to the same side of the DOX-2 alkene in a coordinate copy.
    name, labels, coords, bonds = records[2]
    atoms, graph, h, _, edges = parse_smiles(refs[2]["report_smiles"])
    mapping = find_mapping(atoms, graph, h, labels, bonds)
    a, b, c, d = [mapping[v] for pair in edges for v in pair]
    xyz = coords.copy()
    xyz[d] = tuple(coords[c][j] + coords[a][j] - coords[b][j] for j in range(3))
    expect_failure((name, labels, xyz, bonds), refs[2], "same-side alkene test", "contradicts E")
    check(len(rows) == 20, "unexpected negative control count")
    save_csv("controls.csv", rows)


def main():
    OUT.mkdir(exist_ok=True)
    refs = read_table("reference.csv")
    sources = read_table("representations.csv")
    records = list(read_sdf(SDF))
    check(
        [r["compound"] for r in refs] == [r[0] for r in records] == NAMES,
        "unexpected reference or SDF record order",
    )
    parents = check_inputs(refs, sources)
    check_identifiers(refs, records)
    rows = [
        [
            "compound",
            "formula",
            "heavy_atoms",
            "heavy_bonds",
            "matched_stereocentres",
            "sdf_atom_ids_1_based_in_smiles_order",
            "linker_alkene",
            "linker_angle_degrees",
            "status",
        ]
    ]
    for ref, record in zip(refs, records):
        rows.append(verify(record, ref))
    save_csv("geometry.csv", rows)
    reconstruct(parents, refs, records)
    compare_sources(sources, refs, records)
    negative_controls(refs, records)
    print("Structures PASS. 3 report SMILES and 6 reconstructions matched the SDF.")
    print("Six stereocentres each. DOX-2 linker E. All 19 negative controls rejected.")
    print("Saved Standard InChIKeys agree. No new InChI conversion performed.")


if __name__ == "__main__":
    main()
