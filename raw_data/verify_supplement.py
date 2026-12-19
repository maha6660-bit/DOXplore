"""Check the supplement tables against analysis inputs. Requires only Python 3.9+."""

import argparse
import csv
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
HEADERS = {
    "Table_S1.csv": (47, ["Property", "DOX-2", "DOX-1", "DOX"]),
    "S10.csv": (100, ["No.", "Target name", "Symbol", "Accession", "ChEMBL ID", "Target class"]),
    "S11.csv": (20, ["Shortlisted candidate", "Position in S10", "ChEMBL ID in S10"]),
    "S12.csv": (20, ["Rank", "ChEMBL ID", "Common name"]),
    "S13.csv": (
        10,
        [
            "Target Name",
            "UniProt ID",
            "Method(s) Supporting",
            "Predicted Affinity",
            "Confidence Score",
            "Biological Role",
        ],
    ),
}
S13_IMAGE_SHA256 = "7301ce3eebae02148df19aeabd20e7271e9d9e0198c68fd997301631e5f55ba4"


def require(test, message):
    if not test:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.reader(fp))


def validate_layout(tables):
    for name, (nrows, header) in HEADERS.items():
        data = tables[name]
        require(len(data) == nrows + 1, f"{name}: expected {nrows} data rows")
        require(data[0] == header, f"{name}: unexpected headings")
        require(all(len(row) == len(header) for row in data), f"{name}: wrong column count")


def from_docx(path):
    """Read four Word tables. S13 is a manually transcribed image."""
    with ZipFile(path) as doc:
        root = ET.fromstring(doc.read("word/document.xml"))
        require(
            any(
                hashlib.sha256(doc.read(item)).hexdigest() == S13_IMAGE_SHA256
                for item in doc.namelist()
                if item.startswith("word/media/")
            ),
            "The S13 image differs from the original. Inspect it manually.",
        )
    word_tables = root.findall("./{*}body/{*}tbl")
    require(len(word_tables) == 4, "Expected four editable tables in the corrected supplement")
    tables = {}
    for name, table in zip(HEADERS, word_tables):
        tables[name] = [
            [
                "".join(t.text or "" for t in cell.findall(".//{*}t")).strip()
                for cell in row.findall("{*}tc")
            ]
            for row in table.findall("{*}tr")
        ]
    # The source uses both true subscripts and subscript font formatting.
    digits = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
    tables["Table_S1.csv"][1] = [s.translate(digits) for s in tables["Table_S1.csv"][1]]
    tables["S13.csv"] = read_csv(HERE / "S13.csv")
    validate_layout(tables)
    return tables


def compare(expected, actual, label):
    require(len(expected) == len(actual), f"{label}: row count mismatch")
    for i, (left, right) in enumerate(zip(expected, actual), 1):
        require(left == right, f"{label}, row {i}: {left!r} differs from {right!r}")


def crosscheck(tables, inputs):
    """Compare all S10–S13 target records and the 21 binary SwissADME calls."""
    s1, s10, s11, s12, s13 = [tables[name][1:] for name in HEADERS]
    by_property = {r[0]: r[1:] for r in s1}
    required = {
        "BBB penetration": "BBB permeant",
        "P-glycoprotein substrate": "P-gp substrate",
        **{
            f"{cyp} inhibition": f"{cyp} inhibitor"
            for cyp in ("CYP1A2", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A4")
        },
    }
    with (inputs / "S1_S9_calls.csv").open(encoding="utf-8-sig", newline="") as fp:
        rows = list(csv.DictReader(fp))
    seen = []
    for row in rows:
        label = row["endpoint"]
        values = [row["SwissADME " + drug] for drug in tables["Table_S1.csv"][0][1:]]
        if label in required:
            require(values == by_property[required[label]], f"SwissADME differs for {label}")
            seen.append(label)
        else:
            require(not any(values), f"Unexpected SwissADME entries for {label}")
    require(sorted(seen) == sorted(required), "Missing or duplicate SwissADME endpoint")
    compare(
        [[a, b, c, d.replace(" & ", "&"), e] for a, b, c, d, e, _ in s10],
        read_csv(inputs / "S10_swiss.csv")[1:],
        "S10",
    )
    by_position = {r[0]: r[4] for r in s10}
    selection = []
    for label, positions, ids in s11:
        positions = positions.split(", ")
        require(
            [by_position[i] for i in positions] == ids.split(", "),
            f"S11: ChEMBL mismatch for {label}",
        )
        selection.append([label, "|".join(positions)])
    compare(selection, read_csv(inputs / "S11_selection.csv")[1:], "S11")
    compare(s12, read_csv(inputs / "S12_ppb2.csv")[1:], "S12")
    # S13 names complexes and family members. Symbols are project annotations.
    symbols = [
        "DHODH",
        "MT-ND1",
        "UQCRC1",
        "BCL2",
        "BCL2L1",
        "AKT1",
        "GPX4",
        "VDAC1",
        "SOD2",
        "MAPK8",
        "ABCB1",
    ]
    records = []
    for number, (label, accessions, *_) in enumerate(s13, 1):
        if number == 4:
            require(label == "BCL2 family proteins (BCL2, BCL-XL)", "Check S13 row 4")
            labels = ["BCL2 family proteins (BCL2)", "BCL2 family proteins (BCL-XL)"]
        else:
            labels = [label.removesuffix(" (DHODH)")]
        ids = accessions.split(", ")
        require(len(ids) == len(labels), f"S13: unexpected accession count in row {number}")
        for name, accession in zip(labels, ids):
            records.append([str(number), name, accession, symbols[len(records)]])
    compare(records, [r[:4] for r in read_csv(inputs / "S13_origene.csv")[1:]], "S13")
    swiss_symbols = {r[3]: r[2] for r in s10}
    for _, label, accession, symbol in records:
        if accession in swiss_symbols:
            require(swiss_symbols[accession] == symbol, f"S10/S13: mismatch for {label}")
    print(
        "Verified 21 SwissADME calls, 100 Swiss targets, 20 shortlist labels, "
        "20 PPB2 entries and 11 OriGene accessions."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=HERE.parent / "figure_checks" / "inputs")
    parser.add_argument("--docx", type=Path, help="Optional corrected supplementary Word document")
    parser.add_argument("--export", type=Path, help="Export to a new folder. Requires --docx.")
    args = parser.parse_args()
    if args.export and not args.docx:
        parser.error("--export needs --docx")
    tables = {name: read_csv(HERE / name) for name in HEADERS}
    validate_layout(tables)
    crosscheck(tables, args.inputs)
    if args.docx:
        source = from_docx(args.docx)
        for name in tuple(HEADERS)[:4]:
            compare(tables[name], source[name], name)
        print("All four Word tables match. Original S13 image identified by SHA-256.")
        if args.export:
            args.export.mkdir(parents=True, exist_ok=False)
            for name, rows in source.items():
                with (args.export / name).open("w", encoding="utf-8", newline="") as fp:
                    csv.writer(fp, lineterminator="\n").writerows(rows)
            print("Exported the four extracted tables and the supplied S13 transcription.")


if __name__ == "__main__":
    main()
