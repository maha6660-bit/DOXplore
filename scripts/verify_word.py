"""Optional comparison against the two corrected Word files, kept outside the repository."""

import csv
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import sys

ROOT = Path(__file__).resolve().parents[1]


def check_media(doc, files):
    images = {doc.read(k) for k in doc.namelist() if k.startswith("word/media/")}
    for path in files:
        if path.read_bytes() not in images:
            raise ValueError(
                f"Missing or recompressed image: {path.name}. Check the original Word file."
            )


def main(report, supplement):
    with ZipFile(report) as doc:
        root = ET.fromstring(doc.read("word/document.xml"))
        text = "\n".join(
            "".join(t.text or "" for t in p.findall(".//{*}t")) for p in root.findall(".//{*}p")
        )
        with (ROOT / "structures/evidence/reference.csv").open(
            encoding="utf-8-sig", newline=""
        ) as f:
            for row in csv.DictReader(f):
                for field in ("report_smiles", "InChIKey"):
                    if row[field] not in text:
                        raise ValueError(f"Report differs for {row['compound']} {field}")
        check_media(doc, [ROOT / "figures" / f"Figure_{i}.png" for i in range(1, 5)])
    with ZipFile(supplement) as doc:
        check_media(
            doc,
            [
                ROOT / "evidence" / f"S{i:02d}.{'jpeg' if i in (7, 8, 9) else 'png'}"
                for i in [*range(1, 10), 13]
            ],
        )
    print(
        "Word check passed for three SMILES and keys, four report figures and ten supplement images."
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
