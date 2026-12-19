"""Rebuild the selected ADMET panel, continuous contrasts and Figure 1/3 values.

Only the rows in the report's supplement are used. The external 72 h measurements
are published values, not predictions. Run from any directory with Python 3.9+.
"""

import csv
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
DRUGS = ("DOX", "DOX-1", "DOX-2")
CYP = ("CYP1A2", "CYP2C19", "CYP2C9", "CYP2D6")


def read(name, delimiter=","):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def save(name, header, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def by_endpoint(name, key):
    records = read(name)
    data = {row[key]: [row[drug] for drug in DRUGS] for row in records}
    require(len(records) == len(data), f"Duplicate endpoint in {name}")
    return data


def source_checks(sw, pk):
    # A second archived table lets us check Table S1 independently of formatting.
    saved = {r["Compound"]: r for r in read("evidence/S1_S3_SwissADME.csv")}
    aliases = {"P-gp substrate": "Pgp substrate", "MW (g/mol)": "MW", "TPSA (Å²)": "TPSA"}
    for prop, values in sw.items():
        for drug, value in zip(DRUGS, values):
            src = saved[drug][aliases.get(prop, prop)]
            if src != value:
                require(
                    Decimal(src) == Decimal(value), f"SwissADME {drug} {prop}: {src} vs {value}"
                )
    require(len(pk) == 36, "Expected six descriptors and 30 pkCSM outputs")
    s10 = read("figure_checks/inputs/S10_swiss.csv")
    export = read("evidence/S10_SwissTargetPrediction.csv")
    require(len(export) == len(s10) == 100, "S10 length")
    for i, (a, b) in enumerate(zip(s10, export), 1):
        for x, y in [
            ("chembl_id", "ChEMBL ID"),
            ("accession", "Uniprot ID"),
            ("symbol", "Common name"),
            ("name", "Target"),
        ]:
            require(a[x].strip() == b[y].strip(), f"S10 row {i}: {x}")
    s12 = read("figure_checks/inputs/S12_ppb2.csv")
    pp = read("evidence/S12_PPB2_ECfp4.tsv", "\t")
    require(len(pp) == len(s12) == 20, "S12 length")
    for a, b in zip(s12, pp):
        b = {k.strip(): v.strip() for k, v in b.items()}
        require(
            (a["position"], a["chembl_id"], a["name"])
            == (b["Rank"], b["ChEMBL ID"], b["Common name"]),
            f"S12 row {a['position']}",
        )
    print(f"Checked all {len(sw)} SwissADME rows, 100 Swiss targets and 20 PPB2 ranks.")


def panel(sw, pk, lab):
    # Map source labels explicitly so model variants cannot silently replace one another.
    names = [
        ("BBB penetration", "BBB permeant", "BBB permeability", "BBB"),
        *[(x + " inhibition", x + " inhibitor", x + " inhibitor", x + " inhibitor") for x in CYP],
        ("P-glycoprotein substrate", "P-gp substrate", "P-glycoprotein substrate", "Pgp substrate"),
        ("CYP3A4 inhibition", "CYP3A4 inhibitor", "CYP3A4 inhibitor", "CYP3A4 inhibitor"),
        (
            "P-glycoprotein inhibition",
            "",
            ("P-glycoprotein I inhibitor", "P-glycoprotein II inhibitor"),
            "Pgp inhibitor",
        ),
        ("CYP3A4 substrate", "", "CYP3A4 substrate", "CYP3A4 substrate"),
        ("hERG blockade", "", ("hERG I inhibitor", "hERG II inhibitor"), "hERG Blockers"),
        ("Ames mutagenicity", "", "AMES toxicity", "AMES Toxicity"),
        ("Hepatotoxicity", "", "Hepatotoxicity", "Human Hepatotoxicity"),
        ("Skin sensitisation", "", "Skin Sensitisation", "Skin Sensitization"),
    ]
    fields = ["group", "endpoint"] + [
        f"{platform} {drug}" for platform in ("SwissADME", "pkCSM", "ADMETlab") for drug in DRUGS
    ]
    records = []
    for number, (label, s, k, a) in enumerate(names):
        pk_values = (
            ["|".join(pair) for pair in zip(pk[k[0]], pk[k[1]])] if isinstance(k, tuple) else pk[k]
        )
        records.append(
            ["ADME" if number < 9 else "Toxicity", label]
            + (sw[s] if s else [""] * 3)
            + pk_values
            + lab[a]
        )
    save("panel_from_sources.csv", fields, records)
    original = read("figure_checks/inputs/S1_S9_calls.csv")
    rebuilt = read("results/panel_from_sources.csv")
    require(len(original) == len(rebuilt) == 13, "Wrong panel size")
    for a, b in zip(original, rebuilt):
        require(
            a == b,
            f"Mismatch in {a['endpoint']}: {[(k, a[k], b.get(k)) for k in a if a[k] != b.get(k)]}",
        )
    print("All 13 panel rows agree with the separate Figure 2 input.")


def properties(sw, pk, lab):
    rows = [
        ("Consensus log P", "SwissADME", sw["Consensus Log P"]),
        ("ESOL log S", "SwissADME", sw["ESOL Log S"]),
        ("P-gp substrate", "SwissADME", sw["P-gp substrate"]),
        ("Log S", "pkCSM", pk["Water solubility"]),
        ("P-gp substrate", "pkCSM", pk["P-glycoprotein substrate"]),
        ("CYP3A4 inhibitor", "pkCSM", pk["CYP3A4 inhibitor"]),
        ("hERG I inhibitor", "pkCSM", pk["hERG I inhibitor"]),
        ("hERG II inhibitor", "pkCSM", pk["hERG II inhibitor"]),
        ("Ames mutagenicity", "pkCSM", pk["AMES toxicity"]),
        ("Log S", "ADMETlab 3.0", lab["logS"]),
        ("Plasma clearance (mL/min/kg)", "ADMETlab 3.0", lab["CL plasma"]),
        ("hERG blocker score", "ADMETlab 3.0", lab["hERG Blockers"]),
        ("Ames mutagenicity score", "ADMETlab 3.0", lab["AMES Toxicity"]),
        ("SR-MMP class", "ADMETlab 3.0", lab["SR-MMP"]),
    ]
    save("figure1_values.csv", ["Property", "Source", *DRUGS], [[k, s, *v] for k, s, v in rows])
    clearance = [f"{10 ** float(x):.3f}" for x in pk["Total Clearance"]]
    extra = [
        ["SwissADME", "MW (g/mol)", *sw["MW (g/mol)"]],
        ["SwissADME", "TPSA (Å²)", *sw["TPSA (Å²)"]],
        ["SwissADME", "Consensus log P", *sw["Consensus Log P"]],
        ["pkCSM", "Log P", *pk["LogP"]],
        ["ADMETlab 3.0", "Log P", *lab["logP"]],
        ["pkCSM", "Total clearance (log10 mL/min/kg)", *pk["Total Clearance"]],
        ["pkCSM", "Total clearance (mL/min/kg)", *clearance],
        ["ADMETlab 3.0", "Plasma clearance (mL/min/kg)", *lab["CL plasma"]],
        ["ADMETlab 3.0", "T1/2 (h)", *lab["T1/2"]],
        ["ADMETlab 3.0", "BSEP inhibitor", *lab["BSEP inhibitor"]],
        ["ADMETlab 3.0", "SR-MMP", *lab["SR-MMP"]],
    ]
    save("profiles.csv", ["Platform", "Property", *DRUGS], extra)
    differences = []
    for tool, source, key in [
        ("SwissADME", sw, "ESOL Log S"),
        ("pkCSM", pk, "Water solubility"),
        ("ADMETlab 3.0", lab, "logS"),
        ("SwissADME", sw, "Consensus Log P"),
        ("SwissADME", sw, "TPSA (Å²)"),
    ]:
        parent, one, two = values = list(map(Decimal, source[key]))
        differences.append(
            [tool, key, one - parent, two - parent, two - one, max(values) - min(values)]
        )
    save(
        "contrasts.csv",
        [
            "Platform",
            "Property",
            "DOX-1 minus DOX",
            "DOX-2 minus DOX",
            "DOX-2 minus DOX-1",
            "Range across all three",
        ],
        differences,
    )
    print("pkCSM total clearance (mL/min/kg), DOX / DOX-1 / DOX-2:", ", ".join(clearance))


def experimental():
    data = by_endpoint("literature/Karwt_2024_Table1.csv", "measure")
    indices = data["HSF/MCF-7 published SI"]
    require(indices[2].startswith(">"), "DOX-2 loses its published lower bound")
    # Keep the published SI. Rounded IC50 values cannot reproduce every published SI.
    labels = [
        "Skin fibroblast IC50 (µM)",
        "MCF-7 IC50 (µM)",
        "Selectivity index, fibroblast / MCF-7",
    ]
    save(
        "figure3_values.csv",
        ["Measurement", *DRUGS],
        [
            [label, *data[name]]
            for label, name in zip(labels, ("HSF IC50", "MCF-7 IC50", "HSF/MCF-7 published SI"))
        ],
    )
    lower = Decimal(indices[2][1:])
    denominator = Decimal(indices[1])
    bound = lower / denominator
    save(
        "selectivity.csv",
        [
            "Ratio",
            "Numerator (lower bound)",
            "Denominator",
            "Relation",
            "Conservative whole-number lower bound",
        ],
        [["DOX-2 SI / DOX-1 SI", lower, denominator, ">", int(bound)]],
    )
    print(f"Published selectivity indices: {', '.join(indices)}. DOX-2 / DOX-1 > {int(bound)}.")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    swiss = by_endpoint("raw_data/Table_S1.csv", "Property")
    pkcsm = by_endpoint("evidence/S4_S6_pkCSM.csv", "Endpoint")
    admetlab = by_endpoint("evidence/S7_S9_ADMETlab.csv", "Endpoint")
    source_checks(swiss, pkcsm)
    panel(swiss, pkcsm, admetlab)
    properties(swiss, pkcsm, admetlab)
    experimental()
