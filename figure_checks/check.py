"""Calculate agreement and target overlap in Figures 2 and 4. Python 3.9+, offline.

For each endpoint in each compound, unanimity means every reporting
platform has the same binary call. The second pass changes hERG only.
The S11 map is recorded manually. No target ranking is averaged.
"""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
DRUGS = ("DOX", "DOX-1", "DOX-2")
YES_NO = {"Yes": True, "No": False}


def read(name, count):
    with (ROOT / "inputs" / name).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != count:
        raise ValueError(f"Expected {count} rows in {name}")
    return rows


def save(name, fields, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def pk_call(endpoint, value, rule):
    if endpoint == "BBB penetration":
        return float(value) >= -1
    if endpoint in ("hERG blockade", "P-glycoprotein inhibition"):
        i, ii = [YES_NO[x] for x in value.split("|")]
        return i if endpoint == "hERG blockade" and rule == "I only" else i or ii
    return YES_NO[value]


def lab_call(value):
    if value in ("+", "++", "+++", "-", "--", "---"):
        return value.startswith("+")
    if not 0 <= float(value) <= 1:
        raise ValueError("Expected an ADMETlab probability")
    return float(value) >= 0.5


def agreement():
    panel = read("S1_S9_calls.csv", 13)
    if len({x["endpoint"] for x in panel}) != 13:
        raise ValueError("Repeated endpoint")
    details, totals, bars = [], [], []
    for rule in ("I or II", "I only"):
        results = {"ADME": [], "Toxicity": [], "Overall": []}
        for row in panel:
            endpoint = row["endpoint"]
            unanimous = []
            for drug in DRUGS:
                sw = row["SwissADME " + drug]
                pk = pk_call(endpoint, row["pkCSM " + drug], rule)
                lab = lab_call(row["ADMETlab " + drug])
                votes = [pk, lab] + ([YES_NO[sw]] if sw else [])
                outcome = ("Yes" if pk else "No") if len(set(votes)) == 1 else "Split"
                details.append(
                    [
                        rule,
                        endpoint,
                        drug,
                        sw,
                        "Yes" if pk else "No",
                        "Yes" if lab else "No",
                        outcome,
                    ]
                )
                results[row["group"]].append(outcome)
                results["Overall"].append(outcome)
                unanimous.append(outcome != "Split")
            bars.append([rule, row["group"], endpoint, *map(int, unanimous), sum(unanimous)])
        for group, calls in results.items():
            same = len(calls) - calls.count("Split")
            totals.append(
                [
                    rule,
                    group,
                    calls.count("Yes"),
                    calls.count("No"),
                    same,
                    len(calls),
                    f"{100 * same / len(calls):.1f}",
                ]
            )
            print(f"hERG {rule:<7}  {group:<8} {same}/{len(calls)} ({totals[-1][-1]}%)")
    save(
        "figure2_detail.csv",
        [
            "hERG rule",
            "Endpoint",
            "Compound",
            "SwissADME",
            "pkCSM",
            "ADMETlab",
            "Unanimous outcome",
        ],
        details,
    )
    save("figure2_bars.csv", ["hERG rule", "Group", "Endpoint", *DRUGS, "Agreements of 3"], bars)
    save(
        "figure2_counts.csv",
        [
            "hERG rule",
            "Group",
            "Positive",
            "Negative",
            "Agreements",
            "Comparisons",
            "Agreement percent",
        ],
        totals,
    )


def targets():
    s = read("S10_swiss.csv", 100)
    selected = read("S11_selection.csv", 20)
    p = read("S12_ppb2.csv", 20)
    o = read("S13_origene.csv", 11)
    for rows in (s, p):
        if len({r["chembl_id"] for r in rows}) != len(rows) or [
            int(r["position"]) for r in rows
        ] != list(range(1, len(rows) + 1)):
            raise ValueError("Duplicate ChEMBL ID or missing rank")
    pos = {r["position"]: r for r in s}
    kept = {n for r in selected for n in r["S10_positions"].split("|")}
    if not kept <= pos.keys():
        raise ValueError("Unknown S10 position")
    pp = {r["chembl_id"]: r for r in p}
    names = {r["name"]: r for r in p}
    swiss = {r["accession"]: r for r in s}
    swiss_pp = []
    for r in s:
        match = pp.get(r["chembl_id"])
        if match:
            swiss_pp.append(
                [
                    r["symbol"],
                    r["chembl_id"],
                    r["position"],
                    r["name"],
                    match["position"],
                    match["name"],
                    int(r["position"] in kept),
                ]
            )
    save(
        "figure4_swiss_ppb2.csv",
        ["Symbol", "ChEMBL ID", "S10 row", "S10 name", "S12 rank", "S12 name", "Retained by S11"],
        swiss_pp,
    )
    origene = []
    for r in o:
        a = swiss.get(r["accession"], {})
        b = names[r["S12_name_if_matched"]] if r["S12_name_if_matched"] else {}
        if a and b and a["chembl_id"] != b["chembl_id"]:
            raise ValueError("Check crosswalk for " + r["symbol"])
        origene.append(
            [
                r["symbol"],
                r["accession"],
                r["source_row"],
                a.get("position", ""),
                b.get("position", ""),
                (a or b).get("chembl_id", ""),
                int(a.get("position") in kept),
            ]
        )
    save(
        "figure4_origene.csv",
        [
            "Symbol",
            "Accession",
            "S13 row",
            "S10 row",
            "S12 rank",
            "Matched ChEMBL ID",
            "Retained by S11",
        ],
        origene,
    )
    counts = []
    for scope, filtered in [("Full S10", False), ("S11 selection", True)]:
        pairs = [x[0] for x in swiss_pp if not filtered or x[-1]]
        so = [x[0] for x in origene if x[3] and (not filtered or x[-1])]
        po = [x[0] for x in origene if x[4]]
        triple = sorted(set(so) & set(po))
        for label, symbols in [
            ("Swiss and PPB2", pairs),
            ("Swiss and OriGene", so),
            ("PPB2 and OriGene", po),
            ("All three", triple),
        ]:
            counts.append([scope, label, len(symbols), " | ".join(symbols)])
            print(f"{scope:<14} {label:<18} {len(symbols):>2}  {', '.join(symbols)}")
    save("figure4_counts.csv", ["Swiss scope", "Comparison", "Count", "Symbols"], counts)
    topoisomerases = [r for r in s if r["symbol"] in {"TOP2A", "TOP2B"}]
    save(
        "topoisomerases.csv",
        ["Target", "ChEMBL identifier", "Position in S10", "Retained in S11"],
        [
            [r["symbol"], r["chembl_id"], r["position"], "Yes" if r["position"] in kept else "No"]
            for r in topoisomerases
        ],
    )
    for r in topoisomerases:
        print(r["symbol"], "S10 row", r["position"], "retained by S11:", r["position"] in kept)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    agreement()
    targets()
