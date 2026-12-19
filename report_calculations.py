"""Recalculate the supporting comparisons in report sections 3.2–3.4 and 4.1.

Run via run_all.py after the endpoint classifications have been rebuilt.
The CSV lists the arithmetic and the archived input labels behind each result.
"""

import csv
from decimal import Decimal as D, ROUND_HALF_UP

from scripts.profiles import DRUGS, ROOT, by_endpoint, read, require

SWISS = "raw_data/Table_S1.csv"
PK = "evidence/S4_S6_pkCSM.csv"
LAB = "evidence/S7_S9_ADMETlab.csv"
CALLS = "figure_checks/results/figure2_detail.csv"
STUDY = "literature/Karwt_2024_Table1.csv"
OUT = ROOT / "report_calculations.csv"
LOGP = ("iLOGP", "XLOGP3", "WLOGP", "MLOGP", "Silicos-IT Log P")
LIMIT = D("0.05")


def fmt(value, places):
    return str(value.quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP))


def spread(values):
    return max(values) - min(values)


def physical(log_value):
    return D(10) ** D(log_value)


def properties(rows, sw, pk, lab):
    parent, one, two = map(D, sw["Consensus Log P"])
    delta = [one - parent, two - parent]
    rows.append(("3.2", "Consensus log P increase", "Derivatives vs DOX",
                 f"{fmt(min(delta), 1)} to {fmt(max(delta), 1)}", "log units",
                 f"{one} and {two} minus {parent}", "Table S1"))
    for i, drug in enumerate(DRUGS):
        methods = [D(sw[key][i]) for key in LOGP]
        rows.append(("3.2", "SwissADME log P spread", drug, fmt(spread(methods), 2),
                     "log units", f"max {max(methods)} minus min {min(methods)} of 5", "Table S1"))

    # Convert logged values once. Form ratios BEFORE rounding either operand.
    for key, label, unit, digits, other in [
        ("VDss (human)", "Volume of distribution", "L/kg", 5, "VDss (L/kg)"),
        ("Total Clearance", "Total clearance", "mL/min/kg", 3, "CL plasma"),
        ("Oral Rat Chronic Toxicity (LOAEL)", "Chronic oral rat LOAEL", "mg/kg/day", 1, None),
        ("Max. tolerated dose (human)", "Human maximum tolerated dose", "mg/kg/day", 2, None),
    ]:
        ratios = []
        for i, drug in enumerate(DRUGS):
            log = pk[key][i]
            value = physical(log)
            rows.append(("3.2", "pkCSM " + label, drug, fmt(value, digits), unit,
                         f"10^({log})", "S4-S6"))
            if other:
                numerator = D(lab[other][i])
                ratio = numerator / value
                # The clearance range in section 3.2 refers to the derivatives only.
                if key != "Total Clearance" or drug != "DOX":
                    ratios.append(ratio)
                rows.append(("3.2", f"ADMETlab {other} / pkCSM {key}", drug, fmt(ratio, 3),
                             "fold", f"{numerator} / 10^({log})", "S4-S9"))
        if ratios:
            volume = key == "VDss (human)"
            title = "Distribution ratio range" if volume else "Plasma / total clearance range"
            bounds = f"{fmt(min(ratios), 0)} to {fmt(max(ratios), 0)}"
            rows.append(("3.2", title, "All three" if volume else "Derivatives only", bounds,
                         "fold", "Min to max of unrounded ratios", "S4-S9"))

    for key, title, unit, digits in [
        ("T1/2", "Predicted half-life", "h", 1),
        ("hERG Blockers", "General hERG score", "score", 3),
    ]:
        values = list(map(D, lab[key]))
        rows.append(("3.2", title, "All three",
                     f"{fmt(min(values), digits)} to {fmt(max(values), digits)}", unit,
                     "Min to max of " + ", ".join(lab[key]), "S7-S9"))
    endpoints = ("AMES Toxicity", "Human Hepatotoxicity", "Skin Sensitization")
    values = [D(x) for key in endpoints for x in lab[key]]
    rows.append(("3.2", "Ames, liver and skin scores", "All three",
                 f"{sum(x > D('0.99') for x in values)} of {len(values)}",
                 "scores >0.99", f"Minimum {min(values)}", "S7-S9"))


def toxicity(rows, details, lab):
    # Archived classification block from general hERG through HEK293, inclusive.
    # BCF and the continuous ecotoxicity measurements are outside this block.
    labels = list(lab)
    selected = labels[labels.index("hERG Blockers"):labels.index("Hek293 Cytotoxicity") + 1]
    require(len(selected) == 20 and "hERG Blockers (10um)" in selected, "Toxicity block")
    changes = []
    for key in selected:
        parent, _, two = map(D, lab[key])
        delta = two - parent
        changes.append(delta)
        details.append(("3.2", key, "DOX-2 minus DOX", fmt(delta, 3), "score change",
                        f"{two} minus {parent}", "S7-S9"))
    large = [v for v in changes if abs(v) > LIMIT]
    rows.append(("3.2", "Absolute toxicity change >0.05", "DOX-2 vs DOX",
                 f"{len(large)} of {len(changes)}", "scores",
                 f"{sum(v < 0 for v in large)} lower and {sum(v > 0 for v in large)} higher", "S7-S9"))


def calls(rows, details, pk):
    grouped = {}
    for record in read(CALLS):
        if record["hERG rule"] != "I or II":
            continue
        drugs = grouped.setdefault(record["Endpoint"], {})
        require(record["Compound"] not in drugs, "Duplicate compound in panel")
        drugs[record["Compound"]] = record
    require(len(grouped) == 13 and all(set(g) == set(DRUGS) for g in grouped.values()),
            "Expected the primary 13-by-3 panel")
    for platform in ("SwissADME", "pkCSM", "ADMETlab"):
        pairs = []
        for endpoint, drugs in grouped.items():
            values = [drugs[drug][platform] for drug in DRUGS]
            if not any(values):
                continue
            require(set(values) <= {"Yes", "No"}, f"Incomplete {platform} {endpoint}")
            pairs.append((endpoint, values[1], values[2]))
        matches(rows, details, platform + " panel", pairs, "Primary calls")
    binary = [(key, one, two) for key, (parent, one, two) in pk.items()
              if {parent, one, two} <= {"Yes", "No"}]
    matches(rows, details, "pkCSM full binary output", binary, "S4-S6")


def matches(rows, details, label, pairs, source):
    count = sum(one == two for _, one, two in pairs)
    rows.append(("3.3", label, "DOX-1 vs DOX-2", f"{count} of {len(pairs)}", "matches",
                 "Identical classifications among reported pairs", source))
    for key, one, two in pairs:
        details.append(("3.3", key, label, "Match" if one == two else "Different",
                        "binary call", f"DOX-1 {one}, DOX-2 {two}", source))


def lower_bound(numerator, denominator):
    require(numerator.startswith(">") and D(denominator) > 0, "Expected a positive lower bound")
    # Truncate a positive bound so that the whole-number inequality remains true.
    return ">" + str(int(D(numerator[1:]) / D(denominator)))


def experimental(rows):
    # Preserve the published selectivity indices instead of dividing rounded means.
    study = by_endpoint(STUDY, "measure")
    for section, key, ref in [("3.3", "HSF IC50", 1), ("3.4", "HSF IC50", 0),
                              ("4.1", "HSF/MCF-7 published SI", 1)]:
        two = study[key][2]
        base = study[key][ref]
        rows.append((section, key, "DOX-2 / " + DRUGS[ref], lower_bound(two, base),
                     "fold", f"{two} / {base}, lower bound rounded down", "Karwt et al. Table 1"))


def validate(rows, details):
    """Regression checks against the report, independent of the file checksums."""
    results = {(label, comparison): value for _, label, comparison, value, *_ in rows}
    require(len(results) == len(rows), "Duplicate summary calculation")
    expected = {
        ("Consensus log P increase", "Derivatives vs DOX"): "1.4 to 1.9",
        ("SwissADME log P spread", "DOX"): "4.47",
        ("SwissADME log P spread", "DOX-2"): "6.88",
        ("Distribution ratio range", "All three"): "109 to 873",
        ("Plasma / total clearance range", "Derivatives only"): "26 to 37",
        ("pkCSM Chronic oral rat LOAEL", "DOX"): "135.8",
        ("pkCSM Chronic oral rat LOAEL", "DOX-2"): "254.7",
        ("pkCSM Human maximum tolerated dose", "DOX"): "0.82",
        ("pkCSM Human maximum tolerated dose", "DOX-2"): "0.50",
        ("Predicted half-life", "All three"): "3.5 to 4.2",
        ("General hERG score", "All three"): "0.133 to 0.169",
        ("Ames, liver and skin scores", "All three"): "9 of 9",
        ("Absolute toxicity change >0.05", "DOX-2 vs DOX"): "5 of 20",
        ("SwissADME panel", "DOX-1 vs DOX-2"): "6 of 7",
        ("pkCSM panel", "DOX-1 vs DOX-2"): "13 of 13",
        ("ADMETlab panel", "DOX-1 vs DOX-2"): "13 of 13",
        ("pkCSM full binary output", "DOX-1 vs DOX-2"): "16 of 16",
        ("HSF IC50", "DOX-2 / DOX-1"): ">34",
        ("HSF IC50", "DOX-2 / DOX"): ">178",
        ("HSF/MCF-7 published SI", "DOX-2 / DOX-1"): ">78",
    }
    for key, value in expected.items():
        require(results[key] == value, f"{key}: expected {value}, got {results[key]}")
    scores = {r[1]: D(r[3]) for r in details if r[4] == "score change"}
    require(len(scores) == 20 and sum(x < -LIMIT for x in scores.values()) == 5,
            "All five toxicity differences above the threshold should be negative")
    require(scores["Hek293 Cytotoxicity"] == D("0.006"), "HEK293 difference")
    differences = [(r[1], r[2]) for r in details if r[3] == "Different"]
    require(differences == [("P-glycoprotein substrate", "SwissADME panel")],
            "Unexpected derivative mismatch")


def main():
    rows, details = [], []
    sw = by_endpoint(SWISS, "Property")
    pk = by_endpoint(PK, "Endpoint")
    lab = by_endpoint(LAB, "Endpoint")
    properties(rows, sw, pk, lab)
    toxicity(rows, details, lab)
    calls(rows, details, pk)
    experimental(rows)
    validate(rows, details)
    with OUT.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["Section", "Calculation", "Comparison", "Result", "Unit", "How calculated", "Source"])
        writer.writerows(rows)
        writer.writerows(details)
    for _, label, comparison, value, unit, method, _ in rows:
        print(f"  {label} | {comparison} | {value} {unit} | {method}")
    print(f"Saved {len(rows)} comparisons and {len(details)} endpoint rows to {OUT.name}.")


if __name__ == "__main__":
    main()
