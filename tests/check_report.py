"""Regression checks for the corrected report. Expected values are confined to checks."""

import csv
import sys
from pathlib import Path
from decimal import Decimal as D
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figure_checks"))
from check import lab_call, pk_call  # noqa: E402


def check(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def read(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def main():
    # Unit tests cover the boundaries even if no sample observation lies there.
    check(
        not lab_call("0.4999") and lab_call("0.5") and lab_call("+") and not lab_call("--"),
        "ADMETlab cutoff",
    )
    check(
        pk_call("BBB penetration", "-1", "I or II")
        and not pk_call("BBB penetration", "-1.01", "I or II"),
        "log BB cutoff",
    )
    check(
        pk_call("hERG blockade", "No|Yes", "I or II")
        and not pk_call("hERG blockade", "No|Yes", "I only"),
        "hERG rule",
    )
    check(
        pk_call("P-glycoprotein inhibition", "No|Yes", "I only"),
        "hERG sensitivity must not alter P-gp",
    )
    geo = read("structures/results/geometry.csv")
    check(
        [row["formula"] for row in geo] == ["C27H29NO11", "C38H40N2O14", "C40H42N2O14"],
        "§3.1 formulas",
    )
    check(
        all(row["matched_stereocentres"] == "6" and row["status"] == "PASS" for row in geo)
        and geo[-1]["linker_alkene"] == "E",
        "§3.1 stereo",
    )
    rows = read("results/profiles.csv")
    profiles = {
        (x["Platform"], x["Property"]): [x[d] for d in ("DOX", "DOX-1", "DOX-2")] for x in rows
    }
    check(
        profiles["pkCSM", "Total clearance (mL/min/kg)"] == ["9.572", "0.294", "0.286"],
        "§3.2 total clearance",
    )
    check(
        profiles["ADMETlab 3.0", "Plasma clearance (mL/min/kg)"] == ["14.244", "7.663", "10.461"],
        "§3.2 plasma clearance",
    )
    check(
        profiles["ADMETlab 3.0", "BSEP inhibitor"] == ["---", "+", "+++"]
        and profiles["ADMETlab 3.0", "SR-MMP"] == ["+++", "+", "--"],
        "§§3.2 and 3.4 categories",
    )
    check(
        all(
            list(map(D, values)) == sorted(set(map(D, values)))
            for (_, k), values in profiles.items()
            if k in ("Consensus log P", "Log P")
        ),
        "§3.3 three log P orderings",
    )
    differences = read("results/contrasts.csv")
    check(
        [D(r["DOX-2 minus DOX-1"]) for r in differences[-2:]] == [D("0.46"), 0],
        "§4.1 log P and TPSA",
    )
    check(D(differences[1]["Range across all three"]) == D("0.043"), "§3.2 pkCSM log S range")
    counts = read("figure_checks/results/figure2_counts.csv")
    fields = ["Positive", "Negative", "Agreements", "Comparisons", "Agreement percent"]
    check(
        [tuple(r[f] for f in fields) for r in counts]
        == [
            ("2", "16", "18", "27", "66.7"),
            ("0", "0", "0", "12", "0.0"),
            ("2", "16", "18", "39", "46.2"),
            ("2", "16", "18", "27", "66.7"),
            ("0", "3", "3", "12", "25.0"),
            ("2", "19", "21", "39", "53.8"),
        ],
        "§3.3 agreement totals",
    )
    detail = read("figure_checks/results/figure2_detail.csv")
    a, b = detail[:39], detail[39:]
    check(len(a) == len(b) == 39 and len(set(r["Endpoint"] for r in a)) == 13, "§2.9 panel shape")
    for r in detail:
        calls = set(r[f] for f in ("SwissADME", "pkCSM", "ADMETlab") if r[f])
        check(
            r["Unanimous outcome"] == (next(iter(calls)) if len(calls) == 1 else "Split"),
            "Platform voting",
        )
    changed = [
        x["Endpoint"] for x, y in zip(a, b) if x["Unanimous outcome"] != y["Unanimous outcome"]
    ]
    check(changed == ["hERG blockade"] * 3, "§4.2 only hERG changed")
    fully_negative = Counter(
        x["Endpoint"]
        for x in a
        if x["Endpoint"].startswith("CYP") and x["Unanimous outcome"] == "No"
    )
    repeated = sum(n for n in fully_negative.values() if n == 3)
    check(repeated == 12, "§4.1 repeated negative CYP calls")
    exp = read("results/figure3_values.csv")[-1]
    check(
        [exp[d] for d in ("DOX", "DOX-1", "DOX-2")] == ["16.45", "3.32", ">260"],
        "§3.4 reported indices",
    )
    ratio = read("results/selectivity.csv")[0]
    bound = ratio["Relation"] + ratio["Conservative whole-number lower bound"]
    check(bound == ">78", "§4.1 lower bound")
    targets = read("figure_checks/results/figure4_counts.csv")
    check(
        [r["Count"] for r in targets] == ["10", "4", "1", "1", "0", "0", "1", "0"],
        "§3.5 intersections",
    )
    check(targets[3]["Symbols"] == targets[6]["Symbols"] == "ABCB1", "§3.5 target identity")
    topo = read("figure_checks/results/topoisomerases.csv")
    check(
        [(x["Target"], x["Position in S10"], x["Retained in S11"]) for x in topo]
        == [("TOP2A", "1", "No"), ("TOP2B", "6", "No")],
        "§3.5 TOP2A/B positions",
    )
    summary = [
        ["§3.1", "Report structures matching the SDF", sum(x["status"] == "PASS" for x in geo)],
        ["§3.2", "pkCSM log S range", differences[1]["Range across all three"]],
    ]
    for r in counts:
        summary.append(
            [
                "§3.3",
                f"{r['Group']} agreement, hERG {r['hERG rule']}",
                f"{r['Agreements']}/{r['Comparisons']} ({r['Agreement percent']}%)",
            ]
        )
    summary.append(
        [
            "§3.4",
            "Reported SI, DOX / DOX-1 / DOX-2",
            " / ".join(exp[x] for x in ("DOX", "DOX-1", "DOX-2")),
        ]
    )
    for r in targets:
        result = r["Count"] + (" (" + r["Symbols"] + ")" if r["Count"] == "1" else "")
        summary.append(["§3.5", r["Swiss scope"] + ", " + r["Comparison"], result])
    summary.extend(
        [
            ["§4.1", "Repeated negative calls for four CYP inhibition endpoints", repeated],
            ["§4.1", "DOX-2 / DOX-1 published SI ratio", bound],
            ["§4.2", "Changed cells under hERG I alone", len(changed)],
        ]
    )
    with (ROOT / "results" / "summary.csv").open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [["Section", "Comparison", "Result"]] + summary
        )
    print("Report checks passed. See results/summary.csv.")


if __name__ == "__main__":
    main()
