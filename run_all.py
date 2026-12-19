"""Reproduce DOXplore from the archived evidence. No network calls."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def run(script, *args):
    subprocess.run(
        [sys.executable, "-B", "-X", "utf8", str(ROOT / script), *args], cwd=ROOT, check=True
    )


def verify(manifest):
    lines = (ROOT / manifest).read_text(encoding="utf-8").splitlines()
    for line in lines:
        expected, filename = line.split("  ", 1)
        path = ROOT / filename
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"File missing or changed: {filename}. Compare with a clean copy.")
    print(f"Verified {len(lines)} files against {manifest}.", flush=True)


def verify_pdfs(paths):
    """Identify the two approved exports without requiring a PDF reader or the source DOCX."""
    # Allow the original exports and the two matching copies downloaded from Library.
    # Each entry is a full-file SHA-256. A different export or annotation will fail.
    expected = {
        "report": {
            "83bf8c54628d4e8df1460fd0509e4348c0f570b52e4747d2b41d56e195dc08c9",
            "296169944016d2e6d59a5027cddd8d64e08b98b3d5970bb039aa6339881dc66a",
        },
        "supplement": {
            "d90b684e45e1d0fc9c1a00462a3158f39846ed3961f154194e2fb6d2dce59652",
            "7d63bd5d2b14cba0bec9ad5e584c0d1c1b03f865e9891ffffcdf82cc53a14ff8",
        },
    }
    for path, (label, checksums) in zip(paths, expected.items()):
        if hashlib.sha256(path.read_bytes()).hexdigest() not in checksums:
            raise ValueError(
                f"The {label} PDF differs from the approved export. Check file order or "
                "re-exporting. Omit --pdf to run the calculations independently."
            )
    print("PDF check passed: both files match the approved exports.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--figures",
        action="store_true",
        help="Recreate the four repository plots and compare pixels. Requires requirements.txt.",
    )
    parser.add_argument(
        "--word",
        nargs=2,
        type=Path,
        metavar=("REPORT.docx", "SUPPLEMENT.docx"),
        help="Also compare against the supplied Word files.",
    )
    parser.add_argument(
        "--pdf",
        nargs=2,
        type=Path,
        metavar=("REPORT.pdf", "SUPPLEMENT.pdf"),
        help="Also check the exact two submission PDFs by SHA-256.",
    )
    args = parser.parse_args()
    if sys.version_info < (3, 9) or not __debug__ or sys.flags.optimize:
        raise ValueError("Use Python 3.9+ without optimisation.")
    if args.figures:
        import importlib.util

        for package in ["reportlab", "PIL", "pypdfium2"]:
            if importlib.util.find_spec(package) is None:
                raise ValueError(
                    "For --figures, install requirements.txt in a Python 3.12 environment, or omit this flag."
                )
    verify("INPUTS.sha256")
    if args.pdf:
        verify_pdfs(args.pdf)
    print("\n1. Structures and archived identifiers", flush=True)
    run("structures/run.py")
    print("\n2. Supplement, pharmacokinetic predictions and experimental comparisons", flush=True)
    if args.word:
        report, supplement = (p.resolve(strict=True) for p in args.word)
        run("raw_data/verify_supplement.py", "--docx", str(supplement))
        run("scripts/verify_word.py", str(report), str(supplement))
    else:
        run("raw_data/verify_supplement.py")
    run("scripts/profiles.py")
    print("\n3. Platform agreement and DOX-2 target lists", flush=True)
    run("figure_checks/check.py")
    print("\n4. Supporting calculations in the report", flush=True)
    run("report_calculations.py")
    print("\n5. Check reported values and compare with reference files", flush=True)
    run("tests/check_report.py")
    verify("RESULTS.sha256")
    if args.figures:
        print("\n6. Recreate the repository plots in results/figures", flush=True)
        run("scripts/draw_figures.py")
    print("\nPASS | DOXplore offline analysis reproduced.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"STOP | {exc}")
