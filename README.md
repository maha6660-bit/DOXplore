# DOXplore

**In silico ADMET and target prediction of new hybrid molecule: DOX-2**  
CBIO 7102 · Rawdah Karwt and Maha Hasan

This repository reproduces the comparisons in the corrected report from saved predictions. It covers three compounds, 13 endpoints, 39 compound–endpoint comparisons and three DOX-2 target lists. To inspect the main findings first, open [summary.csv](results/summary.csv).

## Reproduce the results

1. Extract the complete repository into a writable folder.
2. Open a terminal in the folder containing `run_all.py`. Use Python 3.9 or newer. The numerical analysis runs offline and needs no additional packages.
3. Run the command below. On Windows the equivalent is `py -3 -B run_all.py`.

```sh
python3 -B run_all.py
```

Look for **PASS | DOXplore offline analysis reproduced.** The program checks the inputs, recalculates the results and verifies the new files against the reference checksums. It rewrites the named files in `results/`, `structures/results/` and `figure_checks/results/`. It uses the supplied 3D coordinates, so no random conformer generation or seed is involved.

## Follow a result back to the data

| Report location | What to check | Calculation output |
| --- | --- | --- |
| §3.1 | Each structure matches six stereocentres. DOX-2 retains the E linker. | [Geometry](structures/results/geometry.csv) · [Saved keys](structures/results/identifiers.csv) |
| §3.2 and Figure 1 | pkCSM total clearance for DOX-1 and DOX-2 is 0.294 and 0.286 mL/min/kg. ADMETlab plasma clearance is 7.663 and 10.461. | [Properties](results/profiles.csv) · [Figure 1 data](results/figure1_values.csv) |
| §3.3 and Figure 2 | Agreement is 18/39 (46.2%) with either hERG model and 21/39 (53.8%) with model I alone. Toxicity agreement changes from 0/12 to 3/12. | [Counts](figure_checks/results/figure2_counts.csv) · [Individual calls](figure_checks/results/figure2_detail.csv) |
| §3.4 and Figure 3 | The published 72-hour selectivity indices are 16.45, 3.32 and >260 for DOX, DOX-1 and DOX-2. | [Assay values](results/figure3_values.csv) · [Comparison](results/selectivity.csv) |
| §3.5 and Figure 4 | Ten Swiss targets overlap with PPB2 and four with OriGene. Only ABCB1 appears in all three full lists. Manual selection removes both topoisomerase II isoforms and ABCB1. | [Overlaps](figure_checks/results/figure4_counts.csv) · [Topoisomerases](figure_checks/results/topoisomerases.csv) |
| §4.1 | DOX-2 minus DOX-1 gives +0.46 for SwissADME consensus log P and 0 for TPSA. | [Contrasts](results/contrasts.csv) |

The selectivity indices come from [Karwt et al., Table 1](https://doi.org/10.3390/life14030282). The program preserves the published lower bound. Predicted target overlap alone cannot establish binding, cardiac safety or the cause of selectivity.

## Recreate all four figures

The original PNGs are in [figures](figures/). To redraw them, use Python 3.12 in a separate environment. These commands are for macOS or Linux. The first installation may need internet access.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B run_all.py --figures
```

On Windows use `py -3.12 -m venv .venv` and substitute `.venv\Scripts\python.exe` for `.venv/bin/python`. The optional run creates PNGs in `results/figures/` and compares each pixel with the original. If rendering differs across systems, check the pinned versions and compare the numerical CSVs first. The drawing code reads the calculated values. The interpretation text in Figure 3B is fixed.

## Check the Word documents

If you also have the two corrected Word files, replace the paths below with their locations.

```sh
python3 -B run_all.py --word "/path/to/DOXplore_Report_Corrected.docx" "/path/to/DOXplore_Supplement_Corrected.docx"
```

This optional check compares the three SMILES and identifiers, four editable supplementary tables, four report figures and ten supplementary images. Recompressing images in Word can change their bytes. Image verification does not read text or validate manual transcriptions.

## Methods and audit trail

- [Molecular structures](structures/README.md) covers the report SMILES, both DOX forms, the supplied SDF and the limits of the identifier check.
- [Source records](evidence/README.md) identifies each saved output and explains how to request fresh predictions separately.
- [Supplementary tables](raw_data/README.md) shows how to recover the editable tables from Word.
- [Scoring and target mapping](figure_checks/README.md) explains thresholds, missing calls, paired models and manual selection.
- [Code checks](tests/check_report.py) test threshold boundaries, numerical results and findings quoted in the text. [INPUTS.sha256](INPUTS.sha256) covers analysis inputs, scripts and reference PNGs. [RESULTS.sha256](RESULTS.sha256) covers the regenerated tables and structures.

The scripts use saved server outputs. A fresh submission can differ when models or input processing change. Manual selection, the original OriGene analysis and laboratory assays are documented as source evidence. The offline workflow cannot re-execute them.

If a checksum fails, start with a fresh extraction and check for line-ending changes or spreadsheets saved over CSVs. To explore alternate assumptions, use a separate copy and run the relevant analysis script on its own.

## Project questions

1. How consistent are these multiple established ADMET prediction tools in their prediction of DOX, DOX-1 and DOX-2 pharmacokinetic profile?
2. Do the results match the improved safety feature observed experimentally for DOX-2?
3. What are the possible targets that could explain DOX-2 selectivity to cancer cells?

## AI assistance

ChatGPT and Codex assisted with programming, data transcription, structure checks, calculations, figures and documentation. The report describes the use of Claude in earlier drafting and how AI assisted the research and writing.
