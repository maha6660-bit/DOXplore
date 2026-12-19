# Scoring and matching for report Figures 3 and 5

The CSV filenames retain the repository plot numbers 2 and 4.

From the repository root, run `python3 -B figure_checks/check.py` for this step alone. It reads five CSVs in `figure_checks/inputs/` and creates seven CSVs in `figure_checks/results/`. The main workflow also rebuilds the 13-row panel from the [source records](../evidence/README.md) and compares it cell by cell with the saved calculation input.

The rules below describe the reanalysis in Methods §2.9. They apply only to the panel selected for the corrected report.

## Report Figure 3 — agreement

`S1_S9_calls.csv` records only the 13 displayed endpoints. SwissADME values come from Table S1 and Figures S1–S3. The pkCSM and ADMETlab values were transcribed from Figures S4–S6 and S7–S9. Each set of three images shows DOX-2, DOX-1, DOX in that order. The CSV reverses this order.

- One comparison is one endpoint for one compound. Count a match only when every reporting platform agrees. A blank means the platform is omitted from that row. Here 9 ADME and 4 toxicity endpoints give 27 and 12 comparisons. The panel is selective. For example, CYP2D6 substrate is outside report Figure 3.
- Interpret pkCSM log BB ≥ −1 as positive. Use ADMETlab scores ≥ 0.50 or any plus sign as positive. Negative signs indicate a negative call. With seven three-platform endpoints and six two-platform endpoints, each compound still contributes exactly 13 comparisons.
- The vertical bar separates pkCSM models I and II, in that order. Either positive is sufficient for P-gp inhibition or hERG blockade. The sensitivity analysis changes only hERG to model I alone. Use ADMETlab “hERG Blockers” and “Human Hepatotoxicity” as the matched endpoints. The 10 µM hERG and DILI rows are distinct.
- `figure2_detail.csv` shows the votes. `figure2_bars.csv` codes agreement as 1 and a split as 0. `figure2_counts.csv` reproduces 18/39 overall and 0/12 toxicity under the either-positive rule, changing to 21/39 and 3/12 with hERG I alone.

For example, DOX-2 has a negative pkCSM hERG I call and a positive hERG II call. The ADMETlab hERG blocker score of 0.153 is below 0.50. The primary rule yields a split. Using hERG I alone yields two negative calls, so this comparison becomes an agreement.

## Report Figure 5 — DOX-2 target overlap

- S10 and S12 retain the 100 SwissTargetPrediction rows and the 20 supplied PPB2 rows in source order. Match exact ChEMBL IDs. Similar names with distinct IDs remain separate, including the mu and delta opioid receptors. No additional PPB2 settings enter the calculation.
- S11 is a manual crosswalk of the 20 selected labels to S10 positions. PI3K p110-alpha covers both the complex and the individual subunit (rows 90 and 97). This reproduces the displayed selection without inferring the original filtering procedure.
- S13 transcribes ten OriGene rows as 11 accession records, separating BCL2 and BCL-XL. Match S10 by exact accession, treating BCL-XL as BCL2L1 at protein level. For complexes I and III only the listed subunit is considered. The last column of the S13 calculation input records the manually checked S12 synonym where present. ABCB1 corresponds to P-glycoprotein 1.
- `figure4_counts.csv` gives inclusive pairwise counts and the three-way intersection before and after Swiss filtering. `figure4_swiss_ppb2.csv` and `figure4_origene.csv` identify the matching rows. Full lists give 10 Swiss–PPB2 matches, four Swiss–OriGene matches and one three-way candidate, ABCB1. After the S11 filter, only PPB2 and OriGene share ABCB1. Matching names or IDs cannot establish binding, compartment or a mechanism of selectivity.


[Topoisomerases](results/topoisomerases.csv) records S10 positions and S11 retention separately. Both enzymes appear in the full prediction list. Neither appears in the manual shortlist.
