# Row-level evidence from the corrected supplement

All five CSVs follow the order in the corrected supplementary Word document. The columns for the three compounds in Table S1 run from DOX-2 to DOX-1 to DOX. The analysis reads the compound labels when it compares these columns with the prediction files.

| CSV | Source | What the rows represent |
| --- | --- | --- |
| [Table_S1.csv](Table_S1.csv) | Supplementary Table S1 | 47 SwissADME properties. Formula digits use plain text to make the two subscript styles consistent. |
| [S10.csv](S10.csv) | Supplementary file S10 | All 100 SwissTargetPrediction entries, including the target class and original position. An ampersand between accessions denotes a complex. |
| [S11.csv](S11.csv) | Supplementary file S11 | 20 manually selected labels. The first label refers to two separate S10 entries at positions 90 and 97. |
| [S12.csv](S12.csv) | Supplementary file S12 | 20 PPB2 candidates from NN(ECfp4) + NB(ECfp4) in rank order. |
| [S13.csv](S13.csv) | Supplementary file S13 | Manual transcription of the 10 rows in the image. The affinity and confidence categories are OriGene suggestions. No affinity measurements were made here. |

## Run from the repository root

Python 3.9 or newer suffices. The first command needs only the files in this repository.

```sh
python3 -B raw_data/verify_supplement.py
```

The script compares the CSVs against [the five calculation inputs](../figure_checks/inputs). It checks seven SwissADME calls per compound, all S10 symbols and identifiers, S11 positions and ChEMBL assignments, and all S12 ranks, names and identifiers. In S13, row 4 splits into BCL2 and BCL-XL, giving 11 accessions. The analysis maps BCL-XL to BCL2L1 at the protein level. For complexes I and III it uses only the listed accessions. Symbols assigned to S13 are project annotations. The script checks those assignments against the project mapping and shared S10 accessions. It does not independently identify proteins or read the pkCSM and ADMETlab screenshots.

## Optional check against the submitted Word file

Replace the quoted path below with the path to the corrected supplement. Omit the final option to verify without writing files. When exporting, choose a directory that does not yet exist.

```sh
python3 -B raw_data/verify_supplement.py --docx "/path/to/DOXplore_Supplement_Corrected.docx" --export extracted_tables
```

This reads the four editable Word tables and compares every cell with the CSVs. In complex accessions the calculation inputs omit the spaces around an ampersand. S13 is an embedded image. The script verifies its original image bytes using SHA-256 and copies the supplied transcription when exporting. Verify the transcription visually against S13. If Word has recompressed the image, the image check may fail even if the displayed content is unchanged.
