# Prediction records and manual steps

The screenshots in this folder are the original image bytes embedded in the corrected supplement. Each group of three is in the order DOX-2, DOX-1, DOX. The analysis identifies compounds by label and presents results in the opposite order.

| Source | Record used in the calculations | What can be checked |
| --- | --- | --- |
| SwissADME, [S1](S01.png), [S2](S02.png), [S3](S03.png) | [Corrected Table S1](../raw_data/Table_S1.csv) and [archived SwissADME table](S1_S3_SwissADME.csv) | All 47 properties per molecule. For DOX-1 the Silicos-IT and consensus log P values are 3.33 and 1.87. |
| pkCSM, [S4](S04.png), [S5](S05.png), [S6](S06.png) | [Transcribed predictions](S4_S6_pkCSM.csv) | Six descriptors and 30 model outputs. The project comparison table supplied the figure column. We checked it against the images and read the five CYP inhibitor rows directly from the images. |
| ADMETlab 3.0, [S7](S07.jpeg), [S8](S08.jpeg), [S9](S09.jpeg) | [Archived ADMETlab table](S7_S9_ADMETlab.csv) | The fields used in the report were checked against the images. Plus and minus signs are categories. The adjacent quality or confidence labels do not enter the agreement calculation. |
| SwissTargetPrediction, S10 | [Archived export](S10_SwissTargetPrediction.csv) and [supplement table](../raw_data/S10.csv) | 100 human DOX-2 entries in original order. |
| Manual selection, S11 | [Shortlist and source positions](../raw_data/S11.csv) | 20 labels mapping to 21 Swiss rows. Manual judgement is represented by the recorded selection. |
| PPB2, S12 | [Archived export](S12_PPB2_ECfp4.tsv) and [supplement table](../raw_data/S12.csv) | All 20 DOX-2 positions match the saved combined NN(ECfp4) + NB(ECfp4) list. No rank pooling. |
| OriGene, [S13](S13.png) | [Ten-row transcription](../raw_data/S13.csv) | The entries come from a pre-existing project record. The exact generation settings and prompts are unconfirmed. The protein mapping is documented in [the scoring notes](../figure_checks/README.md). |

## Numerical conventions

The program calculates pkCSM total clearance as 10 raised to the reported log10 value, expressed in mL/min/kg. It keeps ADMETlab plasma clearance separate. The ADMETlab units follow the report. Water solubility is log10 mol/L. Cross-platform ordering of log P uses SwissADME consensus log P, pkCSM LogP and ADMETlab logP.

The [published MTS data](../literature/Karwt_2024_Table1.csv) are transcribed from [Karwt et al., Life 2024, Table 1](https://doi.org/10.3390/life14030282). The selectivity index is the human skin fibroblast IC50 divided by the MCF-7 IC50 at 72 hours. The displayed rounded concentrations do not reproduce all published indices. The analysis uses the reported index row and preserves the inequality for DOX-2. The lower bound of 260 divided by 3.32 is about 78.31, so the report conservatively gives a ratio greater than 78.

## Optional new web predictions

Keep fresh downloads in a separate directory. These runs provide an external comparison and may yield different values. The archived comparison requires no website accounts or network access.

1. Use [the report strings](../structures/inputs/report_smiles.txt) in order, one molecule per line. Record the exact string, compound label, query time, displayed version and settings. [The alternate DOX input](../structures/inputs/project_dox.smi) has the same molecular identity and can be tested separately. The available records do not establish which text was submitted for every screenshot.
2. Submit each compound to [SwissADME](https://www.swissadme.ch/), [pkCSM](https://biosig.lab.uq.edu.au/pkcsm/) and [ADMETlab 3.0](https://admetlab3.scbdd.com/). Preserve the original output and units. Compare rows by endpoint and compound, retaining model I and II separately. See [profiles.py](../scripts/profiles.py) for the exact field mapping.
3. For DOX-2, select human in [SwissTargetPrediction](https://www.swisstargetprediction.ch/) and retain the full ranked list. In [PPB2](https://ppb2.gdb.tools/) compare the top 20 from the combined NN and NB setting with ECfp4. Record any differences in available options. The original S11 positions refer only to the original S10 table.
4. To inspect OriGene predictions, use the saved S13 image. Generating a new agent response would be a separate experiment. Record any new model, tools, prompts and outputs independently.
