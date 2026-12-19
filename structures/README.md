# Molecular structures · report §§2.2 and 3.1

Run `python3 -B structures/run.py` from the repository root with Python 3.9 or later. No installation or network connection is needed. A failed check stops the run. The script recreates all eight files in `structures/results/`.

## Which SMILES should I use?

[report.smi](inputs/report.smi) contains the three strings printed in §3.1. For a web field that accepts only a SMILES string, use the corresponding line in [report_smiles.txt](inputs/report_smiles.txt). The order is DOX, DOX-1, DOX-2. Keep each `@` and slash.

DOX follows [PubChem CID 31703](https://pubchem.ncbi.nlm.nih.gov/compound/31703). [project_dox.smi](inputs/project_dox.smi) preserves the alternate atom order in the project table. Both forms match the same [supplied 3D structure](inputs/DOX_DOX1_DOX2.sdf). DOX-1 and DOX-2 correspond to compounds 4 and 8 in [Karwt et al., Figure 1](https://doi.org/10.3390/life14030282). The SDF header names RDKit as its writer. The original SMILES converter is unconfirmed.

## What to check in the results

| File in `results/` | Expected finding |
| --- | --- |
| `geometry.csv` | All three report strings match the SDF atom types, hydrogen counts, bonds and six stereocentres each. DOX-2 has an E linker with a projected angle of 179.173° in the supplied conformer. |
| `reconstruction.csv`, `rebuilt_pubchem.smi`, `rebuilt_project.smi` | For each DOX representation the script retains the parent and rebuilds both derivatives at the sugar amine. DOX-2 adds an E double bond in its linker. All six graph and coordinate checks pass. The project parent produces the exact derivative strings in the report. |
| `source_comparison.csv` | The 23 entries in [representations.csv](evidence/representations.csv) contain eight distinct strings, with repeated records and reference forms. Each agrees with its assigned SDF molecule. A different string order can give the same structure. |
| `controls.csv` | Inverting each of 18 stereocentres individually and moving the DOX-2 substituents to the same side in a coordinate copy causes all 19 altered controls to fail as expected. |
| `identifiers.csv`, `untagged.sdf` | The report keys, SDF tags and archived converter keys agree. Removing the identifier tags leaves the atom and bond records unchanged. |

The graph checker supports only the neutral structures and notation used here. It matches aromatic bond patterns, uses signed volumes to test tetrahedral orientation and checks the relative positions of the DOX-2 linker substituents. It uses the supplied coordinates. It cannot establish which exact text was submitted to every web server.

## Optional independent identifier check

The offline script compares [reported identifiers](evidence/reference.csv) with [saved Standard InChI results](evidence/inchi_1.07.5.tsv). To recalculate them, use the [IUPAC InChI Web App](https://iupac-inchi.github.io/InChI-Web-Demo/) with InChI 1.07.5 and default options. Convert `results/untagged.sdf`, then each report SMILES and the alternate DOX string individually. Compare the full Standard InChIs and keys against the TSV. The two DOX strings should give the same entry.
