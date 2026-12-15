# Licensing for cell type annotation

Checked: 2026-12-03

## CellMarker 2.0
> "This database is free for academic use only. For any commercial use, please contact us for commercial licensing terms."

- Source: CNCB Database Commons entry, https://ngdc.cncb.ac.cn/databasecommons/database/id/6110
- Website: http://bio-bigdata.hrbmu.edu.cn/CellMarker/ (no licence shown on the download page)
- Citation: Hu C, et al. CellMarker 2.0. Nucleic Acids Research 51(D1):D870 (2023).

## CellGuide (CZ CELLxGENE Discover)
- CELLxGENE data is shared under CC BY 4.0 (use and share with credit, including commercially).
- No licence is stated specifically for CellGuide's marker lists; the canonical lists come partly from the HuBMAP ASCT+B tables.
- Citation: CZ CELLxGENE Discover, Nucleic Acids Research 53(D1):D886 (2025).

## CellTypist models
- The CellTypist software is MIT licensed; the models state no licence (celltypist.org asks to cite Domínguez Conde et al. 2022 and Xu et al. 2023).

## CELLxGENE Census marker tables
- Built by `scripts/build_census_markers.py` from Census release 2025-11-08 and published as GitHub release assets of this repo (`census-<release>`). Census data is CC BY 4.0: sharing derived tables, including publicly, is allowed with credit.
- Credit: every table's provenance JSON carries the citation, and the release notes state the source and licence.
- Citation: CZ CELLxGENE Discover, Census (CZI Single-Cell Biology Program et al. 2023); Nucleic Acids Research 53(D1):D886 (2025).

## Cell Ontology
- CC BY 4.0. The newest release, downloaded by `scripts/download_cell_ontology.py` and used by the Census tables and the app; each table records the release it was built with.
- Citation: Diehl AD, et al. The Cell Ontology 2016. Journal of Biomedical Semantics 7:44 (2016).
