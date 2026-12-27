# Code provenance

The scientific scripts in `analysis/frozen_programs/` represent the frozen analysis programs used for the released study.

The scientific algorithms, numerical constants, thresholds, event selections, model grids, and statistical logic are preserved unchanged in this release.

The repository also includes compact derived data products, analysis specifications, dependency information, and validation tools needed to document and inspect the released analysis.

The top-level `checksums.sha256` lists the files in this source distribution, except for itself. For the frozen programs and release assets, use the checks against the published baseline in [REPRODUCIBILITY.md](REPRODUCIBILITY.md). The revised [figure index](analysis/figures/README.md) lists the sources of the plotting inputs.

The Python dependencies required by the frozen programs are listed in `requirements.txt`. `Pillow` is included because one analysis script imports the `PIL` image-processing library.

This release is intended to preserve the analysis state associated with the reported scientific results and to support their traceability and reproducibility.