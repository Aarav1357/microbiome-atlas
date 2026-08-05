# Microbiome Atlas

**Community ecology analysis for 16S/metagenomic relative-abundance tables.**

Microbiome Atlas turns a simple taxa-by-sample table into a reproducible ecological summary: alpha-diversity, Bray–Curtis beta-diversity, and a nearest-neighbour sample comparison. It uses only the Python standard library, making the maths and assumptions legible to a reviewer.

## Quick start

```bash
PYTHONPATH=src python3 -m microbiome_atlas.cli examples/gut_microbiome.tsv --out microbiome-report.md
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

The input is tab-separated, with a `taxon` first column and samples in the remaining columns. Values may be raw non-negative counts or relative abundances; each sample is internally normalized before diversity statistics are calculated.

## Analysis

- **Shannon entropy** captures richness and evenness: `-Σ p ln(p)`.
- **Simpson diversity** is reported as `1 - Σ p²`.
- **Bray–Curtis dissimilarity** compares two normalized profiles on a scale from 0 (same) to 1 (no shared abundance).

The tool is for exploratory research and teaching. It does not replace contamination control, compositional-data workflows, sequencing-depth validation, or study-specific statistical inference.

## Design notes

The code keeps data import, normalization/statistics, and reporting independent. Tests use hand-checkable vectors, a useful quality signal for scientific software.
