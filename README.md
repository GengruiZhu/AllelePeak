# AllelePeak

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25776033.svg)](https://doi.org/10.5281/zenodo.25776033)

**AllelePeak** is a scalable, identifiability-aware computational framework for copy- and haplotype-resolved quantification and differential analysis of short-read epigenomic assays (ATAC-seq and ChIP-seq) across diploid and complex polyploid genomes.

## Core Capabilities

1. **Synteny-Guided Homologous Peak Projection (`bin/features.py`)**
   - Unifies candidate regulatory intervals across homologous copies into Homologous Regulatory Units (HRUs) to eliminate asymmetric peak-calling blind spots.
   - Uses dual complementary spaced seeds (weight 11, span 15) with collinear seed-chaining dynamic programming (tolerating SNPs and indels up to `--proj-max-indel`, default 500 bp) and back-projection consistency verification (`≥50%` reciprocal overlap).
   - Projects both promoter-proximal peaks (strand-aware TSS `-3 kb / +1 kb`) and distal intergenic peaks bracketed by flanking syntenic cluster genes (`distal_projection = flanking_synteny`).
2. **Background-Absorbing Global EM with Empirical FLD & Cut-Site Modeling (`allelepeak/collect.py`, `allelepeak/solver.py`, `cpp/em_kernel.cpp`)**
   - Retains multi-mapping paired-end candidates (`Bowtie2 -k 20`, concordant primary + secondary alignments) and scores fragment-to-feature compatibility using Bowtie2 alignment score (`AS`, temperature `T = 2.0`), empirical fragment-length distribution (`log P_FLD(L)`, strength `γ_FLD = 1.0`), and assay-specific overlap (Tn5 `+4/-5` cut sites for ATAC-seq; full fragment span for ChIP-seq).
   - Integrates exact empirical FLD effective lengths for every feature and a global background competitor absorbing out-of-peak alignments.
   - Accelerated via a compiled **C++17 / OpenMP** native kernel (`cpp/em_kernel.cpp`) with SQUAREM acceleration and machine-precision raw E-step probability mass audits.
3. **Adaptive Minimal Resolvable Unit Grouping (`allelepeak/grouping.py`)**
   - Generates 20 multinomial bootstrap inferential replicates per library and evaluates copy identifiability strictly within each HRU.
   - Leaves cleanly resolved copies at single-copy resolution while adaptively collapsing structurally identical, boundary-flagged, or strongly anti-correlated copies (`InfRV ≥ 0.1`, replicate `r ≤ -0.5`, and `Var(a+b) ≤ 0.75 * [Var(a) + Var(b)]`) into minimal resolvable units.
4. **Uncertainty-Aware Differential Analysis (`allelepeak/diff.py`, Rubin–Swish)**
   - Propagates read-allocation variance across inferential replicates via Rubin's within- and between-replicate variance decomposition, SAM-moderated test statistics, and balanced permutation nulls across both feature and resolvable-unit levels.

---

## Installation & Native Kernel Compilation

### 1. Create Environment

```bash
conda env create -f environment.yml
conda activate allelepeak
```

Alternatively, install Python dependencies directly:

```bash
pip install -r requirements.txt
```

External bioinformatics binaries required for the full `map` and `peaks` stages: `bowtie2 >= 2.5`, `samtools >= 1.17`, `macs2`, and `alignmentSieve` (`deepTools`, for ATAC-seq shift). Quantification-only runs starting from multi-mapped BAMs and a feature table require only Python (`numpy`, `scipy`, `pysam`), `samtools`, and a C++17 compiler.

### 2. Compile the C++17 / OpenMP Kernel

```bash
python build_native.py
```

This compiles `cpp/em_kernel.cpp` into `native/allelepeak_core.so` (Linux/macOS) or `native/allelepeak_core.dll` (Windows). If no compiler is available, AllelePeak transparently falls back to its pure NumPy backend (`backend = auto`).

### 3. Verify Installation

```bash
python run_allelepeak.py --help
python tests/run_all.py
```

---

## Input File Formats

All input paths are specified in an INI configuration file (see `config.example.ini`, `examples/config.atac.ini`, and `examples/config.chip.ini`).

### 1. Sample Sheet (`samples.tsv`)

Tab-delimited table with header:

| Column | Required | Description |
|---|---|---|
| `sample` | Yes | Unique sample identifier (`[A-Za-z][A-Za-z0-9_.-]*`). |
| `role` | Yes | `ip` (ATAC-seq or ChIP-seq IP library) or `input` (ChIP-seq Input control). |
| `tissue` | Yes (for `diff`) | Condition or tissue label used to group biological replicates. |
| `replicate` | Optional | Biological replicate index (e.g., `1`, `2`, `3`). |
| `batch` | Optional | Batch label (use `-` if unused). |
| `bam` | Conditional | Multi-mapped BAM (`bowtie2 -k 20`, retaining secondary alignments), or `-` when starting from FASTQ. |
| `r1`, `r2` | Conditional | Paired-end FASTQ files when running the `map` step, or `-` when supplying BAMs. |
| `peaks` | Conditional | Pre-called peak file (`narrowPeak`/`broadPeak`/`BED`), or `-` to run MACS2 in `map`. |
| `control` | Optional | Name of an `input` row in the sample sheet for ChIP-seq peak calling, or `-`. |

Example (`samples.example.tsv`):

```tsv
sample	role	tissue	replicate	batch	bam	r1	r2	peaks	control
Input_merged	input	pooled	1	batch1	/path/to/Input.marked.bam	-	-	-	-
Base_rep1	ip	Base	1	batch1	/path/to/Base_rep1.marked.bam	-	-	/path/to/Base_rep1.narrowPeak	Input_merged
Base_rep2	ip	Base	2	batch1	/path/to/Base_rep2.marked.bam	-	-	/path/to/Base_rep2.narrowPeak	Input_merged
```

### 2. Homologous Gene Clusters (`clusters.tsv`)

Two-column tab-delimited table mapping each homologous cluster ID to its comma-separated gene IDs (matching `ID=` attributes of `gene` records in the GFF3):

```tsv
ClusterID	Genes
CL_00001	GeneA1,GeneB1,GeneD1
CL_00002	GeneA2,GeneB2,GeneD2
```

### 3. Gene Annotation (`genes.gff3`)

Standard 9-column GFF3 file containing `gene` records with `ID=<GeneID>` in column 9 and strand (`+` or `-`) in column 7.

### 4. Subgenome / Lineage Ancestry Table (`ancestry.tsv`)

Required when `[inputs] ploidy = allo` (optional for `auto` or `diploid`). Accepts either a headered TSV containing a `Gene_ID` (column 1) and `Ancestry` (or `Lineage`) column, or a two-column headerless TSV (`GeneID<TAB>Ancestry`):

```tsv
Gene_ID	Ancestry
GeneA1	SubA
GeneB1	SubB
GeneD1	SubD
```

---

## Quickstart

### Validate Configuration (Dry Run)

```bash
python run_allelepeak.py --config examples/config.atac.ini --check
```

### Run Full Pipeline

```bash
python run_allelepeak.py --config examples/config.atac.ini
```

### Run Selected Steps

Workflow stages are `map`, `peaks`, `features`, `quant`, `matrix`, `diff`, and `qc`:

```bash
python run_allelepeak.py --config examples/config.chip.ini --steps features,quant,matrix,diff,qc
```

---

## Output Directory Structure & Matrix Dictionary

Under `[project] outdir`:

- `features/features.tsv`: Fixed HRU feature table (`FeatureID`, `Chrom`, `Start`, `End`, `Length`, `GroupID`, `ClusterID`, `Gene`, `Ancestry`, `Type`, `PeakIDs`, `ProjCoverage`).
- `quant/<sample>/<sample>.quant.tsv`: Per-sample EM quantification table (`FeatureID`, `EM_Count`, `EM_CPM`, `EM_SD`, `N_Unique`, `N_BestUnique`, `Resolved_Frac`, `Ident_Flag`).
- `quant/<sample>/<sample>.quant_stats.json`: Machine-precision E-step conservation audit, convergence diagnostics, FLD summary, and timing statistics.
- `matrix/feature_counts_float.tsv` & `matrix/feature_cpm.tsv`: Sample-by-feature expected fragment counts and CPM matrices.
- `matrix/resolvable_units.tsv`: Mapping from individual features to single-copy or adaptively collapsed minimal resolvable units (`UnitID`, `GroupID`, `UnitType`, `MemberFeatures`, `VarianceReductionRatio`).
- `matrix/unit_counts_float.tsv`, `matrix/unit_sd.tsv`, `matrix/unit_replicates.npz`: Resolvable-unit count matrix, covariance-preserving bootstrap SDs, and compressed inferential replicate arrays.
- `diff/unit_diff_<A>_vs_<B>.tsv` & `diff/feature_diff_<A>_vs_<B>.tsv`: Rubin–Swish differential accessibility/enrichment results (`log2FC`, Rubin moderated `stat`, empirical permutation `pvalue`, BH `qvalue`).
- `qc/qc_report.md`: Integrated run-level quality report summarizing convergence, raw mass conservation, HRU projection rates, adaptive unit collapsing, and differential testing.

---

## License

AllelePeak is released under the **MIT License** (see [LICENSE](LICENSE)).

## Zenodo archive

Version 1.2.0 is archived on Zenodo: [10.5281/zenodo.25776033](https://doi.org/10.5281/zenodo.25776033). The concept DOI for all versions is [10.5281/zenodo.25776032](https://doi.org/10.5281/zenodo.25776032).
