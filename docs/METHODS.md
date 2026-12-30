# AllelePeak Methods Summary

## 1. Candidate Regulatory Feature & HRU Construction

Short-read paired-end libraries are aligned with `bowtie2` (`-k 20 --no-mixed --no-discordant`) under an explicitly configured preset (`sensitive` or `very-sensitive`) and assay (`atac` or `chip`). Primary-only, non-duplicate, proper-pair BAMs are prepared for peak calling (`macs2 callpeak -f BAMPE -q 0.05 --keep-dup all`; ATAC-seq applies `alignmentSieve --ATACshift`). An optional `peak_mode = pooled_multimap` mode is provided for extreme polyploids (`10×–14×`) where primary-alignment dilution suppresses discovery.

Consensus peaks are anchored to gene promoters (strand-aware TSS `-3 kb / +1 kb`) or bracketed by flanking syntenic cluster genes (`distal_projection = flanking_synteny`, `distal_max_flank = 50 kb`). Homologous candidate regions are projected across cluster copies using dual complementary weight-11 / span-15 spaced seeds with collinear seed-chaining dynamic programming (`--proj-max-indel 500`) and reciprocal back-projection consistency (`≥50%` overlap). Cross-cluster physical overlaps are audited explicitly (`features_audit/`) without merging unrelated homologous clusters.

## 2. Fragment Collection, Empirical FLD, and Effective Lengths

Multi-mapped BAMs are streamed via `samtools collate` and parsed with `pysam`, retaining paired-end fragments with a unique non-duplicate primary read 1 and all concordant secondary candidate alignments. Feature compatibility uses Tn5 `+4/-5` cut-site overlap for `assay = atac` (`overlap_mode = tn5_cuts`) and full fragment-span overlap for `assay = chip` (`overlap_mode = span`).

Candidate weights combine Bowtie2 alignment scores (`AS`, temperature `T = 2.0`) and empirical fragment-length log-likelihoods (`insert_size_model = empirical`, strength `γ_FLD = 1.0`, weight floor `w_min = 0.01`). Non-overlapping genomic alignments are summed into a global background competitor. Exact empirical FLD integration computes feature and global background effective lengths.

## 3. Global Expectation–Maximization and Native Kernel

For equivalence class (EC) `r` and candidate component `c` (including background), responsibilities are proportional to `weight[r, c] * alpha[c] / L_eff[c]`, solved via SQUAREM-accelerated EM (`tolerance = 1e-4`, `max_iterations = 5000`, `numerical_prior = 1e-8`). Every E-step enforces machine-precision raw probability mass conservation, verified at convergence against an independent chunked NumPy reference. The `C++17 / OpenMP` kernel (`cpp/em_kernel.cpp`) parallelizes both EC accumulation and batched interval queries while preserving deterministic thread-ordered reductions.

## 4. Inferential Replicates, Resolvable Units, and Rubin–Swish Testing

Multinomial resampling (`bootstrap = 20`, `bootstrap_max_iterations = 500` by default) quantifies allocation variance per feature. Strictly within each HRU, `allelepeak/grouping.py` retains uniquely resolved copies at single-copy resolution and adaptively merges structurally equivalent, boundary-flagged, or anti-correlated copies (`InfRV ≥ 0.1`, `r ≤ -0.5`, variance-reduction ratio `≤ 0.75`) into minimal resolvable units with covariance-preserving aggregate SDs.

`allelepeak/diff.py` performs Rubin–Swish differential testing at both feature and unit levels, combining per-replicate normalization, Rubin's total variance decomposition, SAM moderation, and pooled-feature balanced permutation nulls.
