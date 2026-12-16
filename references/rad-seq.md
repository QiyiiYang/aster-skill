# RAD-seq / ddRAD / GBS → WASTER → fixed-topology lengths

The user confirmed this primary route on 2026-12-08. Raw RAD reads do not require
a reference genome and are not inherently composite data. Reference mapping is
a separate analysis only when explicitly requested.

1. Confirm WASTER eligibility, sample/individual labels, read layout,
   restriction-library compatibility and existing contamination evidence. Use
   the existing [WASTER QC/review workflow](waster-workflow.md). RAD targets a
   subset of loci: do not impose WGS whole-genome coverage/subsampling thresholds.
2. Ask whether reference genomes exist and whether morphology/phylogenetic priors
   can guide DB diversity. Reuse mandatory mode-2 intake rules: genomes are
   optional DB inputs and tree tips. With neither genomes nor priors, record the
   confirmed random-species selection plan/seed. Do not choose it without intake.
3. After QC/sample/DB review, run mode 2, high_q mode 3 and mode 4; extract every
   deferred query against the same DB, combine all rows, and perform the one
   final constrained placement. Preserve contamination flags. Outputs are
   `final/all.snp.fa` and `final/all.nw` with exactly matching tip sets.
4. Estimate lengths using the **final complete topology**, including reference
   and deferred tips. IQ-TREE uses `-te`; RAxML-NG uses `--evaluate` with branch
   and model optimization on. The wrapper verifies exact unrooted bipartitions
   before publishing. It does not search a topology, generate support or infer
   a biological root.

This direct SNP-panel route does not enter MAFFT, assembly, OrthoFinder,
per-locus gene trees or ASTRAL automatically. L3-02's per-locus thresholds are
not transferred to this single panel without a separately confirmed plan.

The fixed-topology estimator is now mandatory for **every WASTER route**,
including RAD. The integrated CLI/shell parameters, failure/resume contract,
SNP treatment choices and standalone existing-tree entry are maintained in the
[common WASTER branch-length guide](waster-branch-lengths.md). Confirm the
engine/model/SNP treatment before analysis; do not infer them from the data type.
