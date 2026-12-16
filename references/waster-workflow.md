# WASTER QC-reviewed backbone and combined placement workflow

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

This implements the user's 2026-12-03 workflow. `waster_pipeline.py` exposes
`qc`, `plan`, and `run`; these stages deliberately stop for user review between
QC and inference. Python 3.10+, Biopython and NumPy are required. Activate a
verified environment or give its Python executable explicitly. `fastp`, WASTER
and BBMerge/Java are separate configurable tools.

## 1. Ask first and define the candidate inputs

After recommending WASTER, explicitly ask and receive the user's answers about
available reference genomes and prior relationships. Confirm which FASTQ samples
the user wishes to consider. Do not fill in unknown answers as no. Record answers
in JSON only after the user actually provides them, for example:

```json
{
  "confirmed_by_user": true,
  "reference_genomes": true,
  "relationship_prior": true,
  "db_species_count": 16,
  "seed": 233
}
```

`db_species_count` is an explicit representative/input budget (default 16 if
omitted), not the number of samples eventually inferred. If explicit selections
or selected reference assemblies exceed it, revise the budget or decisions;
the planner will not silently drop them. This number and the actual selected
count are recorded in the plan. Reference genomes are recommended for mode 2;
the user can mark a particular unsuitable assembly `db=no`.

Candidate samples are a headered TSV with `sample`, `taxon`, `kind` and optional
`path`, `r1`, `r2`, `group`. `kind` is `genome`, `paired`, or `fastq`; use `path`
for genome/single-end FASTQ and `r1`/`r2` for paired FASTQ. Source paths can be
absolute or relative to the TSV. `group` records a user-supplied diversity group.

The unique `sample` ID is the Newick tip label. `taxon` is biological species
metadata used for species-level representative sampling. Multiple individuals
of the same species remain distinct tips; this implementation does not silently
collapse individuals or merge their SNP rows.

## 2. QC and read the existing contamination evidence

The user chose to use existing contamination reports. Normalize their conclusions
to a TSV with `sample`, `assessment`, `evidence`; preserve the original report
paths/classifier/database/version/criteria in `evidence` or linked project notes.
Assessment is `none`, `suspected`, `severe` or `unknown`; every supplied assessment
needs a nonempty evidence reference. Samples absent from this evidence table are
explicitly recorded as unknown, never as contamination-free. The pipeline does
not infer taxonomic contamination from Q30 or adapter content.

```bash
python3 pipeline-templates/L1-01-waster/waster_pipeline.py qc \
  --samples samples.tsv --contamination contamination.tsv \
  --output-dir /work/run01/qc --fastp /path/to/fastp --threads 4
```

Run substantial QC inside a SLURM allocation. Samples are processed serially.
For FASTQ, fastp generates before/after metrics, HTML/JSON and cleaned reads.
It detects adapters for paired-end input. The minimum retained length defaults
to 36 bp and is configurable with `--min-length`. Genome input receives basic
FASTA validation/normalization; this does not replace assembly or contamination
assessment. Raw sources remain unchanged.

`review.tsv` contains suggestions and blank `decision` cells. Severe or suspected
contamination suggests `query` (defer from the first backbone), rather than
deleting the sample. Low post-QC Q30/retention also suggests review/defer, separately
from contamination: defaults `--low-q30 0.8` and `--low-retention 0.5` are adjustable
review triggers, not scientific contamination thresholds. An assessment of
unknown remains visible for the user to evaluate.

## 3. User reviews the split and creates the plan

Fill **every** `decision` as `high_q`, `query`, or `omit` and `db` as `auto`,
`yes`, or `no`. Reference genomes used in the DB also enter high_q mode 3/4 and
become backbone tips. Keep `reason` for the decision, especially when overriding
a defer suggestion. `query` means separate later SNP calling followed by placement
of all queries together in one final tree. `omit` means the
user explicitly excludes this sample from the current analysis: no DB, backbone
or later placement; original data and existing QC results are retained. Do not
automatically label a contaminated sample omit; suggest query and ask the user
to review it. A deferred/omitted sample cannot be forced into the shared DB.
A warning can only be overridden into `high_q` with a reason. Evidence
classified as unknown stays visible during this review.

```bash
python3 pipeline-templates/L1-01-waster/waster_pipeline.py plan \
  --qc /work/run01/qc/qc.json --decisions /work/run01/qc/review.tsv \
  --answers answers.json --output /work/run01/plan.json
```

The plan validates source/QC integrity and the complete decision table. It needs
at least four distinct high_q tips for the backbone. Mode-2 inputs are selected
among high_q inputs: explicitly selected inputs first, then eligible
reference genomes (normally one per species), then representatives to fill the
stated budget. With priors, candidate species require consistent group labels
and coverage is balanced by group. Without priors, selection is uniform over
species without replacement; multiple filenames do not give a species more
selection weight. Seed, inputs, groups, decisions and actual sampled count are
recorded. No WASTER command is executed by `qc` or `plan`.

## 4. Execute the reviewed plan

Inside a suitable SLURM job, provide explicit executables and node-local scratch:

```bash
python3 pipeline-templates/L1-01-waster/waster_pipeline.py run \
  --plan /work/run01/plan.json --output-dir /work/run01/inference \
  --scratch-root /local/JOB_ID --waster /path/to/waster --threads 16 \
  --branch-engine USER_SELECTED_ENGINE --branch-executable /absolute/selected/executable \
  --branch-version PINNED_VERSION --branch-model USER_CONFIRMED_MODEL \
  --branch-snp-treatment USER_CONFIRMED_TREATMENT --branch-seed CONFIRMED_SEED \
  --java /path/to/java --bbtools-jar /path/to/bbtools.jar --heap 4g
```

Replace JOB_ID with the actual allocation's path and verify its capacity.
Use a new inference output directory. The command stages inputs serially to
scratch and calls `prepare_reads.py` for BBMerge of selected paired-end samples;
genome and single-end inputs also become ordinary files. Production execution
requires `SLURM_JOB_ID`. `--allow-local` is solely an explicit escape for reviewed
lightweight tests, not a recommendation to run a high-memory job on a login node.
Plan enough node memory for mode 2 (normally a 96 GiB-class allocation for the
current implementation) and sufficient scratch for staged inputs, DB and matrices.
The program checks thread allocation; job-specific memory/scratch budgeting is
still required, and it does not infer a safe budget from host CPU count.

The rendered `waster.sh` is a wrapper around this `run` command using an explicit
Python/environment path. `waster_slurm.sh` runs that already-rendered script.
Create scheduler `LOG_DIR` before submission and keep it outside the inference
output. Use `scripts/render_template.py --config ... --output ...`, then audit
the rendered scripts. No relative `env/conda_init.sh` path is used.

All tree-producing WASTER routes require fixed-topology ML lengths, not just
RAD. Follow the [shared branch-length contract](waster-branch-lengths.md) for
the six required `BRANCH_*` shell fields, SNP treatment and version binding.
Missing/invalid choices stop before mode 2. No-query and combined-query runs
both estimate lengths after their final WASTER tree exists, on scratch.

### Commands and artifact layout

```text
db/ref.fa.tsv: selected genomes and high_q representative FASTQ
  waster --mode 2 -i ref.fa.tsv -o patterns.db --sampled M

high_q/snps/high_q.tsv: all user-approved first-round inputs
  waster --mode 3 -i high_q.tsv -o high_q.snp.fa --continue patterns.db
  waster --mode 4 -i high_q.snp.fa -o high_q.nw

queries/SAMPLE/: call SNPs for each deferred sample separately
  waster --mode 3 -i single_query.fq.tsv -o query.snp.fa --continue patterns.db

final/: after all query SNPs have succeeded
  cat high_q.snp.fa Q1/query.snp.fa Q2/query.snp.fa ... > all.snp.fa
  waster --mode 4 -i all.snp.fa -o all.nw -C -c high_q.nw

branch_lengths/: required for every WASTER input route
  shared estimator: all.snp.fa + fixed all.nw -> branch_lengths.nw
  IQ-TREE -te / RAxML-NG --evaluate; user-confirmed model and SNP treatment
```

The implementation uses absolute paths and records `-t` and `--seed`; `--sampled`
is the actual M selected DB records so both discovery passes visit all selected
inputs. Each query uses the same original DB for SNP calling. After every query
passes validation, concatenate their SNP rows with the original high_q matrix
in the plan's recorded query order and execute **one** constrained mode-4 call.
The final tree contains all high_q and all query tips, while preserving the
original high_q topology. Reference genomes used in the DB are also high_q tips
in the backbone and final tree. All inputs eligible for a prior-based DB plan need
consistent nonempty group labels, including already selected references.

### L5 handoff

For downstream discordance questions, WASTER bypasses the general L5-01
physical-window/locus summaries and routes the matching final SNP/site-pattern
FASTA plus final tree to [L5-02](l5-analysis.md) for Dstar or Dstar-branch assessment. Use the top-level receipt and the confirmed outgroup to check and root the branch-length tree.
This avoids orthology assignment and per-locus gene-tree estimation in this
route. It does not eliminate uncertainty from SNP ascertainment, linked sites,
sampling, QC or model assumptions. Confirm compatibility of the installed Dstar
tool with the variant-only WASTER matrix, outgroup/root, sample-to-species map,
focal quartet/branch and settings before running. Neither Dstar mode should be
described as physical sliding-window visualization here.

The supplied upstream `algorithms.hpp` implements `-C` as `-r 1 -s 0`.
With `-c high_q.nw`, `constrainedRun` initializes that backbone; `addGuideTree`
shuffles the missing-tip order and `PlacementAlgorithm::run` inserts them one
at a time into the growing tree. This is a greedy placement procedure, rather
than separate independent query trees or a guaranteed global optimum. Preserve
the seed, input order, binary version and command. The program can randomize
the internal tip order even when the concatenation order is recorded.

Checks include nonempty DB with positive SNP-position count, expected labels,
equal SNP sequence lengths, nonempty/called bases and effective backbone sites
under the supplied standard WASTER filter. Newick uses Biopython; the constraint
tree must be fully resolved. Final output must contain exactly the original
high_q tips plus every query, each once. Its induced high_q unrooted splits must
be unchanged. With no queries, publish the backbone matrix/tree in `final/`
without a redundant constrained mode-4 call.
An optional `--root SAMPLE` must name an existing high_q tip; otherwise rooting
is not biologically interpreted. Prior morphology selects DB representatives;
it does not constrain the first backbone's topology.

Each mode/query SNP stage and the final combined-tree stage has its own logs,
command JSON, SHA-256 checkpoint and outputs. `queries/SAMPLE/` contains SNPs,
not a separate tree. `final/` holds `all.snp.fa`, `all.nw`, and `assembly.json`
recording the source matrices and concatenation order. A failed query blocks
the final tree; already completed SNP stages remain available for resume.
Failed stages remain in `.partial-*` directories. `--resume` verifies the plan,
binary and outputs before reuse; an existing global completion marker is archived
while revalidation runs. A corrupt prior output or a changed plan requires
investigation/new output, not silent overwrite. Temporary scratch is disposable;
stage outputs and failure logs stay in the persistent inference directory.
Runs from the former independent-tree implementation require a new output
directory because the code signature and placement contract changed.

`branch_lengths/` now archives the actual selected alignment, ML tree, native
logs, plan and checkpoints. The root receipt is only COMPLETE after this step;
it publishes `topology_tree=final/all.nw`, ML
`final_tree=branch_lengths/branch_lengths.nw` and the selected `branch_alignment`.
ML failure preserves final WASTER stages and scratch failure logs; matching
resume reuses those stages. The old run/config schema needs migration; existing
final tree/panel pairs may use the standalone estimator without repeating mode 2/3.

## Interpretation and verification boundary

For RAD-seq/ddRAD/GBS continue with the [fixed-topology length route](rad-seq.md).
Use the final all-tip tree and matching panel, including deferred samples and
reference tips. Confirm engine/model/ascertainment treatment before execution.

A deferred sample's successful placement is an analytical result, not evidence
that contamination disappeared or that the placement is biologically correct.
Keep its QC flag and original evidence attached when interpreting the tree.
Low information/all-missing SNP rows or changed backbone cause failure rather
than a false successful result. The final tree includes all queries under the
fixed high_q constraint; it is not an unconstrained de novo reconstruction of
all samples. This workflow does not automatically diagnose introgression/ILS.

Orchestration tests use tiny substitute executables to exercise modes, review
gates and failure behavior. Real FASTQ/DB stages and full biological validation
remain separate from those tests. The supplied upstream `SNP::add` negative-index
concern is still unresolved; no upstream algorithm is silently modified here.
