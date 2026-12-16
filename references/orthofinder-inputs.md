# OrthoFinder genome and RNA entries

Both `L2-05-orthofinder/genome_orthofinder.sh` and `rna_orthofinder.sh` are formal
entries to `orthofinder_pipeline.py`. They share representative selection and
complete OrthoFinder 3.2 inference. Read the
[confirmation policy](analysis-confirmation.md) before a concrete analysis.
Development examples do not authorize actual scientific settings or inputs.
For recommendation priorities, use the [orthology recommendation scope](../tool-selector/references/data-routes.md#orthology-recommendation-scope).

## Supplied FASTA+GFF front end and complete genome route

The coding-gene route is genome FASTA+GFF3 → per-gene longest protein/CDS isoform →
its actual CDS extraction/translation → this OrthoFinder entry → HOG/native
orthology → separate single-copy/family CDS → L3-01
alignment → L3-02 filtering → L3-04 trees → L3-05 → ASTRAL-IV/wASTRAL or ASTRAL-Pro.
WGDI/SOI refinement is available with suitable coordinates and the user's
selection. Plain HOG and single-copy outputs do not require this branch.
See [genome routes](genome-phylogeny.md) for layer ownership and input decisions.

The new `prepare_annotated_genomes.py` front end extracts sequences from existing
FASTA+GFF3 and emits the prepared manifest below, plus WGDI coordinates/lens and
original-ID maps. Read [annotation extraction](genome-annotation.md) for its
input schema, supported models, explicit policies and run command. The inference
shell itself still consumes prepared protein/CDS/maps. Neither script predicts
new annotation or translates UTR-containing mRNA as CDS.

## Required decisions and inputs

Confirm the selected analysis units and their biological taxa, source annotation
or RNA preparation run, gene/transcript/product relationships, genetic code per
sample, proposed resources/timeout and tie
policy. Distinct individuals remain distinct analysis units unless another
representation has been explicitly established. Retain distinct genes/copies.

The user clarified on 2026-12-11 that longest means **protein/CDS**, carrying the
matched coding transcript. Rank by protein length after removing one terminal
`*`; a complete CDS has the corresponding coding length, excluding a terminal
stop codon. UTR/mRNA length and genomic span never enter selection. Missing
relationships are not inferred from FASTA names, CD-HIT clusters or similarity.
Equal longest proteins stop with `tie_policy=error`; `lexicographic` may be
used only after the user confirms that tie rule. Selected invalid CDS/proteins
stop without silently substituting a shorter isoform or excluding a gene.

Both entries take a TSV with these columns:

| Column | Meaning |
|---|---|
| `sample` | Unique safe analysis-unit label; no pipe or whitespace |
| `taxon` | Explicit biological taxon; multiple samples can share a taxon |
| `protein_fasta` | Supplied annotation proteins / final screened RNA proteins |
| `cds_fasta` | Matched CDS sequences, including alternative transcripts represented in the protein input |
| `transcript_map` | Explicit gene/transcript/protein/CDS relationships; mRNA length is optional evidence for genome inputs |
| `genetic_code` | Confirmed numeric translation-table ID for this sample |
| `transcripts_fasta` | Optional transcript sequence evidence for annotations; required for RNA |
| `id_map`, `clusters`, `screening` | Original L2-01 evidence files; required for RNA, optional for annotations |

Input paths may be absolute on the execution host or relative to their containing
TSV. JSON paths are relative to the JSON file. No development-machine path is
embedded. Sample and sequence identifiers use letters, numbers, `_ . | + -`,
starting with a letter/number; resolve incompatible IDs with an explicit map
before running. Descriptions after FASTA IDs are not used as identifiers.

`transcript_map` columns:

```text
gene_id  transcript_id  protein_id  cds_id  transcript_length
```

This is a tab-separated table, one row per eligible transcript/product. It must
cover exactly the final supplied protein and CDS sets. Product IDs can differ
between protein and CDS files. A transcript must have one unambiguous product
pair; multiple ORFs per transcript need an explicit resolved biological mapping.
Transcript lengths, when known, must be positive integers; leave the cell empty
if full mRNA exons are not annotated. Do not invent a transcript length from CDS
or genomic span. When a transcript FASTA is supplied, lengths are required and
checked. CDS must fit within a known transcript length, have complete codons,
and translate to its matched protein under the recorded code. **All terminal and
internal `*` are retained in outputs and passed to OrthoFinder**; their count and
positions are reported. For equality checking only, a single terminal marker may
be absent from a supplied protein while its CDS includes the stop. This does not
strip the output protein or CDS. Other translation mismatches still stop execution.

Representatives are selected **within the supplied eligible set**. The entry
does not recover isoforms/genes removed by upstream screening or similarity
reduction. In particular, CD-HIT clusters can merge distinct genes and do not
establish gene identity. Resolve unsuitable upstream reductions before using
these inputs; preserve cluster membership as evidence rather than declaring
lost copies restored.

## RNA-specific evidence

RNA JSON additionally requires three existing TSV paths:

- `rna_inputs`: L2-01 `protein_inputs.tsv`.
- `rna_results`: L2-01 `results.tsv`, including protein/CDS/transcript paths.
- `busco_assessment`: L2-03 `assessment.tsv` for those source protein sets.

Join by exact sample labels. Protein/CDS/transcript/screening contents must match
the selected upstream files. Retain screening policy, namespace, ID mapping and
cluster evidence. The source `id_map.tsv` and `clusters.tsv` can contain extra
representatives removed during screening; the final retained proteins must be
covered consistently, and screening retained IDs must match exactly.

Do not rerun TransDecoder, CD-HIT or contamination screening in L2-05. Use the
complete screened protein set, not the BUSCO hit subset. BUSCO evidence refers
to the **source before representative selection**: if the protein set changes,
`input_summary.tsv` flags that reassessment is needed. Do not report an unchanged
source BUSCO score as a measurement of the new representative set. The old
assessment and its source identities remain in run provenance; this entry does
not automatically rerun BUSCO or apply quality thresholds.

## Runtime and execution

Export an execution-host runtime and render the chosen shell entry using
`--runtime-file`; see [runtime paths](runtime-paths.md). It binds Python and
`ORTHOFINDER_BIN` from `tools.python` and `tools.orthofinder`. Direct, Conda,
Mamba and Micromamba are supported. OrthoFinder subprocess dependencies must be
available in the runtime's declared environment/PATH. The entry checks the frozen
version **3.2**; optional package/build locks come from runtime metadata. It does
not install/upgrade software or ask for a version choice at analysis time.

Render parameters for either shell entry:
`SAMPLE_LIST_FILE`, `CONFIG_FILE`, `OUTPUT_DIR`, `RESUME` (`yes`/`no`).
Python/OrthoFinder/environment fields are bound by runtime. Without a runtime,
all path fields must be supplied explicitly; legacy bootstrap alone is not a
portable tool-binding plan.

New inference JSON requires explicit `mode` (`full` or `core_assign`),
`search_threads`, `analysis_threads`, `timeout` (seconds) and `tie_policy`.
The old `threads`/timeout/tie_policy schema is still accepted as the legacy full
workflow, with separate fresh attempts after failures. Do not mix `threads`
with the new schema. Optional `memory_budget_mb` records the confirmed allocation
budget and rejects a known smaller allocation; it is neither a memory prediction
nor a per-process limiter. Both thread counts must fit the allocation independently.
The already-confirmed species-tree default is internal inference. To choose an
external tree explicitly, add:

```json
{
  "species_tree": {
    "source": "external",
    "path": "/execution-host/project/rooted.nw",
    "rooting": "Description of the rooting confirmed for this analysis",
    "label_map": "/execution-host/project/tips.tsv"
  }
}
```

`label_map` is optional; if supplied, its `tip`, `sample` columns must form a
bijection covering the original tips and selected samples. Rooting is supplied
and confirmed externally; Newick alone cannot establish a biologically correct
root. No automatic rooting, pruning, collapsing individuals or relabeling occurs.
Record source/rooting/mapping and start a new inference run when the tree changes.

Run compute only in a verified single-node allocation. Node-local scratch and
storage paths come from the site's capability profile, not a server name;
stage source FASTA/evidence plus **every TSV/JSON containing paths** as declared
inputs/configs using [node-local staging](node-local-jobs.md). The runner uses
the staged output directory; it does not assume `/local/scratch` exists.
`--allow-local` / `ASTER_ALLOW_LOCAL_TESTS=yes` is only for reviewed small tests.

## Inference outputs and restart

- `prepared/proteomes/`, `prepared/cds/`: matched representative FASTA, IDs
  namespaced as `sample|protein_id` exactly once.
- `prepared/representatives.tsv`, `representative_decisions.tsv`: gene,
  transcript, protein/CDS, lengths and selection decisions.
- `prepared/evidence/`, `input_summary.tsv`: retained source evidence and counts.
- `attempts/native-*/`: original native working directory and command/logs;
  successful directories are not renamed, keeping OrthoFinder paths intact.
- `orthofinder_results.tsv`, `available_hog_nodes.tsv`: completed result and
  actual node labels/taxon membership from this run.
- `run.json`, `versions.json`, `inference.json`, `complete.json`: provenance,
  hashes and inference completion; completion does not mean tree readiness.

An identical `--resume` verifies input/settings/code/tool fingerprints and
prepared/native hashes. Completed inference is reused. With explicit `mode`,
unfinished phases use the native restart protocol below. Legacy-schema retries
preserve failed attempts and start a separate complete attempt. Changed inputs,
tree or settings require a new output directory. Signals terminate the tool
process group; inspect stale locks/owners before manual recovery. Prior public
receipts are archived when a matching run is resumed and invalidated if it fails.

## Many species: explicit core and ordered expansion

The [3.2 manual](https://github.com/OrthoFinder/OrthoFinder/blob/v3.2/README.md#advanced-usage---scaling-to-thousands-of-species)
recommends core/assign above 100 species. Its 64-species core is an example,
not a required count. Explain the tradeoff and obtain the user's choice of
mode, diversity-representative core and ordered batches. Never choose taxa,
randomize a core or switch modes automatically. Syntax example only:

```json
{
  "mode": "core_assign",
  "core_samples": ["sampleA", "sampleB"],
  "assign_batches": [["sampleC"], ["sampleD"]],
  "search_threads": 16,
  "analysis_threads": 4,
  "memory_budget_mb": 32768,
  "timeout": 86400,
  "tie_policy": "error"
}
```

Core and batches must form a disjoint, exact partition of the manifest; order
is retained. Both genome and RNA entries prepare all representatives under the
same biological contract. Core runs `-f ... -M msa -S diamond`; each batch runs
`--assign NEW --core PREVIOUS_RESULT`, cumulatively including earlier samples.
The previous result is hash-verified before and after expansion. Native assign
may add its profile-sequence FASTA/DIAMOND cache under WorkingDirectory; these
specific additions are recorded separately. Existing files cannot be rewritten
or removed, and unrelated additions are rejected. Each phase
retains its result, input proteins, logs and command; final public manifests
describe **all** samples only after the final batch completes. No `-pof` quadratic
pair-file export is requested.

Core's internal species tree uses concatenated single-copy alignments; assign's
default uses gene trees and ASTRAL-Pro. Expansion is not fixed-backbone tip
placement and may change HOG/node definitions. Choose HOG nodes from the final
result. Current core_assign supports **internal trees only**: the adapter rejects
an external full-set tree instead of pruning it silently. Full mode continues
to support the validated external rooted-tree input.

### Native stops and continuation

Use `--stop-after searches|orthogroups|gene_trees|species_tree` to stop the first
unfinished phase with `-op|-og|-ogt|-ost`. **searches means preparing search
inputs/commands (`-op`), not completing the sequence searches.** A stopped run
has `native-progress.json`, without a final completion/HOG/export manifest.
An identical `--resume` continues at the recorded stop using respectively
`-b|-fg|-fgt|-fst`, then completes remaining batches. To stop again, request a
later stage. Failed phases require an explicit reviewed
`--resume --restart-from searches`; a higher restart stage is allowed only if
that stage was previously recorded as a successful managed stop. OrthoFinder
`-b` reuses completed searches and schedules missing ones. No heuristic guesses
from a few filenames are used to certify a completed stage.

Rendered wrappers expose these controls through `ASTER_OF_STOP_AFTER` and
`ASTER_OF_RESTART_FROM`; leave them unset for ordinary execution. CLI controls
do not alter biological config/signatures. `native-progress.json` records native
attempt, ordered phases, statuses and hashes; OrthoFinder's own
`WorkingDirectory/run_state.json` retains native settings and core dependencies.
Never rename or selectively copy a live native tree. Resume in the same execution
workspace with its dependencies intact. A relocated archive can be exported,
but cross-workspace native continuation is not yet supported. After SIGKILL or
untracked edits, mismatching hashes block reuse; preserve the attempt, inspect
locks/owners and use a new output rather than editing receipts to force reuse.

### Memory and storage

Preparation holds at most one sample's proteins/CDS/mappings at a time and streams
global representative/decision tables. Export uses `export-index.sqlite` for
sequence/metadata lookups, duplicate-membership checks and locus bookkeeping;
FASTA, tip maps and evaluation manifests are emitted incrementally. It holds
one family at a time rather than every sample's sequences. Budget disk for an
additional indexed copy of prepared sequences and exported FASTA. This bounds
sequence-cache memory as sample count grows, but cannot bound OrthoFinder's own
search, graph, alignment or tree memory, nor a very large single sample/family.
Request resources from pilot evidence; no automatic coverage/sample-count sizing.

## HOG and single-copy export

After reviewing `available_hog_nodes.tsv`, confirm the target node/taxa and the
single-copy missing-data definition and minimum acceptable locus count. Run
`export_datasets.py` (or render `export_orthofinder.sh`) as a separate step. The
export config can contain either or both branches:

```json
{
  "hog": {"node": "N0", "taxa": ["sampleA", "sampleB", "sampleC"]},
  "single_copy": {
    "taxa": ["sampleA", "sampleB", "sampleC"],
    "min_taxa": 3,
    "min_loci": 20
  }
}
```

These are syntax examples, not recommended universal cutoffs. `min_taxa` counts
selected analysis units with exactly one copy; any multi-copy selected unit
excludes that group from the single-copy branch. HOGs retain actual copies from
the confirmed node/subset. In 3.2, root HOGs are the final
`Orthogroups/Orthogroups.tsv`, not early-stopped MCL groups or a required `N0.tsv`.
Other nodes use their actual `Phylogenetic_Hierarchical_Orthogroups/N*.tsv`.

Exports retain separate unaligned protein/CDS FASTA, `gene_tip_map.tsv`, `sequence_map.tsv`,
`dataset_summary.tsv` and `evaluate_inputs.tsv`. Single-copy tips are sample
labels; HOG tips preserve gene IDs/copies. Each row declares its sequence type
and `requires_mafft=1`. For both genome and RNA entries, the user-confirmed
downstream input is matched CDS: **only nucleotide CDS rows** enter
`evaluate_inputs.tsv`. Protein FASTA remains orthology/reference evidence and
may also support internal protein-guided CDS alignment; it is not a protein-tree
dataset. Use the sequence map to
count distinct analysis units when families retain multiple copies.
Insufficient single-copy loci are saved and reported as
`blocked_insufficient`; pause that branch without relaxing criteria. The HOG
branch remains independent. Other exports are `pending`, not L3-ready.

L3-01 now provides protein-guided CDS alignment after the length prefilter,
using confirmed genetic codes and terminal-stop handling. Review L3-02 filters and confirm the matching CDS map before L3-04.
Pass its publication to [L3-05](gene-tree-evaluation.md) before L4-01.
No automatic gene/species trees are submitted by these exporters.

Official contracts: [OrthoFinder 3.2](https://github.com/OrthoFinder/OrthoFinder/releases/tag/v3.2),
[versioned usage and output changes](https://github.com/OrthoFinder/OrthoFinder/blob/v3.2/README.md).
