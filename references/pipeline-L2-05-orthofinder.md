# L2-05: OrthoFinder

Before a concrete analysis, follow the [Skill-wide confirmation rule](analysis-confirmation.md).
Both annotated genomes and prepared RNA assemblies have formal script entries.
For supplied **genome FASTA+GFF3**, the coding-gene route is longest
protein/CDS isoform → matched CDS extraction/translation → OrthoFinder HOG/native pairs
→ single-copy/family CDS → L3 alignment/filtering/trees.
WGDI/SOI refinement is a selectable branch when suitable coordinates exist and
the user chooses synteny integration. HOG and single-copy outputs can continue
without it. Follow the [input contract](orthofinder-inputs.md)
for route eligibility and required evidence.
Read [genome routes](genome-phylogeny.md). The current executable
genome inference shell starts from prepared protein/CDS/maps. The new
`prepare_annotated_genomes.py` front end creates those inputs and matching WGDI
coordinates/lens/ID maps from existing FASTA+GFF3; see
[annotation extraction](genome-annotation.md).
No new annotation is required or developed here.
Confirm inputs, biological representation, gene/transcript/product mapping and coding lengths,
genetic code, resources and unresolved choices before running. Reuse the already
confirmed longest-protein/CDS and internal-species-tree defaults.

| Entry | Input and role |
|---|---|
| `prepare_annotated_genomes.py` | Genome FASTA+GFF3 → longest coding isoform, matched CDS/protein, OrthoFinder/WGDI manifests and original-ID maps |
| `genome_orthofinder.sh` | Supplied annotation protein/CDS sets plus explicit transcript relationships/lengths |
| `rna_orthofinder.sh` | L2-01 final screened protein/CDS sets plus transcript/ID/cluster evidence and L2-03 assessment |

Both inference shells invoke `orthofinder_pipeline.py`, select the longest protein per gene,
validate matched CDS/protein translation and retain each distinct gene/copy.
RNA does not repeat TransDecoder or CD-HIT. Existing `sample|ID` prefixes are
preserved once. Internal and terminal `*` are retained in genome/RNA proteins
and their matched CDS, recorded as QC without stop-driven exclusion/truncation.
WGDI/SOG use the same unchanged representative protein sequences.
The old RNA shell API (`TRINITY_DIR`) and minimal genome manifest
are replaced: migrate inputs to the explicit schema rather than guessing missing
relationships. Historical packages/results remain separate.

Read [input schemas, runtime, execution and export](orthofinder-inputs.md)
for required TSV/JSON fields and the complete operational contract. Read
[RNA/BUSCO handoff](rna-orthofinder-handoff.md) for quality-evidence
scope and upstream provenance. Neither entry develops genome assembly/annotation.

```text
Annotated genome proteins/CDS + gene/transcript relationships ─┐
                                                            ├→ representatives → OrthoFinder 3.2
RNA QC → RNA preparation/screening → BUSCO source assessment ─┘
  → inspect available HOG nodes → confirm dataset settings
  → HOG / single-copy matched CDS export → L3-01 CDS alignment → L3-02 evaluation (pending)
```

Use the frozen supplied OrthoFinder 3.2 through an execution-host runtime;
manager and absolute paths are configured generally, not tied to a server.
Internal species-tree inference is the confirmed default. The optional external
rooted-tree input validates Newick, unique/exact tips and any explicitly supplied
bijective label map; it records source/rooting and does not root/prune/merge.
Changing the tree requires a new run and fresh HOG/node selection.

`export_datasets.py` / `export_orthofinder.sh` exports either or both confirmed
branches. HOG export keeps copies; single-copy export uses the agreed analysis
units and minimum represented-unit count, without choosing one gene from a
multi-copy family. Root HOGs use final `Orthogroups/Orthogroups.tsv`; nonroot HOGs
use the selected actual node table. Early-stopped MCL groups are not accepted.

For both genome and RNA sources, **matched CDS is the downstream alignment/tree
input**. Proteins remain input/evidence for OrthoFinder and synteny; its internal
protein alignments do not define a protein L3 branch. The exporter retains protein
copies as evidence but lists only nucleotide CDS in `evaluate_inputs.tsv`.

Outputs preserve representative decisions, gene/transcript/protein/CDS maps,
raw source evidence, native logs and hashes. `available_hog_nodes.tsv` describes
this run's nodes. Dataset exports provide unaligned protein/CDS FASTA,
`gene_tip_map.tsv`, statistics and `evaluate_inputs.tsv`. Too few single-copy
loci blocks only that branch; thresholds must be confirmed for the actual task.
No L3-ready manifest is published. L3-01 now provides protein-guided CDS alignment
after length prefiltering; L3-02 suitability evaluation and evaluated nucleotide
L3-04 integration remain separate pending work.

Run compute within an allocation, with capability-based staging where required.
Confirm `full` or `core_assign`, independent search/analysis threads and resources.
For core_assign, the explicit core and ordered batches must partition the manifest;
no automatic core selection or sample-count-based switching occurs. Core runs MSA,
then each batch expands the previous result. Internal species trees may change
during assign; this is not fixed-backbone placement. External trees remain a full-mode option.
Identical `--resume` validates fingerprints and outputs. Explicit modes support
native `-b/-fg/-fgt/-fst` continuation and deliberate stage stops, with no early
HOG completion. Legacy configs retain separate full attempts after failure. Input/settings/code
changes require a new output path. See the operational reference for recovery.
Preparation streams global maps; export uses disk-backed sequence/membership
lookups and streams manifests instead of loading all proteomes into memory.

## Selected annotated-genome WGDI → SOI → SOG branch

For suitable chromosome-level annotated genomes, this is a formal selected
homology-refinement route after OrthoFinder, not only a supplementary WGD
question. Reliable coordinates, eligible biological representation and explicit
comparisons remain prerequisites. The independent modules are:

1. Supply selected gene representatives and explicit coordinate/product mappings.
   Use the OrthoFinder entry's `prepared/proteomes/` and representative maps;
   namespace normalization and protein checks already occur within the entries.
2. `wgdi_pairwise.sh` reads the sample manifest and explicit JSON settings. Its
   normalizer validates WGDI-specific coordinates (not GFF3), regenerates per-chromosome
   order/counts and records all mappings. It runs only declared comparisons.
3. `soi_filter_cluster.sh` verifies that WGDI and OrthoFinder use identical proteins,
   adapts new compressed or old native ortholog tables, applies confirmed OI settings,
   and clusters the unweighted synteny graph with resource-bounded MCL.
4. SOG means syntenic orthogroup and can contain multiple copies. Use
   `export_sog_cds.py --soi-run ... --orthofinder-run ... --config ... --output-dir ...`
   for copy-preserving family and/or strict single-copy **CDS**, with tip/sequence
   maps and pending/blocked evaluation inputs. The old protein-only extractor
   remains diagnostic and cannot publish alignment inputs.

Read [WGDI/SOI input schemas, settings and boundaries](synteny-orthology.md)
before rendering this optional branch. Required choices must be confirmed;
example OI thresholds and WGDI defaults are not automatic recommendations.
For real data, first confirm and run a bounded WGDI/SOI parameter gradient,
compare recovery, per-unit coverage, copy composition and membership stability,
and present a reasoned recommendation. Wait for the user's explicit candidate
selection before promoting results downstream. These wrappers execute one
configuration at a time; candidate SOGs remain diagnostic until selected.
All trials are retained; no automatic best-parameter selection or relaxation.

The confirmed downstream branches are **copy-preserving SOGs → ASTRAL-Pro** and
**strict single-copy SOGs → ASTRAL-IV / eligible wASTRAL**. Each independently
passes L3-01 alignment, L3-02 evaluation and L3-04 gene/gene-family tree inference. Preserve unique gene
tips and gene-to-unit maps for the family branch; do not discard copies to fit
the single-copy method or pool the two tree sets. Both SOG CDS export branches
are implemented, as is L3-01 protein-guided CDS alignment after length prefiltering;
L3-02 and the evaluated L3/ASTRAL-Pro map adapters
still require work. Read the reference's handoff limits before execution.

Pairwise blocks alone do not establish a multispecies single-copy set. This branch
is not a replacement for copy-preserving HOG family inference. Existing scripts
verify identical resumes; preserve results and start new targets for changed runs.
Old shell settings/output-directory interfaces need migration to the explicit
JSON/receipt contract. Historical WGDI/SOI validation is separate from the new checks.
