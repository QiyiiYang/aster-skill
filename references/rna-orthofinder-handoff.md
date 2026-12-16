# RNA assembly → BUSCO assessment → OrthoFinder handoff

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

Confirmed direction, 2026-12-04; formal genome and RNA entries implemented
2026-12-06. Both use the common representative/ID/CDS preparation and runner.
Read [the dual-entry input schema](orthofinder-inputs.md) before migration from
the old scripts. L3-02 evaluation and downstream tree integration remain separate.

```text
L1-02 RNA QC
  → cleaned_reads.tsv
L2-01 RNA assembly, CDS/protein preparation and source screening
  → protein_inputs.tsv + matched CDS/protein files and sequence-ID maps
L2-03 BUSCO proteins-mode assessment of these protein sets
  → assessment.tsv + native per-sample reports
Review sample quality and record the selected analysis units
L2-05 OrthoFinder
  ← the selected L2-01 protein sets, with BUSCO reports as quality evidence
  → orthogroups and associated sequence/ID mappings
L3 alignment and gene/gene-family tree workflows
```

## What crosses the boundary

| Artifact | Role |
|---|---|
| L2-01 `protein_inputs.tsv` | Existing required columns `sample`, `protein_fasta`; retain optional `screen_policy` and `screening` |
| L2-01 final screened protein FASTA per analysis unit | OrthoFinder sequence input; the same protein set assessed by BUSCO, after documented sample selection |
| L2-03 `assessment.tsv` and per-sample BUSCO reports | Quality evidence, associated by the exact sample label |
| Matched CDS FASTA, `id_map.tsv` and cluster membership | Preserve the protein-to-CDS relationship and provenance for downstream nucleotide/codon analyses |
| Screening evidence and sample/taxon mapping | Explain input composition, flagged sequences, sample exclusions and biological identities |

BUSCO completeness assessment does not replace the protein set with BUSCO-only
sequences. Use the complete final protein set under the recorded screening policy;
do not restrict OrthoFinder to complete/single-copy BUSCO hits. Extracting BUSCO
markers for an independent tree is a separate analysis.

L2-03 assessment also publishes busco_results.tsv for its independent, hardened
BUSCO-marker collector. With explicitly supplied matched CDS it can export verified
nucleotide markers for L3; this marker branch is independent of the new
RNA-to-OrthoFinder entry and does not change the proteome input contract above.

If proteins are changed after assessment, regenerate the corresponding BUSCO
assessment or explicitly record that the old report no longer describes the new
input. No completeness, duplication or contamination cutoff is specified here;
reports do not automatically remove samples or sequences.

## Input identities and biological representation

- One protein FASTA per selected analysis unit, with unique sample labels and
  unique sequence IDs. Preserve the existing `sample|ORF_ID` namespace exactly
  once and keep CDS/protein IDs matched.
- Define the mapping from samples to biological taxa before a future run.
  Multiple individuals of one species are not automatically merged or relabeled
  as one species; specify which units the analysis will represent.
- User-clarified default (2026-12-11): retain the longest protein/CDS isoform for
  each gene, with its corresponding coding transcript. Use an explicit gene/transcript
  mapping and record source IDs, lengths and the selected representative. Keep
  distinct genes and their true duplicate copies.
- CD-HIT-EST similarity clusters do not establish gene identity or implement
  this rule. If gene/transcript/protein/CDS relationships
  are missing, obtain the required mapping or ask before substituting another
  length criterion. Full mRNA/UTR lengths are evidence, not the selection score. Equal-length
  alternatives need a confirmed tie rule before selection.
- Preserve screening policy: report-only inputs may still contain flagged or
  unresolved proteins. BUSCO scores cannot certify absence of contamination.
- Do not repeat TransDecoder, CD-HIT or source screening implicitly inside the
  OrthoFinder entry. Any later sequence filtering needs its own provenance and
  updated protein/CDS mappings.

## OrthoFinder to downstream analyses

### Species tree used within OrthoFinder

User-confirmed default (2026-12-05): let OrthoFinder infer its own species tree
in a full run. This source choice is already confirmed; do not ask again merely
to approve the default. Use the supplied environment's frozen OrthoFinder version
under the [environment policy](environment.md#orthofinder-version-policy); verify
and record it rather than asking users to choose it per run. Confirm inputs and
run settings as usual. Derive the internal algorithm and output contract from
that frozen version. The provided `aster_skill_3.12` now supplies OrthoFinder 3.2;
the earlier environment smoke is separate from the new dual-entry validation.

Optionally recommend a WASTER tree as the supplied species tree. Use it only
after the user selects that alternative and confirms the tree and rooting.
OrthoFinder's `-s` option requires a rooted species tree; a WASTER output is not
automatically a rooted, compatible input. Validate Newick, unique tip labels,
the exact OrthoFinder analysis-unit set and any sample-to-species mapping. Ask
before pruning, merging samples, relabeling ambiguities or selecting a root.
Record the tree source, file, rooting and label mapping. See the
[official input option](https://github.com/OrthoFinder/OrthoFinder#command-line-options).

This tree supplies the hierarchy for HOG/orthology interpretation. It does not
automatically replace the separately inferred downstream species trees from
the HOG and single-copy datasets. If the input tree changes, regenerate affected
inference in a separate recorded run and identify the HOG node from that run;
do not reuse old node labels or HOG tables as if the tree were unchanged.
The new runner implements external-tree parsing/exact-tip/bijective-map checks;
rooting remains an explicitly confirmed input, not an inferred property.

### Phylogenetic datasets

User-confirmed direction (2026-12-05): both HOG and single-copy datasets can
continue toward phylogenetic inference; prepare and assess them separately.

- **HOG dataset**: confirm the target ancestral node and included taxa before
  extracting hierarchical orthogroups. HOG membership does not imply single-copy
  status. Retain actual gene copies, align each family and infer family trees;
  route multi-copy family trees with their gene-to-species mapping to ASTRAL-Pro.
  MCL orthogroups from an early-stopped run are not a substitute for HOG inference.
  Export the corresponding **CDS for each retained gene copy** for downstream
  alignment and trees; proteins establish orthology, not a parallel L3 dataset.
- **Single-copy dataset**: record the included taxa and the agreed single-copy /
  missing-data definition, then export one sequence per represented taxon per
  locus. Align and infer locus trees for the applicable ASTRAL route. Report
  counts before and after evaluation, taxon coverage and informative content.
  The sequence per locus is its validated matching **CDS**, not the peptide or
  full assembled transcript. Use the same representative and gene/tip map.
- **Insufficient single-copy genes**: if too few suitable genes remain, tell the
  user that this dataset is unsuitable for continuing the intended phylogenetic
  analysis and pause that branch. There is no universal numeric cutoff here:
  propose and confirm a criterion for the actual taxon sampling and analysis.
  Report the retained count and reason; do not silently relax filters, replace
  the dataset or continue to a species tree. The HOG branch can still be assessed
  independently under its own confirmed plan.

Sequence suitability evaluation/filtering belongs to L3-02; the new exporter
publishes typed pending evaluate_inputs.tsv, while its evaluator remains pending.
Unaligned CDS requires L3-01 length prefilter and alignment before L3-02 evaluation; counts alone do
not establish tree readiness.
Orthogroup membership tables or raw FASTA are not gene trees. Do not automatically
remove paralogs or select the longest gene in a family to force single-copy status.

The user confirmed CDS as downstream alignment/tree input for RNA as well as
genome/SOG routes. RNA's proteins still enter BUSCO assessment and OrthoFinder;
after orthology selection, export the exact matching CDS of the same selected
transcript. Never choose a different isoform, align whole transcripts instead,
or reverse-translate a peptide to invent CDS. Missing/mismatched CDS blocks that
handoff. The shared exporter now publishes CDS-only evaluation rows; protein
copies remain evidence/internal guides. The confirmed alignment protocol is
L3-01 protein-guided CDS projection with MAFFT L-INS-i by default, after the
length prefilter; reuse the original confirmed genetic codes. L3-02, evaluated
tree adapters and real-data end-to-end validation remain separate pending work.

## Implementation status

Both `rna_orthofinder.sh` and `genome_orthofinder.sh` now use the shared explicit
manifest and `orthofinder_pipeline.py`. RNA checks L2-01 inputs/results and BUSCO
assessment evidence, preserves the existing namespace and avoids repeating
prediction/deduplication. `orthofinder_inputs.py` selects longest eligible
protein/CDS isoforms, validates translation and normalizes namespaces within
the entry. Pass its prepared representatives/maps directly to the separate
[WGDI/SOI route](synteny-orthology.md) validates matching coordinate/orthology inputs.

`export_datasets.py` prepares copy-preserving HOG and user-defined single-copy
datasets, including matched CDS and tip maps, after the node/taxa/criteria are
confirmed. It reports insufficient single-copy counts and blocks that branch.
See [input/export contracts and remaining limitations](orthofinder-inputs.md).

This explicit RNA route takes precedence over the earlier generic recommendation
to use OrthoFinder only for supplementary gene-family questions. It does not
change the default recommendation for every other input type.

## RNA translation boundary

The current L2-01 RNA preparation translates CDS with standard nuclear code 1,
including representative validation. It does not expose a nonstandard-code
setting. Confirm this code is appropriate before preparing that RNA run.
Unknown or nonstandard codes block this entry. Do not assume code 1 or relabel
its translated products with a different code downstream. Matched externally
prepared CDS/proteins may be considered for L2-05 with its supported explicit codes.
The current RNA entry also requires L2-01 source manifests/results and L2-03
assessment evidence, as specified in orthofinder-inputs.md. A general adapter for
external nonstandard-code RNA products is not implemented. Do not fabricate
upstream receipts or claim those products can run directly through this wrapper.
Terminal and internal stops remain retained under the confirmed policy.
