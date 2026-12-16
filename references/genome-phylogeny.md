# Genome FASTA: four routes by research goal

Start with the [four-route decision table](../tool-selector/references/data-routes.md#genome-fasta).
For existing HAL, MAF or aligned FASTA, go straight to [WGA intake](../tool-selector/references/data-routes.md#wga-intake).
Genome assembly and de novo annotation remain external preparation.

## 1. WASTER for rapid inference or guide trees

Use [L1-01](waster-workflow.md) to infer a k-mer/SNP topology and [estimate ML branch lengths](waster-branch-lengths.md)
on that fixed topology. Review root and distance scale before reusing it as a guide.

## 2. Cactus / MULTIZ for coordinate alignment

Use [L3-01 guide preparation](wga-guide-tree.md) for new Cactus or MULTIZ/ROAST guides. ROAST execution is external.

Start from the [actual input](../tool-selector/references/data-routes.md#wga-intake).
Use the [WGA FAQ](../tool-selector/references/comparison-guide.md#wga-faq)
for explanations and [parameter advisor](../parameter-advisor/wga.md) for choices.

```text
Supplied chromosome-level genome FASTA
  → confirm assembly/haplotype/subgenome representation and existing soft masking
  → confirmed rooted guide tree and suitable branch lengths
  → L3-01: Progressive Cactus → HAL → coordinate-preserving alignment export
  → L3-02: WGA-specific alignment/homology quality review and selected filtering
     ├→ L4-02 site-based inference → CASTER or SVDquartets
     └→ coordinate windows → L3-04 window trees → L3-05 → L4-01 ASTRAL-IV / eligible wASTRAL
```

L3-01 has two alignment branches: per-locus/CDS MAFFT and independent
[WGA stages](wga-workflow.md). WGA must not run through the per-locus MAFFT script. Supplied WGA
skips recomputing the alignment, not its input validation or L3-02 review.
L4-02 describes the matrix and support requirements for CASTER and SVDquartets. Both execution adapters are pending. Repeat preparation, Cactus and HAL export remain in L3-01.

Confirm taxon/ploidy, input genomes, masks, guide/root/length scale, export
reference/target chromosomes, duplicate/orthology policy, output format and
resources before execution. Chromosome names are not proof of orthology;
chromosome-level assembly is not proof of phasing. Keep original coordinates,
strand and sample identities; do not infer one-to-one chromosome correspondence.
An eligible WASTER guide uses its mandatory fixed-topology ML length stage;
check its selected-panel length interpretation before using it in Cactus.

Choose audit only or native MafFilter AlnFilter2 after explicit confirmation.
Coordinate reuse requires upstream review. Preserve coordinate maps and WGA
statistics. Do not invoke wLCS, inherit its character normalization,
or automatically substitute TAPER/trimAl for this cancelled stage. The extracted
historical scripts were removed; the original supplied archive remains source evidence. The existing
locus/CDS filtering contracts continue to apply to their own routes.

Do not apply the gene-route 200/300 bp prefilter to whole chromosomes or each
raw MAF fragment automatically. WGA blocks and biological windows need their
own explicit unit/selection contract. HAL/MAF requires validated conversion to
the chosen CASTER input format and a suitable coordinate-preserving window
adapter; the existing per-locus filter alone does not establish this workflow.

## 3. ROADIES for sampling-based inference

Use [L3-01 ROADIES](roadies.md) when the primary goal is a species tree and the user accepts
sampling. Prioritize it for assemblies with missing or uneven annotation. The native workflow
allows multiple homologous copies and combines local trees with ASTRAL-Pro. Confirm a
single run or iterative sampling with cumulative trees. No guide or GFF is required.
Check group representation, homolog recovery and stability of focal branches.
A sampled tree can independently check other routes. It cannot supply coordinate windows.

## 4. OrthoFinder + WGDI + SOI for annotated coding loci

```text
Genome FASTA + existing GFF/GFF3
  → parse gene/transcript/exon/CDS relationships
  → longest protein/CDS isoform per gene (retain isoform decisions and ID maps)
  → extract that transcript's actual CDS → translate with the confirmed genetic code
  → L2-05: OrthoFinder → selected HOGs + native ortholog pairs/gene/species trees
  → WGDI collinear blocks + SOI orthology integration
  → compare confirmed parameter candidates → user selects one
  → synteny-supported sets (SOGs), retaining original HOG associations/provenance
     ├→ strict single-copy matched CDS
     │   → L3-01 length prefilter/protein-guided CDS alignment
     │   → L3-02 filtering/evaluation → L3-04 locus trees → L3-05 tree review
     │   → L4-01 ASTRAL-IV / eligible wASTRAL
     └→ copy-preserving family matched CDS
         → L3-01 length prefilter/protein-guided CDS alignment
         → L3-02 filtering/evaluation → L3-04 family trees → L3-05 tree review
         → L4-01 ASTRAL-Pro
```

This is an explicit chromosome-level annotated-genome route, not an automatic
BUSCO-only detour or a route reserved only for a WGD question. BUSCO/target-marker
sets remain separate alternatives when selected. Plain OrthoFinder HOG and
single-copy branches remain available without synteny when that route is chosen;
RNA proteins alone do not provide the chromosome positions needed for WGDI.

GFF provides features/coordinates, so the matching genome FASTA is also required.
The user clarified that longest means **protein/CDS**, excluding a terminal stop
from the length score. UTR/mRNA length and genomic intron span do not affect
selection. The implemented [annotation front end](genome-annotation.md) extracts
the matched CDS and translates it, retaining mRNA only as optional evidence.
Preserve strand, CDS segment order,
phase interpretation, gene/transcript/product identities and translation checks.
Equal-length ties, incomplete/missing CDS and inconsistent models
require explicit resolution; do not silently pick a shorter transcript, repair
a frame, invent a genetic code or discard a gene. Selecting one isoform per gene
does not collapse distinct duplicated genes.
Internal and terminal `*` and their original CDS codons are retained by the
user's confirmed policy. Stops are reported, without excluding the gene or
guessing a biological recoding; translated annotation exceptions remain metadata.

The same selected representatives must supply OrthoFinder proteins, matched
CDS and WGDI coordinates. WGDI's 6/7-column coordinate table is **not raw GFF3**;
conversion must retain explicit gene/product mapping, chromosome order and lens.
HOG denotes hierarchical orthogroup; SOG denotes syntenic orthogroup. SOI consumes
the native orthology evidence plus collinear blocks, not merely a HOG table with
a different label. Keep HOG and SOG products distinct. The user accepted the
current native orthology-pair handoff to SOI; an additional HOG↔SOG association
adapter is not a prerequisite for this route. Never call all SOGs single-copy.

For real WGDI/SOI data, run a confirmed bounded parameter gradient, compare
coverage/copy composition/block and group stability, recommend a candidate, then
wait for the user's explicit selection. Preserve all candidates and both output
branches. Proteins support orthology/synteny; the final alignment/tree sequences
are matched **CDS**, using the already confirmed protein-guided codon projection.
The two datasets retain separate gene/sample maps and are never pooled.

## Implementation boundary

| Part | Current evidence |
|---|---|
| Supplied protein/CDS/transcript maps → representatives → OrthoFinder | Implemented genome/RNA entries |
| WGDI coordinate normalization, native OrthoFinder-pair adapter, SOI/SOG, CDS export | Independent implemented modules; parameter choice and formal SOI deployment remain task/site-specific |
| Length prefilter, protein-guided CDS alignment, statistics and selected TAPER/trimAl | Implemented modules with synthetic native checks |
| Genome FASTA + GFF3 → representative CDS/protein, optional mRNA and WGDI input bundle | Implemented `prepare_annotated_genomes.py`; supported annotation hierarchy and explicit policies described in the extraction reference |
| ROADIES native de novo adapter | Three modes tested with a simulated driver. Native 0.2.0 accurate CPU run verified on five softmasked assemblies over two rounds. Other native modes remain unverified. |
| Workflow orchestration | Deferred to the user's planned Snakemake integration; no new top-level runner in this task |
| Repeat library/softmask, Cactus/HAL export, coordinate QC, native MafFilter and mapped FASTA conversion | Independent L3-01/L3-02 stages. Full-scale acceptance pending |
| [Physical windows](wga-windows.md) | L3-01 extraction and L3-02 comparison, filtering and confirmed FASTA export. Native-scale acceptance, tree analysis and CASTER handoff remain separate. |

Annotation extraction and independent WGA stages are available. Full-scale
WGA and final tree acceptance remain separate work. See
[OrthoFinder inputs](orthofinder-inputs.md), [synteny contracts](synteny-orthology.md),
[L3-01](../pipeline-templates/L3-01-alignment/) and
[L3-02](../pipeline-templates/L3-02-sequence-evaluate/) for existing contracts.
