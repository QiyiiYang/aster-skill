# Genome FASTA + GFF3 → coding representatives, OrthoFinder and WGDI

Use `pipeline-templates/L2-05-orthofinder/prepare_annotated_genomes.py` for existing
annotations. This step extracts annotated sequences; it does not assemble,
predict genes, discover ORFs or infer missing gene/transcript relationships.

## Why one coding representative per gene

The OrthoFinder 2026 methods used its `primary_transcript.py` utility to select
the longest protein variant per gene in a 1,789-species dataset
([Nature Methods](https://www.nature.com/articles/s41592-026-03126-6)).
The 2024 legume comparative-genomics study likewise retained the longest encoded
protein isoform before OrthoFinder
([Genome Biology](https://doi.org/10.1186/s13059-024-03393-6)).
These support one coding representative per gene, not merging distinct paralogs.
Their additional thresholds are not automatically adopted here.

The user clarified on 2026-12-11: **longest protein/CDS**, not longest full mRNA.
The front end ranks annotated CDS length minus a terminal stop codon; for valid,
complete CDS this equals three times the translated protein length. The prepared
genome and RNA entries rank actual protein length minus one terminal `*`, and
validate the selected CDS translation. UTR length, exon span and intron length
never influence selection. Equal coding lengths require the explicit tie policy.
The longest candidate is chosen before QC; an invalid longest isoform never
causes an automatic switch to a shorter isoform.

The user subsequently confirmed **retaining every internal and terminal `*`**.
Terminal-stop subtraction above is for length scoring only; it never removes
symbols/codons from outputs. A stop symbol does not cause sequence exclusion,
truncation, X/NNN replacement or a switch to a shorter isoform. CDS and translated
protein remain literal, with internal positions, terminal state and any annotated
translation exceptions recorded as report-only evidence.

## Confirm before a real analysis

Confirm sample/taxon and assembly/haplotype/subgenome representation; matching
FASTA/GFF3 versions; selected chromosomes/contigs; genetic code; tie, noncoding
and invalid-gene policies; and allocation/scratch resources. The script requires
all scientific policies explicitly. No chromosome names, reference set, ploidy,
genetic code or exclusion list is inferred. See [confirmation](analysis-confirmation.md).

Manifest TSV, one row per analysis unit; paths relative to this TSV or absolute:

```text
sample  taxon  genome_fasta  gff  genetic_code  contigs
```

`sample` uses the existing safe-ID contract without `|`. `taxon` is explicit.
`genetic_code` is an NCBI translation-table number. `contigs` is either an explicit
`all` or a TSV path with a `seqid` column matching original FASTA IDs exactly.
FASTA and GFF3 can be plain or gzip; FASTA first-token IDs must be unique.
The files must belong to the same assembly. GTF/GFF2 requires prior explicit
conversion and validation; renaming its suffix does not convert it to GFF3.

```bash
/absolute/env/bin/python /absolute/aster-skill/pipeline-templates/L2-05-orthofinder/prepare_annotated_genomes.py \
  --manifest /absolute/run/genomes.tsv --output-dir /absolute/run/annotation_bundle \
  --tie-policy error --noncoding-policy report_exclude --invalid-gene-policy error
```

These are illustrative policies, not authorization for research-data exclusions.
`lexicographic` chooses the smallest original transcript ID among equal longest
coding isoforms only when confirmed. `error` blocks completion; `report_exclude`
records the excluded gene/reason without selecting another isoform. A tie still
blocks under `tie-policy=error`, even with invalid-gene exclusion. Samples with
zero retained coding genes block completion. No minimum protein length or X
percentage filter is imposed in this input-adapter step.

Use an execution-host absolute Python path from the configured runtime, independent
of conda/mamba/micromamba. Production runs require a scheduler allocation; small
local checks may explicitly pass `--allow-local`. One node, serial samples;
FASTA and annotation use disk-backed indexes and at most one cached chromosome.
Stage the input manifest and its referenced files to a local working directory
when the site's filesystem architecture requires it. Generated manifests use
relative bundle paths, so copying the complete bundle preserves downstream inputs.

## Supported annotation and biological checks

- Explicit `gene → transcript → CDS` GFF3 hierarchy; optional exon features.
  Standard mRNA/transcript types and corresponding SO IDs are supported.
  Shared exon/CDS Parent lists and repeated multipart CDS IDs are parsed.
  Original percent-escaped IDs are decoded before preserving provenance.
- CDS segments follow transcription direction, including reverse complements
  on the minus strand. Phase must start at zero and agree across segments;
  phase bases are **not** removed separately from each segment. The phase bridges
  a codon across an intron, as defined in the
  [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
- Coordinates, Parent links, transcript/gene bounds, strand and exon containment
  (when exons exist) are checked. Overlapping segments, multiple products for one
  transcript, partial/pseudo annotations, incompatible
  `transl_table` and out-of-frame selected CDS are rejected or
  explicitly reported/excluded. Source errors are not repaired.
- Direct gene→CDS without a transcript, context-dependent genetic codes,
  trans-splicing/mixed strands and programmed frameshifts need a separate resolved
  annotation adapter. NCBI documents such exceptions; they are not safe to infer
  from ID suffixes ([NCBI GFF3](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/)).
- Standard and explicitly selected ordinary nonstandard codes use Biopython.
  Terminal and internal stops remain in both literal protein translation and
  CDS. `exception`/`transl_except` metadata are retained without guessing C/U/O
  or applying a positional recoding. Atypical start codons, absent terminal stops and ambiguous amino
  acids are reported; no implicit sequence repair, initial-M recoding or length
  cutoff occurs. Lowercase genomic sequence is normalized to uppercase in new
  outputs; original files stay unchanged.
- Spliced mRNA is emitted only where exon features provide its full annotated
  structure. Missing exons do not block coding extraction or invent UTR/mRNA
  length. The mRNA length cell is empty when unknown; a complete transcript-FASTA
  path is supplied to the consumer only if all selected transcripts have exons.

## Output bundle and ID contract

| Output | Consumer / meaning |
|---|---|
| `proteomes/SAMPLE.fa` | One representative protein per gene; direct OrthoFinder `-f proteomes/` input |
| `orthofinder_inputs.tsv` | Existing genome inference entry; matched protein/CDS/transcript-map paths, sample/taxon/code and source ID map |
| `wgdi_inputs.tsv` | Existing WGDI entry: sample, identical proteins, six-column coordinates and lens |
| `samples/SAMPLE/proteins.fa`, `cds.fa` | Matched `SAMPLE|g000001` product IDs for orthology and subsequent CDS export |
| `transcript_map.tsv`, `id_map.tsv` | Safe gene/transcript/product IDs, original gene/transcript/CDS/protein IDs, chromosome, strand, coordinates and lengths |
| `chromosome_map.tsv`, `wgdi.gff`, `wgdi.lens` | Original→safe chromosome IDs; 1-based closed **gene** span; regenerated gene order; selected chromosome lengths and representative counts |
| `transcripts.fa`, `selected.gff3` | Available spliced mRNA evidence; normalized selected annotation on original genomic chromosome coordinates |
| `gene_decisions.tsv`, `isoform_decisions.tsv` | Per-gene status/exclusion reason and coding-isoform length/selection decisions |
| `validation.tsv`, `extraction.jsonl` | Code, internal-stop count/positions, terminal state, declared translation exceptions, X/start checks, original multipart CDS IDs and per-segment source-line/phase provenance |
| `plan.json`, `summary.json`, `complete.json` | Input/code/version fingerprints, policies, counts and output hashes |

IDs are generated deterministically within the supplied annotation and explicit
scope; original-ID maps are authoritative. They are not stable biological IDs
across annotation releases. Both downstream consumers use the **same** protein
IDs exactly once; WGDI coordinates do not rename proteins independently. No new
coordinate map is needed to join these generated inputs. Raw `selected.gff3` is
not WGDI's six-column `wgdi.gff`. Lens lengths come from genome sequences,
not maximum gene coordinates or an unconverted FASTA index.

Identical `--resume` verifies sources, scripts, settings and every output hash.
Changed inputs/settings/code require a new output path. Failure preserves a
separate partial directory and reports, and publishes no completed downstream
manifest. This front end does not run OrthoFinder, WGDI or SOI and does not resolve
HOG↔SOG association. Downstream selection/parameter gradients and research-data
acceptance remain separate. See [OrthoFinder](orthofinder-inputs.md) and
[WGDI/SOI](synteny-orthology.md).
