# L2-03: BUSCO — Completeness Assessment and Single-Copy Ortholog Extraction

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Layer**: Layer 2 — assessment and marker extraction from prepared sequences
**Input**: Assembled genomes, transcriptomes, or protein FASTA. Raw FASTQ is not a BUSCO genome-mode input.
**Output**: Checked completeness reports, single-copy marker FASTA, source/missingness maps and l3_inputs.tsv → [L3-01-alignment](pipeline-L3-01-alignment.md)

This module separates protein-set quality assessment from BUSCO marker extraction for trees. Marker routes run per sample or read existing results, then group by BUSCO ID. They perform no alignment/tree inference or automatic sample removal. The user must specify a local lineage and version. One cohort uses one marker inventory, without automatic reference selection, replacement, expansion or merging.

## Unified marker-extraction entry

`busco_markers.py` reads a headered manifest. `busco.sh`, `rna_busco.sh` and `markers_slurm.sh` call the same driver. Explicitly list every expected sample. Directory scans cannot define the cohort.

```tsv
sample\tinput_fasta\tmode
S1\t/data/assemblies/S1.fa\tgenome
S2\t/data/transcripts/S2.fa\ttranscriptome
```

In the example `\t` denotes a tab. Required columns are sample,input_fasta,mode. Command --mode may provide a shared mode. Mixed inputs specify genome/transcriptome/proteins per row. Conflicting row/command modes fail. proteins mode also accepts the L2-01 sample,protein_fasta manifest.

Optional columns are taxon (default sample), cds_fasta, protein_fasta and screen_policy. Relative paths resolve against the manifest. Sample labels must be unique. Reusing identical input as multiple samples is prohibited. Inputs are uncompressed FASTA. Preserve originals and create normalized-line-ending copies inside the job. Stream assembly records without loading all chromosomes into memory.

```bash
python "$ASTER_SKILL_ROOT/pipeline-templates/L2-03-busco/busco_markers.py" \
  --manifest /data/jobs/busco_inputs.tsv \
  --lineage /data/db/selected_lineage_odbXX \
  --busco /env/bin/busco --expected-version 6.1.0 \
  --output-dir /work/run/outputs --threads 16 --sequence-type nucleotide
```

Example versions must match verified installations and do not establish compatibility with every version. The lineage directory needs dataset.cfg and a verifiable complete BUSCO ID inventory from hmms/*.hmm or scores_cutoff. Fingerprint full references, tools, code, inputs and parameters. Execution is offline with no auto-lineage.

Execution requires a scheduler allocation and CPU-budget checks, running one sample at a time. --timeout limits each native call. --allow-local is for explicit small tests. Optional --predictor default|metaeuk|augustus restricts explicit metaeuk/augustus to genome mode. --busco-config selects backend configuration. Repeated --resource-file options fingerprint additional resources. Site environment/allocation control external tools and memory. This entry does not install dependencies.

## Single-copy marker validation and sequence type

Each sample must pass all checks.

1. Reconcile short-summary/full-table counts, with C=S+D and C+F+M=total.
2. Match run_lineage and the full-table BUSCO ID inventory to the specified lineage. Mixed lineages and ambiguous multiple-full_table directories are rejected.
3. Match Complete single-copy rows to protein files in single_copy_busco_sequences. Each file must contain one nonempty valid record. Preserve internal/terminal `*` without excluding markers. Unknown, duplicate, multirecord or missing products fail.
4. Duplicated/Fragmented/Missing markers are logged per sample/locus and excluded from single-copy export. A sample with zero Complete single-copy markers stops execution for an explicit cohort decision, without reducing the occupancy denominator silently.

Default --sequence-type nucleotide requires verifiable CDS for every exported single-copy marker.
When native .fna exists, validate translation against protein. For .faa-only results, provide same-ID source protein_fasta/cds_fasta for mapping and validate identity, frame and translation. Default --genetic-code 1 applies to CDS validation and does not configure the BUSCO backend's genetic code. Missing CDS or translation discrepancies stop execution. Nucleotide sequences cannot be fabricated by protein back-translation.

--sequence-type protein explicitly exports proteins. User-selected auto chooses nucleotide only when every recovered marker has CDS, otherwise choosing protein consistently and recording the actual type. It does not select lineage.

Some Miniprot backends produce .faa only. Protein output records a 100-aa L3 minimum and blocked_requires_CDS in l3_inputs.tsv. The current L3-04 nucleotide entry cannot consume it directly. Nucleotide output records 300 nt and can enter nucleotide alignment/gene-tree interfaces. Supplying matched CDS performs marker mapping, without adding an OrthoFinder adapter or codon-aware alignment implementation.

## Collect existing results using a unified contract

`merge_busco_orthologs.py` reads an explicit manifest, replacing --busco-root scanning. Require sample,busco_dir, with optional taxon,protein_fasta,cds_fasta,screen_policy.

```tsv
sample\tbusco_dir
S1\t/data/old/S1_busco
S2\t/data/assessment/samples/S2/busco
```

busco_dir may identify a result root containing one full_table.tsv and native summary/sequences, or its run_lineage directory. Identical checks apply to old/new results. FASTA alone cannot establish complete BUSCO results.

```bash
python "$ASTER_SKILL_ROOT/pipeline-templates/L2-03-busco/merge_busco_orthologs.py" \
  --manifest /data/jobs/busco_results.tsv --lineage /data/db/selected_lineage_odbXX \
  --output /work/collection --sequence-type nucleotide
```

The new protein-assessment entry publishes busco_results.tsv for this collector, optionally with existing cds_fasta. Native results remain in place. Success publishes statistics and complete handoffs. Damaged inputs/results stop execution.

## Outputs, resume and L3 handoff

```text
run/
  run.json, versions.json              Execution fingerprints and version evidence
  samples/<sample>/busco/              New native results with retained logs
  dataset/
    per_locus/<BUSCO_ID>.fasta         Every record ID is the sample name
    sequence_map.tsv, sample_map.tsv   Original IDs, FASTA sources and sample mappings
    occupancy.tsv, loci.tsv            Expected-cohort status, observed occupancy and type
    assessment.tsv, busco_results.tsv  Assessment and native-result manifests
    l3_inputs.tsv                     FASTA/map paths, expected sample count, type and CDS requirement
  assessment.tsv, busco_results.tsv, l3_inputs.tsv
  complete.json                       Complete-cohort success receipt
```

The standalone collector publishes the same dataset/public manifests using native files in their original directories. L3 uses actual sequence_type and preserves sample IDs. TOTAL_TAXA uses expected_taxa, excluding per-locus record count as a substitute. Per-sample single-copy BUSCO candidates and high BUSCO scores do not establish cross-sample orthology or absence of contamination.

--resume reuses only stages with identical input, code, lineage, versions/parameters and product SHA values. Preserve failed partials and retry in new directories. Completed damaged stages stop without overwrite. Changed inputs/parameters require new output. Archive prior successful manifests before revalidation. Nonzero exit, timeout, signals or any sample failure prevents complete L3 publication and terminates native process groups. Inspect lock ownership first.

For shared-storage/node-disk architectures, use [generic staging](node-local-jobs.md). Declare inputs, full lineage, configuration and manifests, run on local work storage and transfer back. Declare path-bearing l3_inputs.tsv, dataset/sequence_map.tsv and dataset/busco_results.tsv as exports. Explicitly exported cross-manifest references resolve to persistent counterparts. Downstream uses exports only from complete successful jobs. Original checkpoints retain workspace paths and do not guarantee recovery in a new workspace.

Shell fields are PYTHON_BIN, MANIFEST_FILE, LINEAGE_DIR, BUSCO_BIN, BUSCO_VERSION, OUTPUT_DIR, SEQUENCE_TYPE, GENETIC_CODE, PREDICTOR, BUSCO_CONFIG (optional), THREADS, TIMEOUT, CONDA_ENV and RESUME. busco.sh/markers_slurm.sh also accept BUSCO_MODE (genome/transcriptome/proteins/manifest). rna_busco.sh fixes transcriptome. Slurm wrappers additionally require PARTITION,MEMORY,TIME,LOG_DIR. Create logs outside output before submission. Render new jobs with render_template.py. Migrate legacy INPUT_DIR,TRINITY_DIR,BUSCO_LINEAGE and directory-scan interfaces.

New code has synthetic-result/tool-substitute tests. Native backend/version and research-sample end-to-end acceptance remain pending. Historical genome tests do not validate this refactor.

## RNA protein assessment handoff

BUSCO assessment belongs to this module. L1-02 prepares QC'd RNA reads;
[L2-01-assembly](pipeline-L2-01-assembly.md) prepares transcripts, nonredundant CDS/proteins
and screening evidence. `assess_proteins.py` reads L2-01's `protein_inputs.tsv`, requiring headered TSV
columns `sample` and `protein_fasta`. Relative protein paths resolve against the
manifest; optional `screen_policy` is retained in the assessment report.

For the selected RNA workflow, assessment is followed by
[L2-05-orthofinder](pipeline-L2-05-orthofinder.md). Pass the selected L2-01 protein sets
and their BUSCO reports together; do not substitute BUSCO-only marker proteins
for the proteomes. BUSCO does not automatically filter samples or rewrite the
protein manifest. The RNA OrthoFinder adapter is planned, not implemented.

Inside a SLURM allocation, use Python 3.10+ with Biopython and a verified BUSCO environment:

```bash
/path/env/bin/python pipeline-templates/L2-03-busco/assess_proteins.py \
  --manifest /work/run01/rna_assembly/protein_inputs.tsv \
  --lineage /path/busco_downloads/lineages/appropriate_lineage \
  --busco /path/env/bin/busco --output-dir /work/run01/busco_assessment --threads 16
```

This entry runs `-m proteins --offline`, requiring an existing local lineage
directory with `dataset.cfg`. It preserves source proteins, normalizes a per-run
copy, records commands/tool and database signatures, and validates C=S+D and
C+F+M=total against the complete marker table using `validate_busco.py`.
Per-sample native outputs and `assessment.json` are under `samples/SAMPLE/`;
cohort `assessment.tsv`, `busco_results.tsv` and `complete.json` appear only after every sample succeeds.
Use the same command with `--resume` to revalidate SHA-256 checkpoints; changed
inputs/software/parameters require a new output directory.

Render `assess_proteins_slurm.sh` for batch submission. Give explicit Python,
environment-bin, driver, executable, manifest and lineage paths; create scheduler
LOG_DIR outside OUTPUT_DIR first. `--timeout` limits each sample's BUSCO call.
`--allow-local` is an explicit lightweight-test option, not a login-node workflow.
Screening and completeness are separate evidence: `report-only` assembly inputs can
still contain flagged proteins. A high BUSCO score is not proof of contamination
absence or of a completed common-ortholog/species-tree analysis.

## Full Lineage Reference

Choose the most specific appropriate lineage for the sampled taxon and record its
database release. The table below is a historical `_odb10` reference, not an
exhaustive list of currently available releases. Check the dataset installed for
the analysis against the [official lineage list](https://busco.ezlab.org/list_of_lineages.html).

### 🌿 Viridiplantae (Plants)
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `viridiplantae_odb10` | 425 | `liliopsida_odb10` | 3,236 |
| `chlorophyta_odb10` | 1,519 | `poales_odb10` | 4,896 |
| `embryophyta_odb10` | 1,614 | `brassicales_odb10` | 4,596 |
| `eudicots_odb10` | 2,326 | `solanales_odb10` | 5,950 |
| | | `fabales_odb10` | 5,366 |

### 🐾 Metazoa (Animals)
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `metazoa_odb10` | 954 | `primates_odb10` | 13,780 |
| `mollusca_odb10` | 5,295 | `laurasiatheria_odb10` | 12,234 |
| `nematoda_odb10` | 3,131 | `cetartiodactyla_odb10` | 13,335 |
| | | `carnivora_odb10` | 14,502 |
| **Vertebrata** | | `sauropsida_odb10` | 7,480 |
| `vertebrata_odb10` | 3,354 | `cyprinodontiformes_odb10` | 15,213 |
| `tetrapoda_odb10` | 5,310 | | |
| `actinopterygii_odb10` | 3,640 | **Arthropoda** | |
| `aves_odb10` | 8,338 | `arthropoda_odb10` | 1,013 |
| `passeriformes_odb10` | 10,844 | `insecta_odb10` | 1,367 |
| `mammalia_odb10` | 9,226 | `endopterygota_odb10` | 2,124 |
| `eutheria_odb10` | 11,366 | `hymenoptera_odb10` | 5,991 |
| `euarchontoglires_odb10` | 12,692 | `diptera_odb10` | 3,285 |
| `glires_odb10` | 13,798 | `lepidoptera_odb10` | 5,286 |
| | | `hemiptera_odb10` | 2,510 |
| | | `arachnida_odb10` | 2,934 |

### 🍄 Fungi
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `fungi_odb10` | 758 | `agaricomycetes_odb10` | 2,898 |
| `ascomycota_odb10` | 1,706 | `tremellomycetes_odb10` | 4,284 |
| `basidiomycota_odb10` | 1,764 | `agaricales_odb10` | 3,870 |
| `mucoromycota_odb10` | 1,614 | `boletales_odb10` | 4,878 |
| `saccharomycetes_odb10` | 2,137 | `polyporales_odb10` | 4,464 |
| `sordariomycetes_odb10` | 3,817 | `mucorales_odb10` | 2,449 |
| `leotiomycetes_odb10` | 3,234 | `eurotiales_odb10` | 4,191 |
| `eurotiomycetes_odb10` | 3,546 | `onygenales_odb10` | 4,862 |
| `dothideomycetes_odb10` | 3,786 | `chaetothyriales_odb10` | 6,265 |
| `pleosporales_odb10` | 6,641 | `hypocreales_odb10` | 4,494 |
| `capnodiales_odb10` | 3,578 | `glomerellales_odb10` | 6,841 |
| `helotiales_odb10` | 5,177 | | |

### 🦠 Other Eukaryotes
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `eukaryota_odb10` | 255 | `coccidia_odb10` | 502 |
| `alveolata_odb10` | 171 | `plasmodium_odb10` | 3,642 |
| `apicomplexa_odb10` | 446 | `euglenozoa_odb10` | 130 |
| `aconoidasida_odb10` | 1,135 | `stramenopiles_odb10` | 100 |
| | | `microsporidia_odb10` | 600 |

### 🧫 Archaea
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `archaea_odb10` | 194 | `natrialbales_odb10` | 1,368 |
| `euryarchaeota_odb10` | 234 | `methanobacteria_odb10` | 782 |
| `thaumarchaeota_odb10` | 722 | `methanococcales_odb10` | 958 |
| `halobacteria_odb10` | 853 | `methanomicrobia_odb10` | 588 |
| `halobacteriales_odb10` | 904 | `methanomicrobiales_odb10` | 882 |
| `haloferacales_odb10` | 1,039 | `thermoplasmata_odb10` | 340 |
| `thermoprotei_odb10` | 296 | `desulfurococcales_odb10` | 491 |
| `thermoproteales_odb10` | 404 | `sulfolobales_odb10` | 1,244 |

### 🧬 Bacteria
| Lineage | Genes | Lineage | Genes |
|------|:---:|------|:---:|
| `bacteria_odb10` | 124 | `alteromonadales_odb10` | 820 |
| **Proteobacteria** | | `cellvibrionales_odb10` | 913 |
| `proteobacteria_odb10` | 219 | `thiotrichales_odb10` | 491 |
| `alphaproteobacteria_odb10` | 432 | `chromatiales_odb10` | 652 |
| `betaproteobacteria_odb10` | 569 | `desulfobacterales_odb10` | 599 |
| `gammaproteobacteria_odb10` | 366 | `desulfovibrionales_odb10` | 777 |
| `deltaproteobacteria_odb10` | 259 | `desulfuromonadales_odb10` | 870 |
| `epsilonproteobacteria_odb10` | 591 | `campylobacterales_odb10` | 628 |
| `delta-epsilon-subdivisions_odb10` | 243 | **Firmicutes** | |
| `rhizobiales_odb10` | 639 | `firmicutes_odb10` | 218 |
| `rhizobium-agrobacterium_group_odb10` | 1,937 | `bacilli_odb10` | 302 |
| `rhodobacterales_odb10` | 833 | `bacillales_odb10` | 450 |
| `rhodospirillales_odb10` | 617 | `lactobacillales_odb10` | 402 |
| `rickettsiales_odb10` | 364 | `clostridia_odb10` | 247 |
| `sphingomonadales_odb10` | 1,018 | `clostridiales_odb10` | 264 |
| `burkholderiales_odb10` | 688 | `thermoanaerobacterales_odb10` | 476 |
| `neisseriales_odb10` | 804 | `tissierellia_odb10` | 379 |
| `nitrosomonadales_odb10` | 738 | `tissierellales_odb10` | 433 |
| `enterobacterales_odb10` | 440 | `selenomonadales_odb10` | 796 |
| `oceanospirillales_odb10` | 619 | `mollicutes_odb10` | 151 |
| `pseudomonadales_odb10` | 782 | `mycoplasmatales_odb10` | 174 |
| `xanthomonadales_odb10` | 1,152 | `entomoplasmatales_odb10` | 332 |
| `legionellales_odb10` | 772 | **Actinobacteria** | |
| `pasteurellales_odb10` | 1,100 | `actinobacteria_phylum_odb10` | 356 |
| `vibrionales_odb10` | 1,445 | `actinobacteria_class_odb10` | 292 |
| `corynebacteriales_odb10` | 743 | `micrococcales_odb10` | 537 |
| `propionibacteriales_odb10` | 649 | `streptomycetales_odb10` | 1,579 |
| `streptosporangiales_odb10` | 1,162 | `coriobacteriia_odb10` | 422 |
| `coriobacteriales_odb10` | 548 | **Bacteroidetes** | |
| `bacteroidetes_odb10` | 402 | `bacteroidetes-chlorobi_group_odb10` | 377 |
| `bacteroidia_odb10` | 538 | `bacteroidales_odb10` | 541 |
| `cytophagia_odb10` | 768 | `cytophagales_odb10` | 768 |
| `flavobacteriia_odb10` | 727 | `flavobacteriales_odb10` | 733 |
| `sphingobacteriia_odb10` | 1,068 | **Cyanobacteria** | |
| `cyanobacteria_odb10` | 773 | `chroococcales_odb10` | 1,493 |
| `nostocales_odb10` | 1,899 | `oscillatoriales_odb10` | 1,493 |
| `synechococcales_odb10` | 788 | **Spirochaetes** | |
| `spirochaetes_odb10` | 239 | `spirochaetia_odb10` | 239 |
| `spirochaetales_odb10` | 345 | **Other bacteria** | |
| `acidobacteria_odb10` | 601 | `aquificae_odb10` | 549 |
| `chlamydiae_odb10` | 533 | `chlorobi_odb10` | 1,160 |
| `chloroflexi_odb10` | 271 | `fusobacteria_odb10` | 510 |
| `fusobacteriales_odb10` | 510 | `planctomycetes_odb10` | 571 |
| `synergistetes_odb10` | 655 | `tenericutes_odb10` | 150 |
| `thermotogae_odb10` | 713 | `verrucomicrobia_odb10` | 471 |

## Historical standalone command examples

### From assembled genomes (recommended)

```bash
# Install BUSCO
conda install -c bioconda busco

# Download lineage dataset (once)
busco --download eukaryota_odb10

# Run BUSCO
busco -i assembly.fasta -l hymenoptera_odb10 -o busco_out -m genome -c 20

# Extract complete single-copy genes for downstream analysis
ls busco_out/run_hymenoptera_odb10/busco_sequences/single_copy_busco_sequences/
```

### From reads (CAPTUS / GeneMiner2 mode)

Assemble or extract sequences first. CAPTUS and GeneMiner2 can run BUSCO-related checks during gene extraction; do not pass paired FASTQ directly to `busco -m genome`. See [L2-02-target-capture-assembly](pipeline-L2-02-target-capture-assembly.md).

### From RNA-seq assemblies

```bash
busco -i transcriptome.fasta -l insecta_odb10 -o busco_out -m transcriptome -c 20
```

These standalone native commands do not implement this module's cohort validation,
source mapping, checkpoints or L3 handoff. Use the unified entries above for a
reviewed marker workflow. Pin the locally installed database release rather than
treating the historical lineage table as an automatic choice.
