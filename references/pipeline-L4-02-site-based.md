# L4-02 Site-based inference with CASTER and SVDquartets

Infer species trees from evaluated homologous nucleotide matrices without per-window gene-tree reconstruction. See [analysis confirmation](analysis-confirmation.md) and [SNP routing](snp-routing.md). `infer_site_tree.py` provides CASTER-site, CASTER-pair and PAUP* SVDquartets entry points.

## Data handoff

1. Build or export whole-genome alignments through [L3-01](pipeline-L3-01-alignment.md), then evaluate them in [L3-02](pipeline-L3-02-sequence-evaluate.md). Coordinate-aligned reference-mapping windows skip realignment.
2. For qualified, nonoverlapping single-copy windows, run only the [L3-03](pipeline-L3-03-concatenation.md) `matrix` stage. Review `supermatrix.fasta`, `loci.tsv`, `samples.tsv`, `complete.json` and upstream column coordinates. Existing qualified matrices may be reviewed directly. Preserve partition boundaries for block checks. Concatenation model selection and ML inference are unnecessary here.
3. Confirm nucleotide encoding, species/individual assignments, missingness, linkage, ascertainment and resampling units. Convert and validate input for the specific program and version. Raw HAL, MAF and VCF require preprocessing.

## Select an inference method

| Method | Conditions and choices requiring confirmation |
|---|---|
| CASTER-site | Review alignment quality, information, composition differences, saturation, physical blocks and support design. Confirm FASTA, PHYLIP or file-list formats supported by the version |
| CASTER-pair | Supplement CASTER-site when the version's phasing and data-organization requirements are met. Pseudohaplotypes, heterozygote masking and IUPAC encoding do not establish phase |
| SVDquartets (PAUP*) | Evaluate quartets using site-pattern frequencies and assemble a species tree. Confirm individual-to-species groups, quartet sampling and support settings. Distinguish unlinked SNPs from linked multilocus sequences. Concatenation does not remove linkage |

See the [original paper](https://academic.oup.com/bioinformatics/article/30/23/3317/206559) and [authors' software description](https://www.asc.ohio-state.edu/kubatko.2/software/SVDquartets/) for SVDquartets. Do not assume variant-only matrices suit every program.

## Independent comparison

For window trees, separately route qualified windows through [L3-04](pipeline-L3-04-gene-trees.md) → [L3-05](pipeline-L3-05-gene-tree-evaluate.md) → [L4-01 two-step inference](pipeline-L4-01-two-step.md). Tree-count criteria apply only to two-step inference. WASTER fixed-topology branch estimation is documented in [L1-01](pipeline-L1-01-waster.md). Harmonize species coverage and review data filtering before comparison. Topological differences alone cannot identify the source of discordance.

## Execution and confirmation

Confirm biological information, methods, parameters and resources before setting `user_confirmed=true`. Values below illustrate configuration and do not authorize analysis. Input is restricted to complete L3-03 `matrix` output. Process external matrices through that stage first to generate verifiable handoffs.

```bash
/absolute/python infer_site_tree.py --config confirmed.json --output-dir result
# Resume only complete, exactly matching results
/absolute/python infer_site_tree.py --config confirmed.json --output-dir result --resume
```

A scheduler allocation is required by default. Shared storage and node-local scratch follow the existing execution configuration. Runtime schema 2 binds Python and executable absolute paths on the execution host, supporting direct, conda, mamba or micromamba. No hostname, environment prefix or scheduler partition is hard-coded.

Configurations reject unknown fields and require all fields. `receipt_sha256` is the SHA256 of upstream `complete.json`. `sample_species` is a TSV with `sample` and `species` headers, covering all samples and at least four species. Multiple individuals or phased haplotypes may map to one species.

```json
{
  "schema_version": 1,
  "user_confirmed": false,
  "matrix_dir": "matrix",
  "receipt_sha256": "REPLACE_WITH_RECEIPT_SHA256",
  "sample_species": "sample_species.tsv",
  "method": "caster-site",
  "evidence": {
    "invariant_sites": "retained",
    "multiallelic_sites": "retained",
    "multicopy_sites": "excluded",
    "heterozygotes": "Describe heterozygote retention, encoding or masking and its evidence",
    "phase": "haploid",
    "linkage": "Describe physical positions, linkage and resampling units",
    "ascertainment_review": "Describe ascertainment, suitability and evidence files"
  },
  "options": {
    "seed": 2000, "rounds": 4, "subsample": 4, "chunk": 10000,
    "support": 1, "ambiguity": 0, "length": "SULength"
  },
  "runtime_file": "runtime.json",
  "tool_versions": {"caster-site": "1.25.2.6"},
  "version_probes": {"caster-site": {"args": ["-h"], "exit_codes": [0]}},
  "resources": {"cpus": 2, "memory_mb": 4096, "disk_mb": 1024, "timeout_seconds": 3600}
}
```

For invariant and polymorphic sites, separately specify `retained`, `excluded` or `mixed`. A matrix cannot establish which sites were previously removed. Inspect upstream records. `multicopy_sites` must be `excluded`, with evidence documented in the ascertainment review. Choose `haploid`, `phased` or `unphased` for `phase`. Phased input uses one row per haplotype and cannot contain unphased IUPAC genotypes.

| Method | Complete options fields |
|---|---|
| CASTER-site | `seed`、`rounds`、`subsample`、`chunk`、`support`、`ambiguity`、`length` |
| CASTER-pair | `seed`、`rounds`、`subsample`、`chunk`、`support`、`objective`、`pairdist` |
| SVDquartets | `seed`、`quartets`、`nquartets`、`bootstrap`、`nreps`、`ambiguity` |

CASTER `support` is 0/1/2. Value 1 produces native local bootstrap. `chunk` controls local parameter estimation and does not denote user-defined block bootstrap. site `ambiguity=0` treats ambiguity codes as missing, while 1 treats them as unphased diploid genotypes. Explicitly choose branch-length units `SULength` or `CULength`.

pair accepts only user-confirmed haploid or phased inputs. `objective` is 1/2/3 and `pairdist` is a nonnegative integer. Source-code distance pairing also depends on objective and sample count. Nonzero pairdist alone does not establish that distance pairing is active. Output one FASTA per locus and use the native file-list entry to avoid artificial site pairs across concatenated locus boundaries.

SVDquartets example options follow. With `quartets=all`, set `nquartets=null`. For random sampling, explicitly specify a positive integer and prohibit automatic conversion to all. `bootstrap=standard` resamples columns. `multilocus` first resamples loci defined in loci.tsv and then sites. `ambiguity` accepts `missing` or `distribute`. Threads come from resource configuration.

```json
{"seed": 2000, "quartets": "all", "nquartets": null,
 "bootstrap": "multilocus", "nreps": 100, "ambiguity": "missing"}
```

Bind PAUP as tool key `paup`. Version probing may use `-n /absolute/version.nex`, containing `#NEXUS` and `begin paup; quit; end;`. Set the version to the build number from the actual log, such as `168`. Divergence dating and qAge are not run automatically.

## Outputs and acceptance boundaries

Outputs include restored species labels in `species_tree.nwk`, alias map `ids.tsv`, native inputs/trees, commands, versions, logs, `summary.json` and integrity receipt `complete.json`. SVDquartets also outputs native replicate trees and `bootstrap_consensus.nwk`. Retain the point-estimate tree and bootstrap consensus separately. Their supports cannot be interchanged.

All upstream outputs must match their receipts. Validate equal-length nucleotides, sample coverage, at least four species, complete locus partitioning, nonoverlapping physical windows and output-tree species sets. Preserve temporary directories and failure.json on failure without a success receipt. This implementation reads the matrix into memory. Assess memory needs for very large WGA inputs first.

Development acceptance uses synthetic matrices and does not establish real-data performance. Shared PAUP* installation provenance and version are documented in the [environment reference](environment.md).
