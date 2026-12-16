# L5 analysis contract

Read [confirmation](analysis-confirmation.md), [eligible reference trees](downstream.md#discordance-species-tree-sources) and [software bindings](environment.md#l5-environment) first. Use one confirmed method per execution. Check the research question, biological units, mapping, input preparation, versions, tool defaults, hypotheses, resources and output location with the user. Ask in the user's language. Example values are for testing.

## Execution

Use Python 3.10 or newer with Biopython and NumPy. The interpreter must match the one in the runtime. Select the matching task ID in the setup wizard, for example `L5-01:iqtree-concordance`. Use the driver under the installed skill root.

```bash
driver="$ASTER_SKILL_ROOT/pipeline-templates/L5-01-discordance/discordance.py"
"$PYTHON_BIN" "$driver" --config plan.json --output-dir gcf --validate-only
"$PYTHON_BIN" "$driver" --config plan.json --output-dir gcf
```

The second entry is `pipeline-templates/L5-02-discordance-attribution/attribution.py`. Use a single allocated compute node and the [staging contract](node-local-jobs.md). Reserve `--allow-local` for explicit local tests. Validation reads and checks files without invoking analysis tools. Paths are relative to the JSON file. Resolve tool versions before analysis and retain the runtime and wrapper manifests. Tool-specific native settings not listed below follow the reviewed version's defaults. The runtime binds absolute executables. Use a fresh directory or `--resume` for a matching successful stage. Failed attempts remain in hidden partial directories with logs. Re-run a failed stage to a fresh destination. There is no mid-chain restart.

```json
{
  "schema_version": 1,
  "user_confirmed": false,
  "question": "Which internal edges show gene tree conflict?",
  "review": "Replace with the confirmed data, versions, assumptions and resource decisions",
  "reference": {
    "method": "astral4", "tree": "reviewed.nwk",
    "origin": "Replace with evidence for topology provenance",
    "receipt_sha256": null, "outgroup": "O"
  },
  "runtime_file": "runtime.json",
  "resources": {"cpus": 1, "memory_mb": 4096, "disk_mb": 1024, "timeout_seconds": 3600},
  "method": "iqtree-concordance",
  "options": {"genes": {"trees": "genes.nwk", "loci": "loci.tsv", "single_copy_review": "Reviewed external gene trees"}}
}
```

Set `user_confirmed` to true only after confirmation. For L4 set `tree` to the published final tree and supply the SHA-256 of its adjacent `complete.json`. For a reviewed external or re-rooted tree document the original method, parent fingerprint and transformation in `origin`, place it outside the release and use a null receipt. The supported source IDs are `astral4`, `astral4_int128`, `wastral`, `wastral_fixed_precise`, `wastral_nni_precise`, `astral-pro3`, `caster-site`, `caster-pair`, `svdquartets` and `waster`. External provenance requires manual verification. An ASTRAL-Pro reference still requires compatible single-copy evidence for the methods below. Do not silently collapse gene copies. Use a null outgroup only when the method allows it.

For a reviewed L3-05 release use `"genes":{"release":"released","receipt_sha256":"<complete.json SHA-256>"}`. For external data supply one complete Newick tree per line and an ordered TSV with unique `locus` IDs. Use stable tip IDs starting with a letter or digit and containing only letters, digits, underscores, dots or hyphens. Each tree must have at least four taxa. The union must match the reference. Do not mix unreviewed L3-04 outputs into a released set.

For native WASTER output, set `reference.method` to `waster`, `reference.tree` to `branch_lengths/branch_lengths.nw` and `reference.receipt_sha256` to the SHA-256 of the WASTER run's top-level `complete.json`. Select the confirmed single outgroup and `final/all.snp.fa` from that same release. The driver checks the final matrix and topology against both stage checkpoints, verifies the branch-length tree and roots an analysis copy. Keep upstream files intact. If the native labels represent samples rather than species, review the species-level topology and mapping separately.

Each stage writes `plan.json`, native command records and logs, `summary.json` and a hashed `complete.json`. Review results before downstream use. Never edit files inside a completed stage. Large alignments and tree sets are loaded in memory. Estimate memory, scratch space and runtime first.

## L5-01 methods

Each row specifies the exact keys inside `options`. Use the method name after the module prefix as the JSON `method`.

| Method | Options | Primary output |
|---|---|---|
| `iqtree-concordance` | `genes` | `concordance.tsv` with gCF, gDF and decisive counts |
| `iqtree-scf` | `alignment` (DNA FASTA), `site_review`, `quartets` per edge, `seed` | `concordance.tsv` with sCF, sDF and site counts |
| `phyparts` | `genes`, `rooting_review`. Root all trees on the confirmed outgroup | `conflict.hist`, `conflict.node.key`, `conflict.concon.tre` |
| `phytop` | Empty object. Supply ASTRAL q1/q2/q3 annotations in the reference | `reference.nwk.info.tsv` and PDF, descriptive only |
| `densitree` | `genes` with all taxa present | `trees/genes.nwk` and `bash open.sh` on a display host with the same wrapper path |
| `quartetsampling` | `alignment`, `site_review`, `reps`, `model` for RAxML-NG | `qs/qs.node.scores.csv`, labelled trees and native counts |
| `twisst` | `genes`, `coordinates`, `groups` mapping at least four group names to disjoint tip lists covering all taxa | Complete topology weighting, raw `weights.tsv` and normalized `loci.tsv` |
| `phlag` | `genes`, `coordinates`, `edges` (internal label list), `iterations`, `increment`, `replicates` | `phlag.txt` and per-locus states and probabilities. Inspect native focal-edge expansion. Run each chromosome separately |
| `caster` | `alignment`, `site_review`, `loci`, `seed`, `chunk` | Per-window fixed-topology `scores.tsv` and annotated trees |
| `dstar` | Shared quartet screen below | `quartets.tsv` |

Twisst and PHLAG require complete, ordered tree sets. Coordinates are TSV columns `locus, reference_sequence, start0, end0` with zero-based half-open intervals. Matrix partitions also require one-based inclusive `start1, end1` tiling the alignment, as in L3-03 `loci.tsv`. Overlapping descriptive windows are dependent observations. CASTER, sCF and Quartet Sampling require one sequence per reference tip. A positional flag or visual pattern alone does not establish a mechanism.

## Shared Dstar screen

Use `dstar` under L5-01 for global summaries or L5-02 for hypothesis screening. WASTER goes directly to L5-02 with its matching SNP FASTA. Use a rooted binary reference and identify one outgroup. The quartet TSV header is `id P1 P2 P3 Po` with tabs. P1 and P2 must resolve together relative to P3, with Po as outgroup. For multiple samples per species use a TSV mapping with `sample` and `species`. For identical labels use null.

```json
{
  "alignment":"matrix.fa", "mapping":null, "quartets":"quartets.tsv",
  "site_review":"Document site retention, missingness, ploidy, phase and linkage",
  "ascertainment":"verified_all_sites",
  "uncertainty":null
}
```

For WASTER choose `verified_variant_only` or `verified_all_sites` after checking the particular build and ascertainment. With null uncertainty only global corrected counts and D* are reported. For an approved resampling design replace null with an object like the following.

```json
{"unit":"physical","blocks":"blocks.tsv","replicates":10000,"seed":42,
 "tail":"two-sided","correction":"BH","rationale":"Document independent units and scale"}
```

Units are `physical`, `locus` or separately justified `exchangeable`. All require non-overlapping TSV intervals `locus, start1, end1` tiling the matrix. Physical units additionally require the coordinate columns and must not overlap in the genome. WASTER only permits explicitly justified exchangeable units. Never infer independence or physical positions from SNP order. Use null if no valid design is available. The current bootstrap supports one sequence per species. It rejects disagreement between complete ACGT sites and native quartet counts.

Global D* is computed over the whole alignment. For uncertainty the driver recomputes corrected counts in each unit and resamples whole units with replacement, pairing draws across tests. The target is the sum of corrected ABBA minus BABA divided by the total valid sites. Its Z-score uses the bootstrap sample standard deviation. This can differ from a statistic calculated from global counts. Centered left, right or two-sided tails use plus-one probabilities. Choose `left`, `right` or `two-sided` and BH or BY correction over the confirmed set of rows. Keep the raw tables, unit counts and Kish information balance. Check effective sample size and replicate stability before interpretation. One native process is started per quartet and per block.

## L5-02 methods

| Method | Options and handoff |
|---|---|
| `dstar` | Same options as the shared screen. Save the release for candidate review. |
| `dstar-branch` | Use the shared alignment, mapping, site_review and ascertainment fields plus `focal` as `"all"` or `["src","tgt"]`. Omit quartets and uncertainty. Inspect `branches.tsv` and `selected.tsv` for D* and counts. |
| `mscquartets` | `genes`, `seed`, `bootstraps`, `min_decisive`, `correction` (BH or BY). [T3](https://search.r-project.org/CRAN/refmans/MSCquartets/html/quartetTreeTest.html) tests compatibility with an MSC tree across possible quartet resolutions. All counts are saved separately. Inspect `msc.tsv` and `cf.csv`. Check missing taxa and the combinatorial cost before running. |
| `snaq` | `cf` (MSCquartets output or external CSV), `msc_receipt_sha256` (required for the released table, null for external), `hmax`, `runs`, `seed`, `nfail`. Require at least five taxa. CSV header is `t1,t2,t3,t4,CF12_34,CF13_24,CF14_23,ngenes`. Review `best.nwk` and replicate logs across independently confirmed hmax settings. |
| `quibl` | `genes`, `length_review`, `steps`, `likelihood_threshold`, `gradient`. Require complete trees with comparable branch lengths and a reference outgroup. Inspect `triplets.tsv` and both BIC columns. Undefined contrasts are NA. |
| `gene-error` | `genes` as an L3-05 release, `assessment` as the matching assessment directory, `receipt_sha256` of the assessment, and `weak_below` in native support units. Inspect `sensitivity.tsv` for occupancy, resolution, mean support and incompatible splits on the shared tips. This flags sensitivity without contracting branches, deleting loci or proving error. |
| `dstar-bpp` | One user-reviewed candidate and comparison per execution, below. |

## Dstar_BPP model comparison

Use a reviewed Dstar result with identical topology file, provenance method and outgroup. Explicitly approve the candidate, competing models, priors, chain lengths, independent seeds, quadrature and separate BPP data. Do not pass WASTER SNPs as multilocus BPP data. Use an independent-locus DNA file in sequential BPP format, one sequence per line with `name^sample` labels, and a headered sample/species TSV. The initial adapter targets fixed species assignments and a fixed labelled binary topology. It omits lengths when constructing the MSci definition. Internal labels referenced by events must be present in the original screened tree.

```json
{
 "screen":"screen", "receipt_sha256":"<screen complete.json SHA-256>",
 "candidate":"q1", "decision":"Record candidate evidence and approved competing events",
 "loci":"unlinked.phy", "imap":"samples.tsv",
 "models":{"null":[],"alternative":["hybridization U C, T B as S H tau=yes,yes phi=0.10"]},
 "parameters":{"theta":[2,100],"tau":[2,20],"phi":[1,1],"cleandata":false,
               "burnin":1000,"sampfreq":2,"nsample":10000,"points":8,"seeds":[11,19]}
}
```

The example assumes `(((A,B)T,C)U,O)R;`. Define event lists using BPP hybridization or bidirection directives. Review inflow, outflow and applicable ghost hypotheses independently. Theta and tau use gamma shape/rate pairs and phi uses a beta pair. The driver uses [BPP thermodynamic integration](https://bpp.github.io/bpp-manual/bpp-4-manual/) with 4, 8, 16, 32, 64 or 128 points and at least two seeds. It checks each beta, expected log likelihood and chain length before writing `power.tsv`, `chains.tsv` and `comparisons.tsv`. The log marginal likelihood is half the weighted sum over BPP's grid. The reported log BF subtracts the null model's mean log marginal likelihood. Preserve native traces. Replicate ranges do not establish convergence. Check ESS, mixing, sensitivity and model adequacy before selecting any event. Review each updated network, exclude explained candidates manually and submit a new plan for each further comparison. No automated causal labels or automatic event selection are applied.
