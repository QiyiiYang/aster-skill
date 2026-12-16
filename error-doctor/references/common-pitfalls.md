# Common Pitfalls & FAQ

## Taxon biology and model assumptions

The multispecies coalescent (MSC) has model-specific assumptions, including the following in its basic form.
1. Neutral evolution at the modeled loci.
2. Random mating within populations.
3. No recombination within a locus and independence among modeled loci.
4. Bifurcating species divergence.
5. Constant population size within an interspeciation interval in the simplest formulation.

Assess reproductive biology, segregation, recombination and reticulation against the actual model. Important departures include the following.

- **Bacteria and viruses** require a separate assessment of clonality, recombination and horizontal transfer. This skill does not route them through its routine ASTER species-tree workflow.
- **Allopolyploid plants** combine parental histories. Resolve haplotype/subgenome representation and evaluate a network interpretation where appropriate.
- **Fungal horizontal transfer or parasexual reproduction** can violate the chosen mating and branching assumptions.

## Crown age and temporal scale

Time scale informs model and saturation checks. ILS severity depends on divergence intervals relative to population coalescent times. Rapid radiation can create substantial ILS even at recent ages. The table is historical planning guidance whose suggestions require dataset-specific confirmation.

| Crown age | Historical ILS description | WGA recommendation | Gene-tree recommendation | WASTER |
|---------|---------|---------|-----------|--------|
| <10 Mya | Often described as lower, with radiation exceptions | CASTER-site | ASTRAL-IV | Candidate subject to input checks |
| 10–100 Mya | Potentially substantial | CASTER-site with an eligible pair comparison when divergence is not clearly much less than 100 Mya | Eligible wASTRAL and CASTLES-II | Candidate subject to input checks |
| 100–200 Mya | Potentially substantial | CASTER-site plus pair when phase and other prerequisites hold | Evaluate eligible wASTRAL. A separate protein-tree protocol is currently outside the implemented nucleotide route | Requires independent suitability assessment |
| >200 Mya | Requires explicit investigation | Eligible site/pair comparisons plus saturation, composition and alignment checks | Compare supported frameworks. Do not silently substitute protein trees into the implemented CDS route | Requires independent suitability assessment |

Rapid radiations can have severe ILS at young crown ages. Absolute age alone cannot establish severity or exclude a tool.

The shared CASTER guidance starts with site for LCA much less than 100 Mya, retains site at deeper scales and adds pair only when phased and other input requirements hold.

| Unknown | Assess from evidence | Compare eligible methods | Compare eligible methods | Assess prerequisites |

## Data-type mismatches

| Problem | Required handling | Reason |
|----------|-----------|------|
| Sparse or biallelic-only GWAS/VCF treated as ordinary CASTER input | Establish invariant, multistate, multicopy and heterozygote handling. Confirm an eligible matrix or coordinate-based window route | Sparse sites and ascertainment affect model and resampling suitability. No automatic SNP method applies |
| Using CASTER as a single-gene ML engine | Use supported IQ-TREE or RAxML-NG routes | CASTER estimates species relationships from site evidence |
| Few gene/family trees without reporting information limitations | Report retained counts, coverage and information, then confirm dataset-specific criteria | No universal 50-tree or 100-tree warning threshold is enforced |
| Applying an automatic fewer-than-50-tree ASTRAL ban | Evaluate confirmed study-specific suitability and pause if inadequate | The approved policy has no universal fixed tree-count minimum |
| wASTRAL without required weights | Use eligible ASTRAL-IV or estimate the required support/length evidence first | The selected weighting mode determines input requirements |
| Restricting a within-family study to capture alone | Present eligible WGS/WASTER and capture/gene-tree routes | They offer complementary sampling and assumptions. SNP quantity alone does not establish accuracy |

## Performance considerations

| Scenario | Initial expectation | Recorded caution |
|------|------|------|
| 100-species gene trees used for a 9,000-species supertree | Expected feasible | Historically reported as impractical |
| 9,000-species gene trees used for a 9,000-species species tree | Expected slow | Historically reasonable, with gene-tree inference a major cost |
| 100-species gene trees used for a 1,000-species supertree | Expected fast | Species count can still dominate |

## Format errors

| Symptom | Investigation |
|------|------|
| Duplicate semicolons or unbalanced ASTRAL output parentheses | Validate original Newick syntax, characters and line structure |
| wASTRAL `stod` failure | Parse composite aBayes support labels such as `/1` or `/0.994` under the intended support contract before conversion |
| CASTER `-f list` reports "FASTA file empty" | Verify one path per line and file accessibility. A two-column table is not the path-list format |
| ASTRAL-Pro3 outputs gene labels | Check explicit gene-to-species maps and label whitespace. Validate any consistent renaming |
| WASTER `wc -l` gives 0 | Inspect actual bytes, newlines, permissions and output path. The count alone does not diagnose the cause |

## Conceptual distinctions

| Question | Clarification |
|------|------|
| Are WASTER and wASTRAL the same? | WASTER reads supported sequence/read inputs. wASTRAL summarizes weighted gene trees. |
| Does CASTER perform alignment? | CASTER requires eligible prealigned input. WASTER provides a separate read-based route. |
| Are ASTRAL lengths coalescent units? | Check executable and output mode. ASTRAL-III reports coalescent quantities, while ASTRAL-IV can use integrated CASTLES-II substitution-length estimation. |

## Other analyses to consider

- Strong hybridization evidence can motivate a confirmed PhyloNet analysis.
- Use the skill's Dstar quartet/branch route for gene-flow hypotheses. The old Dsuite age-based shortcut is retired. Confirm compatible sequence representation, the rooted hypothesis quartet and outgroup.
- Severe ILS or rapid radiation can motivate an eligible SVDquartets comparison.
- Very large taxon sets require scalability review, including existing precision variants. Do not automatically switch to MRP/MinCut at 10,000 taxa.
- Bacterial or viral datasets require a separate model-appropriate route, such as an assessed IQ-TREE or BEAST analysis.
