# File formats

What plexembler reads and writes: its samplesheets, the files of its own
commands, its report and its logs. The files the tools it runs write (FASTA,
GTF, `.mcool`, …) keep their tools' formats; [outputs](output.md) lists them.

## Samplesheets

The species (`--input`) and the pooled libraries (`--libraries`): CSV files
with a header, checked against `assets/schema_input.json` and
`assets/schema_libraries.json`. [Usage](usage.md) describes every column.

## The names table { #names-table }

[`plexembler rename`](cli.md#rename) writes, beside the renamed contigs, a
table of their names: tab-separated, with a header.

| Column | Description |
|---|---|
| `name` | The contig's name, starting with its species: `<species>_<contig>` |
| `original_name` | Its name before (the first word of its FASTA header) |
| `length_bp` | Its length, in bases, as written: one copy's, for a contig cut to one |
| `original_length_bp` | Its length as assembled |
| `copies` | The copies of its unit it was assembled as, cut to one; `1` for a contig left whole |
| `circular` | `yes` when the assembler's table says it is circular, or when it was cut (a circle's copies, the last closing on the first); `no` when the table says it is linear; `NA` when nothing says |

## The candidates table { #candidates-table }

What [`plexembler select`](cli.md#select) reads: tab-separated, with a header,
a row per candidate. A relative path is read from the table's folder; an empty
cell, or `NA`, is a check the candidate does not have, which leaves its rule
out.

| Column | Required | Description |
|---|---|---|
| `candidate` | yes | The candidate's name: the tool that made it (`flye`, `hifiasm`, `yahs`), or `contigs` |
| `fasta` | yes, but for a scaffolding candidate | Its sequence, FASTA, gzipped or not |
| `busco` | no | BUSCO's short summary (`.txt` or `.json`), or compleasm's `summary.txt` |
| `qv` | no | Merqury's `.qv` file |
| `stats` | no | gfastats' summary, tabular (`--tabular`) or not |
| `kmers` | no | A polishing's changed k-mers: a header, `fixed` and `introduced`, and a row of their two counts (the pipeline's `MERYL_CHANGES`) |
| `names` | the scaffolding step | Its genome's table of names ([format](#genome-names)) |
| `agp` | no | Its genome's AGP, in the new names: each join, two consecutive pieces of a sequence |
| `telomeres` | no | Its genome's telomeres (`plexembler telomeres`' `<species>.telomeres.tsv`) |
| `joins` | no | The scaffolder's joins scored (`plexembler junctions --contigs`' table), a join's verdict found by its two contigs |

## The selection table { #selection-table }

What [`plexembler select`](cli.md#select) writes beside the kept sequence,
`<species>.<step>.selection.tsv`: tab-separated, with a header, a row per
candidate in the order of the candidates table; `NA` for a number the
candidate lacks.

| Column | Description |
|---|---|
| `candidate` | The candidate's name |
| `kept` | `yes` for the candidate kept, `no` for the others |
| `busco_complete`, `busco_single`, `busco_duplicated`, `busco_fragmented`, `busco_missing` | BUSCO's classes, in percent of `busco_n` |
| `busco_n` | The BUSCO lineage's number of genes |
| `qv` | Merqury's QV (`inf` when it found no error) |
| `contigs`, `contig_n50`, `total_length` | gfastats' number of contigs, contig N50 and total length, in bases |
| `kmers_fixed`, `kmers_introduced` | A polishing's changed k-mers that the held-out reads lack: the draft's that it removed, and its own |
| `reason` | For the kept candidate, the rule that kept it: `the most single-copy complete BUSCOs`, `the highest QV`, `the longest contig N50`, `named by the samplesheet`, `the only candidate`, or a tie on every rule; for a polishing, its changed k-mers (`the held-out reads lack …`), or that none was better than the draft; for a scaffolding, `no unsupported join`, `the most chromosomes telomere to telomere, their joins supported`, `its scaffolds of … bases or more nearest n_chromosomes (…)` or `the longest scaffold N50` |

The scaffolding step's table, `<species>.scaffold.selection.tsv`, has its own
numbers in place of BUSCO's, the QV and the k-mers: `sequences`, its nuclear
sequences; `chromosomes`, those named chromosomes; `long_scaffolds`, those of
`--min-chromosome` bases or more; `n_chromosomes`, the samplesheet's; `t2t`,
its chromosomes telomere to telomere whose joins are all supported; `joins`,
`unsupported_joins` and `thin_joins`, the joins left in it and their
verdicts; `scaffold_n50` and `total_length`, in bases, the organelles left
out.

## The identity pairs { #identity-pairs }

What [`plexembler ani`](cli.md#ani) writes for a pool, `<pool>.ani_pairs.tsv`:
tab-separated, with a header, a row per pair of species, each pair once (the
first species first in alphabetical order). Its matrix, `<pool>.ani.tsv`, has
the same identities, a row and a column per species, `100.00` on its diagonal.

| Column | Description |
|---|---|
| `species_a`, `species_b` | The pair's species |
| `ani` | skani's average nucleotide identity, in percent; `NA` below skani's floor, about 80 % |
| `aligned_fraction_a`, `aligned_fraction_b` | The share of each genome that skani aligned, in percent |
| `verdict` | `too close` (above `--warn-above`, 95 %), `same genus` (from `--genus-above`, 85 %), or `distinct` |

## The genome's names { #genome-names }

What [`plexembler finalize`](cli.md#finalize) writes beside a species' genome,
`<species>.names.tsv`: tab-separated, with a header, a row per sequence of the
genome, in its order: the chromosomes, longest first, then the organelle, then
the unplaced scaffolds, longest first.

| Column | Description |
|---|---|
| `name` | Its name in the genome: `<species>_chr01`, …, `<species>_chrM`, `<species>_unplaced_01`, … |
| `original_name` | Its name in the scaffolder's output (`scaffold_1`, …; `scaffold_1.1`, `scaffold_1.2`, … for the sides of a scaffold whose unsupported joins were cut), or the contig's, for a species finished from its contigs |
| `length_bp` | Its length, in bases |
| `role` | `chromosome`, `organelle` or `unplaced` |

## The closest genomes { #closest-genomes }

What [`plexembler closest`](cli.md#closest) writes for a species,
`<species>.closest.tsv`: tab-separated, with a header, a row per genome of the
database that sourmash gather matched to the species' genome, best first
(`--top` of them, 5): the first is its closest known genome. A species with no
match has the header alone.

| Column | Description |
|---|---|
| `rank` | The match's rank, from 1 |
| `accession` | Its NCBI assembly accession (`GCA_000146045.2`), from its name; `NA` when the name has none |
| `name` | Its name in the database (`GCA_000146045.2 Saccharomyces cerevisiae S288C`) |
| `ani` | Its average nucleotide identity to the species' genome, in percent, estimated from the k-mers they share (sourmash's `max_containment_ani`) |
| `species_containment` | The share of the species' k-mers found in it, in percent |
| `match_containment` | The share of its k-mers found in the species' genome, in percent |
| `shared_bp` | The bases they share, estimated from their k-mers |
| `lineage` | Its lineage, its ranks joined by `;`, from the database's taxonomy, which `sourmash tax annotate` wrote into gather's table; `NA` without it |
| `sequence` | What became of the first match's sequence: `downloaded`; `offline` (NCBI could not be reached); `not_found` (NCBI does not know the accession); `failed` (any other answer); `not_ncbi` (its name has no accession); `not_downloaded` (`--no-download`). `NA` for the other matches |

## The dotplot's table { #dotplot-table }

What [`plexembler dotplot`](cli.md#dotplot) writes beside the dotplot,
`<species>.dotplot.tsv`: tab-separated, with a header, a row per sequence of
the species' genome, in its order, then a row per sequence of the other genome,
in its order. The numbers are those of minimap2's primary alignments.

| Column | Description |
|---|---|
| `genome` | `species` or `reference`, the other genome |
| `sequence` | The sequence's name in its genome |
| `label` | Its name on the dotplot: the species' without `<species>_`; the reference's from its FASTA header (`chrIV` for `… chromosome IV, complete sequence`, `chrM` for a mitochondrion) |
| `length_bp` | Its length, in bases |
| `aligned_bp` | Its bases aligned to the other genome, each counted once |
| `aligned_fraction` | Those bases over its length, in percent |
| `identity` | The alignments' matching bases over their columns, in percent; `NA` without one |
| `best_match` | The sequence of the other genome it aligns to most |
| `best_match_share` | The share of its aligned bases that align to that one, in percent: under 100, it aligns to several (a translocation, a fusion) |
| `strand` | `+` when most of what aligns to `best_match` is on the same strand, `-` on the other |

## The genetic code { #genetic-code }

What [`plexembler code`](cli.md#code) writes from Codetta's inference,
`<species>.genetic_code.tsv`: tab-separated, with a header and one row.

| Column | Description |
|---|---|
| `species` | The species |
| `inferred` | Codetta's inference: an amino acid for each of the 64 codons, in TCAG order (`TTT`, `TTC`, `TTA`, `TTG`, `TCT`, …), `?` for a codon it could not tell (the stop codons among them) |
| `table` | NCBI's translation table the inference fits: the one with the fewest disagreements; on a tie, the one given when it is among them, else the lowest number |
| `disagreements` | The codons the table translates otherwise than Codetta inferred, as `CTG:L>S` (the table's amino acid, then Codetta's; `*` a stop), joined by `,`; `none` |
| `given` | The samplesheet's `genetic_code`; `NA` when it gives none |
| `verdict` | `inferred` (none given), `agrees` (the table is the one given) or `differs` (it is not: the log warns) |
| `used` | The code the species' genes are translated with: the one given, or else the table inferred |

## The genes' functions { #functions-table }

What [`plexembler functions`](cli.md#functions) writes from eggNOG-mapper's
annotations and InterProScan's matches, either or both,
`<species>.functions.tsv`: tab-separated, with a header, a row per gene that
either found something for, sorted. A list's items are sorted, without
repeats, joined by `,`; `NA` for none.

| Column | Description |
|---|---|
| `gene` | The gene: its protein's name less `-T<n>`, its proteins' findings together |
| `name` | eggNOG-mapper's preferred name |
| `description` | eggNOG-mapper's description, or else InterPro's first entry's |
| `cog` | eggNOG-mapper's COG categories (letters) |
| `go` | The GO terms of both |
| `ec` | eggNOG-mapper's EC numbers |
| `kegg_ko` | eggNOG-mapper's KEGG orthologues (`K02263`) |
| `pfam` | Pfam's domains: eggNOG-mapper's names, InterProScan's accessions |
| `interpro` | InterPro's entries (`IPR004203`) |

## The mitochondrion's genes { #mito-table }

What [`plexembler mito`](cli.md#mito) writes from MFannot's masterfile:
`<species>.mito.gff3`, a `gene` per gene and under it its exons (`CDS` for a
protein, `tRNA`, `rRNA` or `ncRNA` for an RNA), and `<species>.mito.tsv`,
tab-separated, with a header, a row per gene in the sequence's order. An open
reading frame in an intron (`cox1-I1-orf777`) is a gene of its own; introns
are left out.

| Column | Description |
|---|---|
| `gene` | Its ID: `<species>_mt_<name>` |
| `name` | MFannot's name (`cox1`, `rns`, `trnA(ugc)`) |
| `kind` | `protein`, `rRNA` (`rns`, `rnl`, `rrn5`), `tRNA` (`trn…`) or `ncRNA` (`rnp…`, RNase P's RNA) |
| `sequence` | The mitochondrion's name in the genome (`<species>_chrM`) |
| `start`, `end` | Its first and last bases, 1-based, as MFannot placed it |
| `strand` | `+` or `-` |
| `exons` | Its exons; 1 for a gene without introns |

## The report of a species

`plexembler report` (milestone 6 of the [plan](plan.md)) writes the report of
one species, its sample, from the outputs of its run: `<species>.report.txt`,
`<species>.report_mqc.yaml` and `<species>.report.html`, with chromokit's
report kit (CONVENTIONS.md § 12). The pipeline writes it for every species at
its end. Its sections and keys are documented here as they are added, and
change only with its `format_version`.

### `<sample>.report.txt` { #reporttxt }

Every number of the report, for scripts: `[section]`, then a key and its value
per line; `[table: name]`, then a header and a row per line; `NA` when
missing. Its `format_version` changes when a key, a column, a unit or a
MultiQC column changes or goes.

| Section | Key | Unit | MultiQC column |
|---|---|---|---|
| `report` | `format_version`, `sample`, `pool`, `files`, `plexembler_report_version`, `written` |  |  |
| `assembly` | `candidates`, `kept`, `reason`, `contigs`, `contig_n50` | bp (N50) |  |
| `polishing` | `kept`, `qv`, `reason` |  |  |
| `screen` | `keep`, `move`, `drop`, `organelle` | contigs |  |
| `genome` | `length_bp` | bp |  |
| `genome` | `length_mb` | Mb | Genome (Mb) |
| `genome` | `chromosomes` |  | Chromosomes |
| `genome` | `t2t` | chromosomes | T2T |
| `genome` | `chromosomes_bp`, `organelles`, `unplaced` | bp; sequences |  |
| `genome` | `rdna_loci` | loci |  |
| `quality` | `busco_complete` | % | BUSCO (%) |
| `quality` | `busco_single`, `busco_duplicated`, `busco_fragmented`, `busco_missing`, `busco_n` | %; genes |  |
| `quality` | `qv` | Phred | QV |
| `scaffold` | `candidates`, `kept`, `reason` |  |  |
| `scaffold` | `long_scaffolds`, `n_chromosomes`, `t2t_supported` | sequences |  |
| `scaffolding` | `joins`, `supported`, `unsupported`, `thin` | joins |  |
| `telomeres` | `both_ends`, `one_end` | sequences |  |
| `telomeres` | `internal`, `ends_joined` | tracts; pairs of tracts |  |
| `centromeres` | `found`, `searched`, `dicentric`, `uncertain` | chromosomes |  |
| `centromeres` | `resolution_bp` | bp |  |
| `ploidy` | `declared`, `counted_as`, `nanopore`, `wgs`, `smudgeplot` | sets of chromosomes |  |
| `ploidy` | `heterozygous_per_kb_nanopore`, `heterozygous_per_kb_wgs` | sites per kb |  |
| `ploidy` | `aneuploid`, `aneuploid_chromosomes` | chromosomes |  |
| `ploidy` | `mitochondrion_copies` | copies per cell |  |
| `annotation` | `genes` |  | Genes |
| `annotation` | `transcripts`, `genes_with_introns` |  |  |
| `annotation` | `proteins_busco_complete` | % | BUSCO, proteins (%) |
| `annotation` | `genetic_code`, `genetic_code_inferred`, `genetic_code_verdict`, `genetic_code_disagreements` | NCBI's tables ([the genetic code](#genetic-code)) |  |
| `annotation` | `omark_single`, `omark_duplicated`, `omark_missing` | % of OMArk's conserved HOGs |  |
| `annotation` | `omark_consistent`, `omark_inconsistent`, `omark_contaminants`, `omark_unknown` | % of the proteins |  |
| `annotation` | `genes_with_function`, `genes_named`, `genes_with_go` | genes |  |
| `mitochondrion` | `sequence`, `genes`, `proteins`, `rrnas`, `trnas`, `other_rnas` | genes |  |
| `expression` | `libraries`, `pairs_on_genes` | pairs |  |
| `closest_genome` | `matches`, `accession`, `name`, `lineage`, `sequence` |  |  |
| `closest_genome` | `ani`, `species_containment`, `match_containment` | % |  |
| `closest_genome` | `species_aligned`, `reference_aligned`, `identity` | % |  |

And its tables: `candidates` (each assembly candidate's `candidate`, `kept`,
`busco_complete`, `qv`, `contigs`, `contig_n50`, `total_length`), `libraries`
(the species' `pairs` and `share` of each pooled library), `chromosomes` (each
sequence's `name`, `length_bp`, `role`, `original_name`, its telomeres:
`left_telomere_bp`, `right_telomere_bp`, 0 for none, and
`internal_telomeres`, `centromere_bp`, its centromere's peak, `NA` for
none or an uncertain one, and `rdna_bp`, the middle of its first rDNA locus,
`NA` for none), `scaffold_candidates` (each scaffolding candidate's
`candidate`, `kept`, `long_scaffolds`, `t2t`, `joins`, `thin_joins`,
`scaffold_n50`), `mitochondrion` (each of its genes' `gene`, `kind`,
`start`, `end`, `strand`, `exons`), `expression` (each
library's `pairs_on_genes`), `closest_genomes` (each match's `rank`,
`accession`, `name`, `ani`, `species_containment`, `match_containment`,
`lineage`) and `alignment_to_closest` (the dotplot's table: each sequence's
`genome`, `sequence`, `label`, `length_bp`, `aligned_pct`, `identity`,
`best_match`, `best_match_share`, `strand`). The genome's `t2t` counts its
chromosomes with a telomere at each end; the `telomeres` section counts every
sequence's ([`plexembler telomeres`](cli.md#telomeres)). The `centromeres`
section counts the chromosomes searched, those whose centromere was found (a
dicentric one included), and the bin size it was found at
([`plexembler centromeres`](cli.md#centromeres)); without a Rabl configuration
in the Hi-C, none is found, and `resolution_bp` is `NA`. The `ploidy` section
([`plexembler ploidy`](cli.md#ploidy)) gives the samplesheet's ploidy
(`declared`), the one the copies were counted with (`counted_as`), the ploidy
the nanopore reads' allele balance says (Clair3's), the WGS reads' (bcftools',
the likeliest of the libraries'; 1 for haploid, or homozygous) and
Smudgeplot's; each one's heterozygous sites per kb of the chromosomes; the
chromosomes gained or lost (each `name (gain)`); and the mitochondrion's copies
per cell, by the WGS reads' depth, else the nanopore reads'. The `closest_genome` section's
`species_aligned` and `reference_aligned` are the shares of each genome aligned
to the other, and its `identity` the species' sequences' identity, weighed by
their aligned bases. The genome's `rdna_loci` counts its rDNA loci, barrnap's
18S, 5.8S and 28S genes within 20 kb of each other (`NA` without barrnap's
genes).

### `<sample>.report_mqc.yaml` { #report_mqcyaml }

[MultiQC](https://multiqc.info)'s custom content (`id: plexembler_report`):
the species' row of its General Statistics table, the columns above.

### `<sample>.report.html` { #reporthtml }

A page to read the run with, plexembler's own template on chromokit's report
kit: a section for the species' contigs, its share of the pool, its
chromosomes, their scaffolding, its genome's quality, its genes, their
expression, its ploidy and its closest known genome, a section the report
lacks left out. Its plots are drawn by plotly.js, which it loads from its CDN:
offline, it keeps its numbers and tables. They are its karyotype (each
chromosome and organelle to scale, its telomeres, its centromere, two on a
dicentric one, and its rDNA loci), its share of each library, its
chromosomes' copies and its heterozygous sites' allele balance, and, with its
closest known genome, the dotplot.

## The report of a pool

`<pool>.report.txt`, `<pool>.report_mqc.yaml` and `<pool>.report.html`
([`plexembler pool-report`](cli.md#pool-report)), in `pools/<pool>/`, as a
species' three files are. Its `format_version` changes as a species' does.

| Section | Key | Unit | MultiQC column |
|---|---|---|---|
| `report` | `format_version`, `sample`, `pool`, `files`, `plexembler_pool_report_version`, `written` |  |  |
| `pool` | `species` |  | Species |
| `pool` | `libraries` |  | Libraries |
| `pool` | `closest_ani` | % | Closest ANI (%) |
| `pool` | `hic_between_species_pct` | % of its contacts | Hi-C between species (%) |

And its tables: `species` (each species' `length_mb`, `chromosomes`, `t2t`,
`busco_complete`, `qv` and `genes`, from its own report), `libraries` (each
library's `type`, `pairs`, and the shares of them kept for a species,
ambiguous, between species, divergent and unmapped, `kept_pct`,
`ambiguous_pct`, `between_species_pct`, `divergent_pct`, `unmapped_pct`, and
the split's `epsilon`), `shares` (each species' `pairs` and `share` of each
library), `ani` (each two species' `ani` and the `verdict` on them:
`plexembler ani`'s), `screen` (each species' contigs kept, moved, dropped and
its organelle's), `hic_map` (each species' contacts within it, as a ratio of
its own, `contacts_within_ratio`, and its `contacts_with_others`, metacooler's
checks) and `shared_reads` (by species and RNA-seq library, named as the
expression tables name its column, its `genes` with reads in it and those
whose reads another species' transcripts explain too, a quarter of them or
more, `genes_shared` and `shared_pct`). `closest_ani` is the highest ANI of
two species of the pool; `hic_between_species_pct`, the share of the pool's
Hi-C contacts, on its final genomes, between two of its species. Its MultiQC
file's id is `plexembler_pool_report`.

## Logs

Each command that writes outputs writes its log beside them,
`<sample>.plexembler_<YYYYMMDDHHMMSS>.log`, where the sample is the run's
`-p/--prefix` (the species, for `rename`). It starts with hicstuff's header,

```text
## plexembler: v0.0.0 log file
## date: 2026-11-26 10:15:30
## cmd: plexembler rename contigs.fa -p Scer -o Scer.contigs.fa.gz
## fasta: contigs.fa
## prefix: Scer
## output: Scer.contigs.fa.gz
## names: Scer.contigs.names.tsv
## force: False
---
```

then holds one line per record, `<date> :: <level> :: <message>`, the date as
`%Y-%m-%d,%H:%M:%S`, and ends with how long the run took (`Done after 0h 0m 2s`).
The file gets INFO and above, and DEBUG with `-v`; `-q` quiets stderr only.
