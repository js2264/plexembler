# Usage

```bash
nextflow run js2264/plexembler \
    -profile <docker/apptainer/singularity/conda/institute> \
    --input species.csv \
    --libraries libraries.csv \
    --outdir results
```

The pipeline takes two samplesheets: the **species** of the pools, with their
nanopore reads (`--input`), and the **pooled libraries**, Hi-C, WGS and
RNA-seq (`--libraries`). Every parameter is on the [parameters](parameters.md)
page; the results are on the [outputs](output.md) page. `plexembler run`
takes the same arguments, and runs the pipeline of its own version
([command line](cli.md#run)).

!!! note "Under development"

    The pipeline is being built milestone by milestone
    ([implementation plan](plan.md)). Today, it reads and checks both
    samplesheets, checks the reads (NanoPlot, FastQC, MultiQC), and makes each
    species' contigs (milestone 1): its nanopore reads filtered and capped,
    every assembler's contigs as candidates, polished and checked (BUSCO,
    Merqury, gfastats), one kept, and the identity between the species of each
    pool. The columns below are read and checked already; the steps that use the
    others come with their milestones.

## Paths in the samplesheets

A path in a samplesheet is a URL (`https://`, `s3://`, …), an absolute path,
or a path **relative to the samplesheet's folder**: a samplesheet beside the
data it lists names the files alone. The pipeline checks that each file exists
before anything runs.

!!! info "A deviation from nf-core, and why"

    nf-core's samplesheets read a relative path from the directory the pipeline
    is launched from. plexembler reads it from the samplesheet's folder, so that
    a samplesheet keeps working wherever it is launched from: its file paths are
    strings in the samplesheets' schemas, and the pipeline resolves and checks
    them itself (`subworkflows/local/utils_nfcore_plexembler_pipeline`).

## Species

One row per nanopore run of a species; the rows of a species are its runs, and
share its values. The [schema](https://github.com/js2264/plexembler/blob/main/assets/schema_input.json)
checks each column. What you do not know about a species' genome is `NA`, or an
empty cell: the step that needs it estimates it, and the report says so.
A species' runs may mix FASTQ files and Dorado's BAMs.

```csv title="species.csv"
species,pool,ont,genome_size,ploidy,n_chromosomes,genetic_code
Scer,poolA,ont/Scer.fastq.gz,12m,1,16,1
Calb,poolA,ont/Calb_run1.fastq.gz,14m,2,8,12
Calb,poolA,ont/Calb_run2.fastq.gz,14m,2,8,12
Huva,poolA,ont/Huva.fastq.gz,NA,NA,NA,NA
```

| Column | Required | Description | When it is `NA` |
|---|---|---|---|
| `species` | yes | The species' ID: a letter, then letters, digits and hyphens. It starts the name of every contig of the species, `<species>_<contig>`, and names its results. | |
| `pool` | no (`pool`) | The pool the species is in: the pooled libraries of the same pool are split between its species. | |
| `ont` | yes | The species' nanopore reads: FASTQ, gzipped or not, or Dorado's unaligned BAM (`.bam`), whose tags are kept. | |
| `chemistry` | no | The nanopore chemistry: `r10` (R10.4.1, Dorado SUP or HAC) or `r9` (R9.4.1 and older). It sets Flye's mode (`--nano-hq`, `--nano-raw`), Medaka's model and chopper's lowest quality. | told from the reads' median quality, NanoPlot's: Q15 and above is `r10` |
| `genome_size` | no | The expected genome size, in bases, with an optional `k`, `m` or `g` (`12m`). The nanopore reads are capped at `--ont_max_depth` times it. | estimated from the nanopore reads by LRGE (`species/<species>/estimates/`) |
| `ploidy` | no | The expected ploidy. A haploid species' assemblies keep no other haplotype's contigs (Flye's `--no-alt-contigs`, hifiasm's `-l0`). | haploid; GenomeScope2's fit of the nanopore k-mers hints at heterozygosity (nanopore errors inflate it), the species' own short reads tell it (milestone 2), and its allele balance and Smudgeplot check it ([ploidy](#ploidy)) |
| `n_chromosomes` | no | The expected number of nuclear chromosomes: the genome's longest scaffolds, that many, are named its chromosomes ([`plexembler finalize`](cli.md#finalize)), and the scaffolding kept has the number of scaffolds nearest it ([`plexembler select`](cli.md#select)). | every scaffold of `--min_chromosome` bases (100 kb) or more is a chromosome |
| `busco_lineage` | no | A BUSCO lineage (`busco --list-datasets`), such as `saccharomycetes_odb12`. | `--busco_lineage`: `auto_euk` by default, BUSCO's choice |
| `genetic_code` | no | The NCBI translation table of the nuclear genes, any of them: `1`, `12` for the CUG-Ser clade, `26` for the CUG-Ala clade, `6` for most ciliates. The proteins are translated with it ([`plexembler genes`](cli.md#genes)). | `1`; with `--codetta_db`, the code Codetta infers from the genome ([annotation](#annotation)) |
| `telomere_repeat` | no | The telomeric repeat unit (`TGTGGG`), on either strand. | chosen among tidk explore's candidates at the contigs' ends |
| `assembler` | no | The assembler whose contigs to keep (`flye`, `hifiasm`), whatever the checks say: one of `--assemblers`. | the candidate the checks prefer ([`plexembler select`](cli.md#select)) |
| `scaffolder` | no | The scaffolding to keep, whatever the checks say: `yahs`, which needs the pool's Hi-C, or `contigs`, the species left unscaffolded. | the candidate the checks prefer ([`plexembler select --step scaffold`](cli.md#select)) |

## Pooled libraries

One row per pair of FASTQ files; the rows of a library are its runs (lanes),
and share its values. Every library belongs to a pool of the species
samplesheet. A pool may go without a Hi-C library, or without a WGS library:
its species are then polished with the one it has, and scaffolded only with
Hi-C ([below](#a-pool-with-wgs-or-hi-c-alone)).
The [schema](https://github.com/js2264/plexembler/blob/main/assets/schema_libraries.json)
checks each column.

```csv title="libraries.csv"
library,pool,type,fastq_1,fastq_2,condition,replicate,enzymes
hic,poolA,hic,hic_R1.fastq.gz,hic_R2.fastq.gz,,,"DpnII,HinfI"
wgs,poolA,wgs,wgs_R1.fastq.gz,wgs_R2.fastq.gz,,,
rna-ypd-1,poolA,rnaseq,ypd1_R1.fastq.gz,ypd1_R2.fastq.gz,YPD,1,
rna-ypd-2,poolA,rnaseq,ypd2_R1.fastq.gz,ypd2_R2.fastq.gz,YPD,2,
```

| Column | Required | Description |
|---|---|---|
| `library` | yes | The library's ID: letters, digits, `_`, `.` and `-`. |
| `pool` | no (`pool`) | The pool the library was made from. |
| `type` | yes | `hic`, `wgs` or `rnaseq`. |
| `fastq_1`, `fastq_2` | yes | The pairs' two reads, as gzipped FASTQ. Pooled libraries are paired-end. |
| `condition`, `replicate` | no | An RNA-seq library's condition and replicate, which name the columns of the expression tables (the library's ID and `1` when absent). |
| `enzymes` | for `hic` | The Hi-C library's restriction enzymes, comma-separated, as Biopython names them (`DpnII,HinfI` for Arima's kit); `none` for a library made without one, such as Micro-C, which YaHS scaffolds without motifs. Quote the value when it holds a comma. |

### A pool with WGS or Hi-C alone

Each species is polished with its pool's WGS pairs, or, without them, with its
Hi-C reads cut at their ligation junctions (`--polish_reads auto`); it is
scaffolded with its Hi-C pairs, or, without them, left as its contigs. The run
says at its start what the species of a pool without WGS or Hi-C get.

| The pool's libraries | Polished with | Scaffolded | What its species go without |
|---|---|---|---|
| WGS and Hi-C | their WGS pairs | by YaHS, with their Hi-C pairs | nothing |
| WGS alone | their WGS pairs | no: each genome is its contigs, named as a scaffolded genome's | the Hi-C maps, the joins' scores and the centromeres; the screen's Hi-C contacts; the pool's Hi-C map |
| Hi-C alone | their Hi-C reads, cut at their junctions | by YaHS, with their Hi-C pairs | the QV against the pool's WGS k-mers (the nanopore k-mers', rougher, instead); the WGS depth track; the WGS reads' allele balance and Smudgeplot |
| Micro-C alone (`enzymes` `none`) | their nanopore reads alone: Micro-C has no junction to cut at | by YaHS, without motifs | as with Hi-C alone |
| neither | their nanopore reads alone | no | all of the above |

`--polish_reads wgs` or `hic` names the reads instead, and a pool without them
is not polished with short reads; `scaffolder` `yahs`, in the species
samplesheet, needs its pool's Hi-C.

## An example: three pools

Ten species in three pools, each pool sequenced differently
([`assets/examples/`](https://github.com/js2264/plexembler/tree/main/assets/examples)):

```csv title="species.csv"
species,pool,ont,genome_size,ploidy,n_chromosomes,genetic_code
Scer,poolA,ont/Scer.fastq.gz,12m,1,16,1
Kmar,poolA,ont/Kmar_run1.fastq.gz,11m,1,8,1
Kmar,poolA,ont/Kmar_run2.fastq.gz,11m,1,8,1
Lthe,poolA,ont/Lthe.fastq.gz,10.4m,1,8,1
Huva,poolA,ont/Huva.fastq.gz,NA,NA,NA,NA
Calb,poolB,ont/Calb.fastq.gz,14m,2,8,12
Dhan,poolB,ont/Dhan.fastq.gz,12m,1,7,12
Ptan,poolB,ont/Ptan.fastq.gz,13m,1,NA,26
Spom,poolC,ont/Spom.fastq.gz,12.6m,1,3,1
Ylip,poolC,ont/Ylip.fastq.gz,20m,1,6,1
Pkud,poolC,ont/Pkud.fastq.gz,11m,2,5,1
```

```csv title="libraries.csv"
library,pool,type,fastq_1,fastq_2,condition,replicate,enzymes
A-hic,poolA,hic,poolA/hic_L001_R1.fastq.gz,poolA/hic_L001_R2.fastq.gz,,,"DpnII,HinfI"
A-hic,poolA,hic,poolA/hic_L002_R1.fastq.gz,poolA/hic_L002_R2.fastq.gz,,,"DpnII,HinfI"
A-wgs,poolA,wgs,poolA/wgs_R1.fastq.gz,poolA/wgs_R2.fastq.gz,,,
A-rna-ypd-1,poolA,rnaseq,poolA/rna_ypd1_R1.fastq.gz,poolA/rna_ypd1_R2.fastq.gz,YPD,1,
A-rna-ypd-2,poolA,rnaseq,poolA/rna_ypd2_R1.fastq.gz,poolA/rna_ypd2_R2.fastq.gz,YPD,2,
A-rna-heat-1,poolA,rnaseq,poolA/rna_heat1_R1.fastq.gz,poolA/rna_heat1_R2.fastq.gz,heat,1,
A-rna-heat-2,poolA,rnaseq,poolA/rna_heat2_R1.fastq.gz,poolA/rna_heat2_R2.fastq.gz,heat,2,
B-hic,poolB,hic,poolB/hic_R1.fastq.gz,poolB/hic_R2.fastq.gz,,,DpnII
B-wgs,poolB,wgs,poolB/wgs_R1.fastq.gz,poolB/wgs_R2.fastq.gz,,,
C-microc,poolC,hic,poolC/microc_R1.fastq.gz,poolC/microc_R2.fastq.gz,,,none
C-rna-ypd-1,poolC,rnaseq,poolC/rna_ypd1_R1.fastq.gz,poolC/rna_ypd1_R2.fastq.gz,YPD,1,
C-rna-ypd-2,poolC,rnaseq,poolC/rna_ypd2_R1.fastq.gz,poolC/rna_ypd2_R2.fastq.gz,YPD,2,
```

- `Kmar` has two nanopore runs, and `A-hic` two lanes: rows that share an ID
  are merged.
- `Calb` and `Dhan` (CUG-Ser clade) and `Ptan` (CUG-Ala) translate CUG
  differently: their `genetic_code` is 12 or 26.
- `NA` (or an empty cell) is what is not known: `Huva`'s genome size, ploidy,
  chromosome count and genetic code, `Ptan`'s chromosome count.

What each pool's species get, once the pipeline is complete
([plan](plan.md)):

| Pool | Hi-C | WGS | RNA-seq | Its species get |
|---|---|---|---|---|
| poolA | Arima (DpnII, HinfI), two lanes | yes | 2 conditions × 2 | everything: polished and scaffolded genomes, Hi-C maps, annotation with RNA evidence, expression tables |
| poolB | DpnII | yes | none | scaffolded genomes and maps; genes from protein evidence only; no expression table |
| poolC | Micro-C (`none`) | none | 1 condition × 2 | genomes polished with nanopore reads only, and a rougher QV, from nanopore k-mers; YaHS without motifs; expression tables |

A pool whose Hi-C library was made with a restriction enzyme can do without a
WGS library: its Hi-C reads, cut at their ligation junctions, polish its
species instead ([plan](plan.md), milestone 2). A Micro-C library has no
junction to cut at, which is why `poolC` stays with nanopore polishing.

## Contigs

Each species' contigs (milestone 1 of the [plan](plan.md)) are made from its
nanopore reads alone; [the parameters](parameters.md#contigs) set each step.

- **The reads:** filtered by length (`--ont_min_length`, 1 kb) and mean quality
  (`--ont_min_quality`: 10 for R10 reads, 7 for R9), then capped at
  `--ont_max_depth` (100×) times the genome size, the longest and best kept.
- **The candidates:** each assembler of `--assemblers` (`flye`; `flye,hifiasm`
  adds hifiasm in its `--ont` mode, for R10 reads) makes one; each is polished
  (`--ont_polisher medaka`; `dorado`, experimental, for the species whose
  reads are Dorado's BAMs, on a GPU; or `none`) and checked.
- **The one kept:** the most single-copy complete BUSCOs, then the highest QV,
  then the longest contig N50; the samplesheet's `assembler` names one instead.
- **The checks:** BUSCO with the species' lineage; Merqury's QV against the
  pool's WGS k-mers (an assembly k-mer missing from the whole pool is an
  error) or, without a WGS library, the species' nanopore k-mers, a rougher
  QV; Merqury's completeness against the species' nanopore k-mers; gfastats.
- **The pool:** skani's identity between each pair of its species. A pair
  above 95 % is too close for the pool's short reads to be split between them
  well, and the run warns about it; a pair from 85 % is of the same genus,
  which milestone 2 splits with an identity threshold as well.

BUSCO's lineages are downloaded once, at the start, when every species'
lineage is named (its `busco_lineage`, or `--busco_lineage`): every BUSCO run
then reads them offline. When BUSCO is to choose one (`auto_euk`, the
default), each of its runs downloads what it chooses. A folder of lineages
downloaded beforehand (`busco --download saccharomycetes_odb12`) goes to
`--busco_db`, and every BUSCO run reads it offline: on a cluster whose nodes
have no network, that, or [the download on the login node](#the-network).

## The pool, split

The pooled libraries are split between the species of their pool (milestone 2
of the [plan](plan.md); [the parameters](parameters.md#the-pool-split)): every
species' contigs in one reference, each WGS and Hi-C library aligned to it at
once, each pair given to the species of its two mates when both are unique
(`--deconvolve_mapq`, 20) and near-identical (`--deconvolve_min_identity`,
98 %). The identity matters for a pair of species of a genus: a read of a
region missing from its own species' contigs aligns, unique, to the sister
species' copy, 85 to 95 % identical.

- **The screen:** each contig kept, moved to another species of its pool,
  dropped, or named its species' mitochondrion, from each species' nanopore
  depth on it, its identity to the other species' contigs and its Hi-C
  contacts ([`plexembler screen`](cli.md#screen)). A haploid species'
  (`ploidy` 1) contig that its other contigs hold already, and its reads cover
  thinly, is dropped too: a stretch its assembler wrote twice. A diploid's
  such contigs are its haplotigs, which the screen leaves. The pool is then split
  again, on the screened contigs: a species whose DNA another species' contigs
  held (a barcode's bleed-through, assembled) gets back the pairs the first
  split found ambiguous between the two.
- **Polishing:** each species' screened contigs with its own short reads, of
  that second split (`--polish_reads auto`: its WGS pairs, or, in a pool
  without WGS, its Hi-C reads cut at their ligation junctions; `wgs` or `hic`
  to choose), Polypolish (leaving out the reads aligned more than once, WGS
  pairs and Hi-C pieces alike) then pypolca, judged by `--polish_holdout` (10 %) of
  the pairs, held out of the polishing: where a polishing changed the draft,
  the draft's k-mers they lack that it removed, against those it made that they
  lack. The polishing that removed the most more than it made is kept, if one
  did. Only the changed k-mers count: thin held-out pairs, Hi-C's above all,
  miss many of a genome's k-mers by chance, which holds their QV far below the
  genome's and hides a polishing's gain in it. A
  pool whose Hi-C library was made without an enzyme (Micro-C) and that has no
  WGS library is not polished with short reads. `--sr_polisher none` skips the
  step.

## Chromosomes

Each species' screened contigs become its genome (milestone 3 of the
[plan](plan.md); [the parameters](parameters.md#chromosomes)): the pool split
again on them, each species scaffolded with its own Hi-C pairs (YaHS, told the
restriction motifs of the library's `enzymes`, from 1 kb up, then again on its
own scaffolds from 5 kb up, which joins what the first pass left apart),
each of YaHS's joins that its Hi-C pairs do not support cut
([`plexembler junctions --contigs`](cli.md#junctions)), and each join of two
contig ends that both hold a telomere ([`plexembler telomeres`](cli.md#telomeres),
the species' `telomere_repeat`, or the one found at its contigs' ends where it
is NA). YaHS's scaffolds and the contigs as they are are two candidates, one
kept by its joins, its chromosomes telomere to telomere, its karyotype against
`n_chromosomes` and its N50, or by the samplesheet's `scaffolder`
([`plexembler select --step scaffold`](cli.md#select)): a species whose
contigs already are its chromosomes stays unscaffolded. Then the scaffolds
named, the
chromosomes first ([`plexembler finalize`](cli.md#finalize)), and its Hi-C map
made on the genome (pairtools, cooler; its finest bin `--map_resolution`,
1 kb). A Micro-C library (`enzymes` `none`) scaffolds too, without motifs. A
species whose pool has no Hi-C library is not scaffolded: its genome is its
contigs, named the same way.

Each species' map then has its report, by
[chromosomix](https://chromosomix.app)'s command line (`chromosomix
mapreport`): its P(s), its coverage, its cis and trans contacts and the
contacts each bin size holds, read at `--map_resolution`, as one page beside
the map and as sections of MultiQC's report. chromosomix runs in its image
(`ghcr.io/js2264/chromosomix`) alone, having no conda package: conda's
profiles leave the report out ([Without a container
engine](#without-a-container-engine)), and `--skip_map_checks` leaves it out
anywhere.

The scaffolds are YaHS's, less the joins their pairs do not support: such a
join, a misjoin likely (two chromosomes joined through a repeat the assembly
collapsed), is cut, and its two sides are named as any other scaffold. A join
too thin to judge, where the pairs are too few to tell, is kept, unless it
joins two telomeres: near a chromosome's end, the pairs are too few to judge
a join, and YaHS, drawn by the contacts between telomeres (the Rabl
configuration), can join whole chromosomes end to end. The genome's telomeres
are reported, its chromosomes telomere to telomere among them, and any
telomeres left inside a sequence. No second scaffolder checks the first: look
at each species' map before trusting its chromosomes.

The pool is then split a third time, on the final genomes: each species' share
of each library, as its report and MultiQC give it, and its WGS pairs, kept as
its alignments on its genome, its depth's track ([expression and
tracks](#expression)).

## Annotation

Each species' genome is annotated (milestone 4 of the [plan](plan.md);
[the parameters](parameters.md#annotation)). The pooled RNA-seq libraries are
split between the species first, on their genomes (STAR, then
[`plexembler split --type rnaseq`](cli.md#split)): each species' pairs are its
evidence. Its repeats are found and masked (`--repeats repeatmodeler`), then
its genes predicted (`--gene_predictor`):

- **`braker`** (the default): BRAKER3, with the species' RNA-seq,
  `--orthodb_proteins` (OrthoDB's proteins of the fungi, `Fungi.fa.gz`, from
  [their partitions](https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/)),
  or both, as hints to AUGUSTUS's model of `--augustus_species`, without
  training: a yeast's genome holds too few genes and introns to train a model
  on (GeneMark-ET fails on a few dozen introns). With `--braker_train`,
  BRAKER3 trains GeneMark and AUGUSTUS on the species itself, for a species
  far from any model AUGUSTUS knows and rich in introns. A species with
  neither RNA-seq nor proteins is predicted by AUGUSTUS.
- **`augustus`**: AUGUSTUS ab initio, with `--augustus_species`, a species it
  was trained on (`augustus --species=help`), as close to yours as can be:
  `saccharomyces_cerevisiae_S288C` by default. Quick, and right for a species
  near one AUGUSTUS knows; BRAKER3 does better for the others.
- **`none`**: no genes.

The genes are named in the genome's order (`<species>_000010`, …) and their
proteins translated with the samplesheet's `genetic_code` (`1` when `NA`):
CUG is a sense codon in tables 1, 12 and 26 alike, so the gene structures do
not change, the proteins do. A wrong code shows as proteins with a stop codon
inside, which the run warns of.

**The genetic code.** With `--codetta_db`, Codetta
([Shulgina and Eddy 2021](https://doi.org/10.7554/eLife.71402)) infers each
species' nuclear code from its genome, the organelles left out: it aligns the
genome's six frames to a database of protein profiles and reads, for each
codon, the amino acid its aligned positions are.
[`plexembler code`](cli.md#code) names NCBI's table that fits it. A species
whose `genetic_code` is `NA` is translated with that table; for one that gives
its code, the run checks it, and warns when the genome fits another (the code
given is kept). The database is Codetta's Pfam (`Pfam-A_enone.tar.gz`, as
[Codetta's README](https://github.com/kshulgina/codetta) says), pressed with
`hmmpress` or not: `--codetta_db Pfam-A_enone.hmm`, its `.h3*` files beside
it. Codetta aligns every frame of the genome to every profile: count hours per
species.

**The annotation's checks.** BUSCO on each species' proteins; AGAT's
statistics of its genes (`agat_sp_statistics.pl`: genes, exons, introns,
lengths); and, with `--omamer_db` (OMAmer's `LUCA.h5`, from
[OMA's downloads](https://omabrowser.org/oma/current/)), OMArk: the share of
its clade's conserved gene families found (single, duplicated, missing) and of
its proteins that belong to its lineage, to another (contamination), or to
none. They are in the species' report.

**The genes' functions.** With `--eggnog_db` (eggNOG-mapper's data, a folder that
`download_eggnog_data.py` fills), eggNOG-mapper gives each gene its
orthologues' name, GO terms, KEGG orthologues, EC numbers and Pfam domains;
with `--interproscan_db` (InterProScan's data, its member databases),
InterProScan its
InterPro entries, Pfam domains and GO terms. Either or both are gathered in
one table per species ([`plexembler functions`](cli.md#functions)).

**The non-coding RNAs.** tRNAscan-SE finds the tRNAs, barrnap the rDNA
locus's rRNAs; with `--rfam_cm` (a folder holding Rfam's `Rfam.cm`, pressed
with `cmpress`, and `Rfam.clanin`, from
[Rfam's FTP](https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/)),
Infernal searches the genome for Rfam's families (`cmscan --cut_ga --rfam`):
snRNAs, snoRNAs, RNase P's and MRP's RNAs, the telomerase's.

**The mitochondrion's genes.** MFannot (`--mito_annotator mfannot`, the
default) annotates each species' mitochondrion, `<species>_chrM`, with the
yeast mitochondrial code (table 3): its proteins, their exons and introns, the
introns' ORFs, its rRNAs and tRNAs, as GFF3 and a table
([`plexembler mito`](cli.md#mito)). On the benchmark's yeasts, it finds the 8
proteins of S. cerevisiae's, S. paradoxus's and C. glabrata's mitochondria,
their RNase P RNA and most of their tRNAs; it misses some of the rRNAs (the
large one of S. cerevisiae and S. paradoxus, the small one of S. paradoxus).
It runs in its authors' image (`nbeck/mfannot`, of 2021, pinned), as root
under Docker and Podman (it needs a name for its user), its files then handed
back to yours; under Apptainer and Singularity, its task's folder is its
`/tmp`, which it would otherwise share with any other MFannot on the node.
`--mito_annotator none` leaves it out.

## Expression

Each species' read pairs of each pooled RNA-seq library (milestone 5 of the
[plan](plan.md); [the parameters](parameters.md#expression-and-tracks)) are
counted on its genes, and its counts and TPM written, genes by libraries, each
library named `<condition>_<replicate>` from the libraries' samplesheet. The
libraries' strandedness is `--rnaseq_strandedness`: `reverse` (dUTP, as
Illumina's stranded kits make them) by default, `forward`, or `unstranded`.
The counts are the species' own pairs, those the split gave it. The TPM are
Salmon's, within each species: each pooled library quantified against every
species' transcripts at once, their genomes as decoys, its library type found
from the reads, so that a read two species' genes could both explain is shared
between them by Salmon's EM, where the split gives it to neither; and
`<species>.ambiguous.tsv` gives each gene's share of its reads that another
species' transcripts could explain too. There is no differential expression:
the tables are made for it.

Each species' tracks go beside them: each RNA-seq library's coverage on each
strand, each WGS library's depth and the nanopore reads' depth, as bigWig.
The WGS pairs are the pool's, split a third time on the final genomes: each
species' own, kept as its alignments on its genome.

## Ploidy

Each species' ploidy, heterozygosity and aneuploidy (milestone 6 of the
[plan](plan.md); [the parameters](parameters.md#ploidy-options)) are weighed
on its final genome, three ways: each chromosome's copies, from the depth of its
nanopore reads and of each of its WGS libraries in windows of 10 kb
(mosdepth); its heterozygous sites' allele balance, Clair3's on its nanopore
reads (its model by chemistry, or `--clair3_model`, one of those Clair3's
package holds) and bcftools' on each WGS library; and Smudgeplot on its WGS
reads' k-mers, when they hold enough pairs one base apart
([`plexembler ploidy`](cli.md#ploidy)). The samplesheet's `ploidy` is checked
against each: the run's log for the species warns of an estimate that differs,
and of each chromosome gained or lost; its report and MultiQC's table give
them. A haploid's heterozygous sites are too few to fit: its balance says `1`,
haploid or homozygous. `--skip_ploidy` leaves the step out.

## Reports and the browser

Each species has its report (milestone 6): a page, its numbers as text, and its
row in MultiQC's General Statistics. The results open in
[chromosomix](https://chromosomix.app) through the store the run writes at
their top, `chromosomix.store.json`: connect the results folder in its app, or
put the results on a bucket and give the run their address
(`--browser_base https://…/results/`) to open them at chromosomix.app.

## The closest known genome

Each species' genome can be matched against a database of known genomes
(milestone 6; [the parameters](parameters.md#the-closest-known-genome)): its
k-mers against the database's genomes ([sourmash](https://sourmash.readthedocs.io)
`gather`), the genome that shares the most of them named its closest, with an
estimate of their identity (ANI) and, with the database's taxonomy, its
lineage. That genome's sequence is then downloaded from
[NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/), by its accession; the
species' genome is aligned to it (minimap2 `-x asm20`) and drawn against it
([`plexembler dotplot`](cli.md#dotplot)): the chromosomes the two genomes share
make a diagonal, and an inversion, a translocation or a fusion stands out of
it. The dotplot is in the species' report too.

The step runs by default, in one of sourmash's
[prepared databases](https://sourmash.readthedocs.io/en/latest/databases.html):
the reference genomes of NCBI's fungi (January 2025, 173 MB), and, for the
lineages, the taxonomy of NCBI's eukaryotes (4 MB), which `sourmash tax
annotate` reads. Both are downloaded once, at the start (`SOURMASH_DOWNLOAD`,
[aria2](https://aria2.github.io)). `--sourmash_db` and `--sourmash_taxonomy`
give others, each a URL, downloaded the same way, or a file, read where it is:
sourmash's databases of other eukaryotes (plants, vertebrates, …), or the same
ones downloaded beforehand, which a run without network needs:

```bash
curl -LO 'https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-euks-2025.01/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip'
curl -LO 'https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-euks-2025.01/ncbi-eukaryotes.2025.01.lineages.csv'
```

```bash
nextflow run js2264/plexembler -profile docker \
    --input species.csv --libraries libraries.csv --outdir results \
    --sourmash_db ncbi-euks-fungi-2025.01.dna.k=51.sig.zip \
    --sourmash_taxonomy ncbi-eukaryotes.2025.01.lineages.csv
```

A taxonomy is CSV or SQLite (`.sqldb`), with a column for each of its ranks;
without one (`sourmash_taxonomy: null` in a params file), the closest genomes
have no lineage. `--skip_closest_genome` leaves the step out, and its downloads
with it.

These sketches are of 51-mers (`--sourmash_ksize 51`, the default): for a
yeast's genome, a search reaches genomes down to about 90 % identity. sourmash's
older GenBank databases (2022.03; `genbank-2022.03-fungi-k21.zip`, `-k31.zip`,
`-k51.zip`, and `genbank-2022.03-fungi.lineages.csv.gz`) have fewer genomes but
shorter k-mers, which reach further: `--sourmash_ksize 21` finds genomes down to
about 80 %. A species far from every genome of the database has no match, and
no dotplot: the run says so.

A database given as a file is read where it is; the closest genome's
sequence is downloaded from NCBI, and that download never fails the run. A species whose
sequence cannot be downloaded (a node without network, an accession NCBI does
not know, a database of your own genomes, whose names are not NCBI's
accessions) gets a warning in the run's log, its table says why (`sequence`:
`offline`, `not_found`, `not_ncbi`), and it has no dotplot; the rest of the
run goes on. On a cluster whose nodes have no network, the download can run on
the login node ([the network](#the-network)).

## The network

A run reads its samplesheets, reads and databases where they are. Besides its
containers or conda environments, which come at the start, these steps
download:

| Step | What it downloads | Without network |
|---|---|---|
| `BUSCO_DOWNLOAD` | BUSCO's lineages, once, when every species' is named | `--busco_db`, a folder of them downloaded beforehand; or the step on the login node |
| `SOURMASH_DOWNLOAD` | sourmash's database and its taxonomy, once, when given as URLs (by default) | `--sourmash_db` and `--sourmash_taxonomy`, files downloaded beforehand; the step on the login node; or `--skip_closest_genome` |
| `BUSCO_BUSCO`, `BUSCO_PROTEINS` | The lineages BUSCO chooses, when it is to choose (`auto_euk`) | `--busco_db`, with every lineage BUSCO may choose (`busco --download eukaryota`) |
| `MEDAKA` | A model Medaka does not come with: R9's, `r941_min_sup_g507`, or a `--medaka_model` of its own (it comes with four of R10.4.1's, the default `r1041_e82_400bps_sup_v5.2.0` among them) | Network on the node that polishes such a species; or `--ont_polisher none` |
| `PLEXEMBLER_CLOSEST` | The closest genome's sequence, from NCBI | A warning, and no dotplot: the run goes on |
| `OMARK` | NCBI's taxonomy (ete3's `taxa.sqlite`), at each run, with `--omamer_db` | Network on the node that runs it; or no `--omamer_db` |

Behind a proxy, as on a cluster whose nodes reach the internet only through
one (Institut Pasteur's Maestro), the steps reach it as your shell does:
Nextflow starts each Apptainer or Singularity container with an emptied
environment, and the pipeline passes `http_proxy`, `https_proxy`, `no_proxy`
and their upper-case names into it, those set. Docker's containers do not get
your shell's variables: pass them in a config of your own,
`docker.envWhitelist = 'https_proxy,no_proxy'`, with a proxy they can reach.

On a cluster whose nodes have no network but whose login node does, run the
downloads there, with a configuration of your own (`-c downloads.config`):

```groovy
process {
    withName: 'BUSCO_DOWNLOAD|SOURMASH_DOWNLOAD|PLEXEMBLER_CLOSEST' {
        executor = 'local'
    }
}
```

## Parameters

Give parameters on the command line (`--ont_max_depth 50`) or in a params
file (`-params-file params.yaml`). Numbers and booleans are typed: a value
that is not one (`--ont_max_depth fifty`) stops the run at its start, and
`--braker_train false` is false. A parameter the pipeline does not have, on
the command line or in a params file, stops the run too, so a typo is caught
before anything runs.

A config given with `-c` holds the run's resources, executor and containers
([compute](guides/compute.md)), not its parameters. The pipeline's own config
reads some parameters as it loads, before a `-c` file: `--publish_dir_mode`,
`--save_ont_reads` and `--save_split_reads` given there are not seen. And
`$NXF_HOME/config` (`~/.nextflow/config`) loads before the pipeline's defaults,
which override its parameters: a `--busco_db` set there is unset again.

## Profiles

`-profile` takes a container engine (`docker`, `apptainer`, `singularity`,
`podman`, `charliecloud`), conda (`conda`, `mamba`, `micromamba`), an
institution's profile from [nf-core/configs](https://nf-co.re/configs/),
`maestro` for Institut Pasteur's Maestro (SLURM and Apptainer:
[compute](guides/compute.md#on-institut-pasteurs-maestro)), and `gpu` for the
steps that can use one. They combine: `-profile apptainer,gpu`. The
[guide on compute](guides/compute.md) says which to use on a workstation and
on a cluster.

### Without a container engine

`-profile conda`, `mamba` or `micromamba` runs each step in a conda
environment, from conda-forge and bioconda, which Nextflow makes at the step's
first run and keeps: conda, mamba or micromamba is then all the steps need.
micromamba, a single executable, is the lightest:

```bash
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C ~/.local bin/micromamba
uvx --from 'plexembler[java]' plexembler run -profile micromamba --gene_predictor augustus \
    --input species.csv --libraries libraries.csv --outdir results
```

The first line puts micromamba in `~/.local/bin`, which uv's installer puts on
`PATH` ([installation](installation.md#with-uv)); `osx-arm64` for an Apple
silicon Mac.

- **Five steps have no conda environment.** The pipeline refuses three of
  them with conda at its start: BRAKER3, `--gene_predictor braker`, the
  default, which its authors support in their container alone (choose
  `augustus`); `dorado polish`, `--ont_polisher dorado` (choose `medaka`); and
  Codetta, which plexembler's image holds, `--codetta_db` (leave it out). The
  other two, each map's report by chromosomix and MFannot, conda's profiles
  leave out (`--skip_map_checks` is on, `--mito_annotator` is `none`), and
  they refuse `--skip_map_checks false` and `--mito_annotator mfannot`.
- **The first run makes the environments**, some 35 and 12 GB for the test
  profile, which takes a while; the next runs reuse them. On a cluster, keep them on shared
  storage (`export NXF_CONDA_CACHEDIR=/shared/conda`), made where there is
  network. They are made as their steps start, several at a time, a GB or two
  of memory each: on a small machine, `-queue-size 2` makes them two at a
  time.
- **Containers are what CI tests every pull request with** (Docker); conda's
  environments, every week, on the test profile. They are nf-core's, the
  containers' tools at their versions, but solved on your machine.

`-profile test` runs on two species of a few dozen kilobases, from
`tests/data/`: the plumbing, in a few minutes. `-profile test_full` runs on
the benchmark pool's easy set, three yeasts of three chromosomes each and
their pool, simulated, read from its data release on GitHub: the whole
pipeline on a pool whose truth is known, in two to three hours on 4 CPUs. The
benchmark checks what it makes ([the benchmarks](https://js2264.github.io/plexembler/benchmarks/),
`benchmarks/README.md`).

## Releases

Pin a release, so that a run can be made again as it was:

```bash
nextflow run js2264/plexembler -r v0.5.0 -profile docker \
    --input species.csv --libraries libraries.csv --outdir results
```

`plexembler run` pins it already: plexembler 0.5.0 runs `-r v0.5.0`.

A release candidate, `v0.6.0rc1`, is a release published to be tried before it
is out: GitHub and PyPI mark it a pre-release, and `latest` never names its
image. Pin a release for a run that is to be made again.

plexembler stays at 0.x ([plan](plan.md#versions-0x-for-good)): a patch
release (0.5.1) only fixes; a minor release (0.6.0) adds steps, and may change a
parameter, a column or an output, which its [changelog](changelog.md) says
under *Breaking changes*, with a page on moving a run to it.

## Running it again

`-resume` reuses every step whose inputs and code did not change. A pool's
deconvolution waits for every species of the pool: a species added to a pool
reruns the pool's deconvolution, and the steps after it, for every species of
the pool.
