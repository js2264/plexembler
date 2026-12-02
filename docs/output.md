# Outputs

Everything goes under `--outdir`, in three places: one folder per **species**,
one per **pool**, and the run's own files. The tree below is the one the
pipeline is built towards ([implementation plan](plan.md)); a path marked
*(now)* is written today.

```text
<outdir>/
├── chromosomix.store.json   (now) every species' map, genome and tracks, for chromosomix
├── species/<species>/
│   ├── assembly/      (now) <species>.assembly.fa.gz: the kept contigs, polished;
│   │                  the table of candidates
│   ├── genome/        (now) <species>.fa.gz (+ .fai, .gzi), <species>.agp,
│   │                  <species>.chrom.sizes, <species>.names.tsv,
│   │                  <species>.softmasked.fa, qc/ (its telomeres, centromeres
│   │                  and ploidy among its checks); later <species>.chrM.fa.gz
│   ├── annotation/    (now) <species>.gtf.gz, <species>.gff3.gz, <species>.proteins.faa.gz,
│   │                  <species>.cds.fna.gz, <species>.transcripts.fasta,
│   │                  <species>.genes.tsv, <species>.functions.tsv, repeats/, ncrna/,
│   │                  qc/, genetic_code/, functions/, mitochondrion/
│   ├── rnaseq/        (now) <species>.<library>.bam (+ .bai): its pairs of each pooled
│   │                  RNA-seq library, on its genome
│   ├── hic/           (now) <species>.mcool, <species>.pairs.gz and their stats; qc/,
│   │                  the map's report (chromosomix); later <species>.hic,
│   │                  <species>.pretext, maps (PNG)
│   ├── expression/    (now) <species>.counts.tsv, <species>.tpm.tsv (Salmon's),
│   │                  <species>.ambiguous.tsv: genes × RNA-seq libraries
│   ├── closest/       (now) its closest known genomes, and its dotplot
│   │                  against the first: <species>.closest.tsv, <species>.dotplot.svg
│   ├── variation/     heterozygous sites, ploidy and per-chromosome depth
│   ├── tracks/        (now) coverage of the RNA-seq, by strand, and the WGS
│   │                  libraries' and the nanopore reads' depth (bigWig)
│   ├── contigs/       (now) <species>.contigs.fa.gz: screened, its organelle named
│   │                  <species>_chrM; then polished with its short reads (polish/)
│   ├── polish/        (now) the short-read polishing's choice; the Hi-C reads' digestion
│   ├── candidates/    assembly/<assembler>/, polish/, scaffold/yahs/, scaffold/contigs/ and genes/ (now):
│   │                  every candidate, its checks; later every scaffolder's, with its map
│   ├── estimates/     (now) what the samplesheet left NA: the genome size (LRGE);
│   │                  the k-mer spectrum's fit (GenomeScope2)
│   ├── reads/         (now, with --save_ont_reads) the nanopore reads as assembled
│   ├── qc/            nanoplot/ and filtlong/ (now), OMArk, contamination, …
│   ├── <species>.chromosomix.json   the species' view: map, genome, genes, tracks (to come)
│   └── <species>.report.html, .report.txt, .report_mqc.yaml (now)
├── pools/<pool>/
│   ├── <pool>.report.html, .report.txt, .report_mqc.yaml (now)
│   ├── qc/            fastqc/ (now): the pooled libraries
│   ├── ani/           (now) the identity between the pool's species (skani)
│   ├── deconvolution/ (now) each library split between the species, on their
│   │                  contigs/, their screened/ contigs and their final genome/:
│   │                  their shares, ambiguous pairs, pairs between species, epsilon
│   ├── screen/        (now) each contig's verdict: kept, moved, dropped, organelle
│   ├── expression/    (now) salmon/: each RNA-seq library's quantification (Salmon)
│   ├── hic/           (now) the pool's map, a .metacool whose genomes are its
│   │                  species, on its contigs (as assembled, and as screened)
│   │                  and on its final genomes; qc/
│   └── comparative/   orthogroups, species tree, synteny
├── multiqc/           multiqc_report.html (now): every step, every species and pool
└── pipeline_info/     (now) software versions, Nextflow's reports, parameters
```

The results open in [chromosomix](https://chromosomix.app) as they are: connect
the results folder (or open `chromosomix.store.json` once the results are on a
bucket), and each species is a card with its view.

## Now

### Nanopore reads

A species' runs become one FASTQ (Dorado's BAMs converted, their tags kept),
filtered by length and quality (chopper) and capped at `--ont_max_depth` times
the genome size (Filtlong, the longest and best reads kept).

- `species/<species>/qc/nanoplot/`: [NanoPlot](https://github.com/wdecoster/NanoPlot)'s
  report and statistics of the reads as they came, its runs together
  (`<species>_NanoPlot-report.html`, `<species>_NanoStats.txt`). Their median
  quality tells the chemistry when the samplesheet's is NA.
- `species/<species>/qc/filtlong/<species>.log`: what the cap kept.
- `species/<species>/estimates/`, for what the samplesheet left NA:
  `<species>.lrge.txt`, the genome size [LRGE](https://github.com/mbhall88/lrge)
  estimated from the reads, in bases, and its log with its 95 % interval; and,
  for every species, `genomescope2/`, [GenomeScope2](https://github.com/tbenavi1/genomescope2.0)'s
  fit of the nanopore reads' k-mer spectrum as a diploid's (`<species>_summary.txt`,
  plots). Read it with care: nanopore errors look like heterozygous k-mers, so
  a haploid species fits with a heterozygosity of about its reads' error rate,
  1 to 3 %; a heterozygous species, above. Milestone 2 fits each species' own
  short reads instead. A spectrum it cannot fit leaves no file, not a failed
  run.
- `species/<species>/reads/<species>.ont.fastq.gz`, with `--save_ont_reads`:
  the reads as they were assembled.

### Contigs

Every assembler of `--assemblers` makes a candidate; each is named after its
species ([`plexembler rename`](cli.md#rename)), polished with the species'
nanopore reads (Medaka, or `dorado polish`), and checked; one is kept by
[`plexembler select`](cli.md#select), or by the samplesheet's `assembler`.

- `species/<species>/assembly/`: the kept contigs, polished,
  `<species>.assembly.fa.gz`; the table of candidates,
  `<species>.assembly.selection.tsv` ([format](formats.md#selection-table)),
  its MultiQC table and the command's log.
- `species/<species>/candidates/assembly/<assembler>/`, for each candidate:
    - `<species>.<assembler>.contigs.fa`, its contigs named after the species,
      before polishing, a circle the assembler wrote as copies of itself cut
      to one copy, and their names' table (`.contigs.names.tsv`: the copies
      cut, and which contigs are circular; [format](formats.md#names-table));
    - `<species>.<assembler>.polished.fa.gz`, the polished contigs;
    - the assembler's own files: Flye's graph (`.assembly_graph.gfa.gz`),
      contig table (`.assembly_info.txt`), log and parameters; hifiasm's
      primary contigs' graph (`.bp.p_ctg.gfa`) and log;
    - `qc/gfastats/`: contiguity, [gfastats](https://github.com/vgl-hub/gfastats);
    - `qc/busco/`: [BUSCO](https://busco.ezlab.org)'s short summary
      (`short_summary.*.txt`, `.json`), batch summary and log;
    - `qc/merqury/`: [Merqury](https://github.com/marbl/merqury)'s QV
      (`<species>.<assembler>.wgs.qv` against the pool's WGS k-mers, or `.ont.qv`
      against the species' nanopore k-mers when the pool has no WGS library),
      its completeness against the species' nanopore k-mers
      (`.ont.completeness.stats`), and its spectra.

### Identity between the species of a pool

`pools/<pool>/ani/`, for a pool of two species or more:
[skani](https://github.com/bluenote-1577/skani)'s pairs of the kept contigs
(`<pool>.tsv`), and [`plexembler ani`](cli.md#ani)'s matrix (`<pool>.ani.tsv`),
pairs with their verdicts (`<pool>.ani_pairs.tsv`,
[format](formats.md#identity-pairs)), MultiQC table and log. A pair above
95 % is too close for the pool's short reads to be split well, and the run
says so.

### Pooled libraries

`pools/<pool>/qc/fastqc/`: [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)'s
report of each read of each pooled library (`<library>_1_fastqc.html`,
`<library>_2_fastqc.html`), the library's runs together.

### The pool, split

`pools/<pool>/deconvolution/contigs/`: each WGS and Hi-C library of the pool,
aligned to every species' contigs at once (bwa-mem2) and split between the
species by [`plexembler split`](cli.md#split): `<pool>.<library>.split.tsv`,
each species' pairs, share, held-out pairs and duplicates;
`<pool>.<library>.split.json`, every number, with the ambiguous pairs of each
pair of species, the pairs between species and, for Hi-C, the random-ligation
rate epsilon; `<pool>.<library>.contacts.tsv` (Hi-C), the unique pairs between
contigs; and the command's log. Each species' split reads go to the steps
that need them, and are kept only with `--save_split_reads`:
`pools/<pool>/deconvolution/<contigs or screened>/reads/<species>.<library>_R{1,2}.fastq.gz`,
and the pairs held out of the polishing, `<species>.<library>.holdout_R{1,2}.fastq.gz`.

The pool is split again once its contigs are screened, in
`pools/<pool>/deconvolution/screened/`, with the same files: the pairs each
species is polished and scaffolded with. In the first, a species whose DNA
another species' contigs hold (bleed-through, assembled) loses those pairs,
ambiguous between the two: on the benchmark's easy set, *N. glabratus* had
4,794 of the WGS library's pairs in the first split, and 326,616 in the
second.

And a third time on the final genomes, in `pools/<pool>/deconvolution/genome/`,
with the same tables: each species' share of each library, in its report and in
MultiQC, is that third split's. Each species' WGS pairs are kept there as its
alignments on its genome, its depth's track (`species/<species>/tracks/`), and
Hi-C's pairs are counted alone: no FASTQ, no pair held out.

### The pool's Hi-C map

`pools/<pool>/hic/`: every Hi-C pair of the pool, those between species
included, on every species' contigs (`<pool>.contigs.metacool`) and on their
final genomes (`<pool>.genome.metacool`): each library's pairs from its
alignment for the split, parsed and deduplicated as each species' map's are
(pairtools), binned at `--map_resolution`, a map whose genomes are the species
([metacooler](https://github.com/js2264/metacooler) `create pairs`, each
contig's species its name's first word), which chromosomix opens as it opens a
metagenome's; and `<pool>.<stage>.contigs.tsv`, each contig's species.
`<pool>.screened.metacool` is the contigs' map with each contig in the species
the screen gave it (metacooler `reassign`; its contacts are not binned again): a
moved contig in its new species, under its old name, and a dropped one in none
(`__unbinned__`).
`pools/<pool>/hic/qc/`: its checks (metacooler): `<pool>.<stage>.qc.json` and
`.qc.species.tsv`, its contacts' quality, species by species; `.ps.tsv` and
`.ps.svg`, each species' contact probability against distance, P(s);
`.network.tsv`, the contacts between species, the noise between them; and its
report (`.report.txt`, `.report.html`), the final genomes' a row of MultiQC's.

### Short-read polishing

Each species' screened contigs (below), polished with its own short reads, of
the pool's second split, on the screened contigs: its WGS pairs, or, when its
pool has no WGS library, its Hi-C reads cut at their junctions
([`plexembler digest`](cli.md#digest)). Polypolish, then pypolca; the one kept
is the one whose changes the pairs held out of the polishing favour the most,
if they favour one: the draft's k-mers they lack that it removed, against those
it made that they lack.

- `species/<species>/polish/`: the choice, `<species>.polish.selection.tsv`
  ([format](formats.md#selection-table)), the kept sequence
  (`<species>.polish.fa.gz`), and, for Hi-C, the digestion's numbers
  (`<species>.digest.json`: the reads with 0, 1 and 2 or more junctions, a
  measure of the library's ligation).
- `species/<species>/candidates/polish/`: Polypolish's and pypolca's
  sequences (`<species>.polypolish.fasta`, `<species>.pypolca.fasta`), pypolca's
  changes (`<species>.pypolca.vcf`) and report (`<species>.pypolca.report`),
  their changed k-mers (`qc/kmers/<species>.<polishing>.kmers.tsv`:
  `fixed` and `introduced`), and their QVs and the draft's
  (`qc/merqury/*.holdout.qv`).

### The contig screen

[`plexembler screen`](cli.md#screen) weighs each contig's nanopore depth by
species, its identity to the other species' contigs (and, for a haploid
species, to its own longer contigs) and its Hi-C contacts.

- `pools/<pool>/screen/<pool>.screen.tsv`: each contig's signals, verdict
  (`keep`, `move`, `drop`, `organelle`), new name and reason.
- `species/<species>/contigs/<species>.contigs.fa.gz`: the species' contigs
  after the screen, those moved in from another species included, its
  mitochondrion named `<species>_chrM`: what is polished with its short reads
  (`species/<species>/polish/<species>.polish.fa.gz`), then scaffolded.

### The genome

The pool is split again, on the screened contigs
(`pools/<pool>/deconvolution/screened/`, as above), and each species is
scaffolded with its own Hi-C pairs: aligned to its contigs (bwa-mem2, each
mate on its own), then [YaHS](https://github.com/c-zhou/yahs), told the
library's restriction motifs, twice: the second pass on the first's scaffolds,
which joins what the first left apart. Each of YaHS's joins is scored by the
same pairs, on the contigs, against the species' contact decay
([`plexembler junctions --contigs`](cli.md#junctions)), a join of two contig
ends that each hold a telomere unsupported whatever its pairs, and each join
they do not support is cut: its scaffold's two sides become two scaffolds.
YaHS's scaffolds, so cut, and the contigs as they are, are two candidates,
each finished as a genome and its telomeres found: one is kept by its joins,
its chromosomes telomere to telomere (each join in them supported), the
number of its scaffolds of `--min_chromosome` bases or more against the
samplesheet's `n_chromosomes`, and its N50, or by the samplesheet's
`scaffolder` ([`plexembler select --step scaffold`](cli.md#select)), and
finished again as the species' genome. A species whose contigs already are
its chromosomes stays unscaffolded. The telomeres are found before: the
species' telomeric repeat, the
samplesheet's `telomere_repeat` or, where it is NA, chosen among the
candidates [tidk](https://github.com/tolkit/telomeric-identifier) `explore`
finds near the contigs' ends, then its tracts at each contig's ends and inside
([`plexembler telomeres`](cli.md#telomeres)). [`plexembler finalize`](cli.md#finalize) names
the scaffolds: the chromosomes, longest first, the samplesheet's
`n_chromosomes` of them, or every scaffold of `--min_chromosome` bases or more;
the mitochondrion; the unplaced. A species of a pool without Hi-C is finished
from its contigs, named the same way.

- `species/<species>/genome/`: the genome, `<species>.fa.gz` (bgzipped, with
  its `.fai` and `.gzi`); its sizes, `<species>.chrom.sizes`; the table of
  names, `<species>.names.tsv` ([format](formats.md#genome-names)); the AGP,
  `<species>.agp`, in the new names (scaffolded species); the command's log;
  and `<species>.scaffold.selection.tsv`, the scaffolding's candidates, their
  numbers, the one kept and why ([format](formats.md#selection-table)).
- `species/<species>/genome/qc/`: gfastats, BUSCO and Merqury, as for each
  candidate above; and `junctions/`, each join of the scaffolds scored by its
  Hi-C pairs against the species' contact decay
  ([`plexembler junctions`](cli.md#junctions): `<species>.junctions.tsv`, a
  row per join, `supported`, `unsupported` or `thin`); and `telomeres/`, its
  telomeres, found with the repeat its contigs' were
  ([`plexembler telomeres`](cli.md#telomeres)): `<species>.telomeres.tsv`, each
  sequence's telomere at its start and at its end and its internal tracts, its
  chromosomes telomere to telomere where it has both;
  `<species>.telomeres.bed`, every tract, a track of the browser's; and
  `<species>.telomere_repeat.tsv`, the repeat. A G-rich tract followed by a
  C-rich one inside a sequence is two chromosome ends joined, which its log
  warns of. And `centromeres/`, its chromosomes' centromeres, where their
  contacts with each other peak together, as a yeast's nucleus clusters them
  ([`plexembler centromeres`](cli.md#centromeres)): `<species>.centromeres.tsv`,
  each chromosome's centromere, its interval, its support and its verdict
  (`centromere`, `dicentric`: two chromosomes joined, which its log warns of,
  or `uncertain`), and `<species>.centromeres.bed`, a track of the browser's.
  Without a Rabl configuration in the Hi-C (too few pairs, or cells out of
  it), none is found: each chromosome's row says `none`, and the log says why.
  And `ploidy/`, its ploidy, heterozygosity and aneuploidy
  ([`plexembler ploidy`](cli.md#ploidy); off with `--skip_ploidy`):
  `<species>.ploidy.tsv`, each chromosome's and organelle's depth and copies by
  library (mosdepth, in windows of 10 kb: the nanopore reads, `ont`, and each
  WGS library, `wgs`, or its ID when the species has several), its
  heterozygous sites and their allele balance by caller, and its aneuploidy
  (`gain`, `loss`, `none`, `uncertain`); `<species>.allele_balance.tsv`, the
  heterozygous sites by their balance; `<species>.ploidy.json`, each verdict
  and its evidence; the variants themselves, Clair3's on the nanopore reads
  (`<species>.ont.vcf.gz`, its model by chemistry, `--clair3_model`) and
  bcftools' on each WGS library (`<species>.<source>.vcf.gz`), with their
  indexes; and `smudgeplot/`, Smudgeplot's plots and report from the WGS
  reads' k-mers (FastK), when they hold 100 rows or more of pairs one base
  apart (a haploid's hold too few) and Smudgeplot finds a smudge among them:
  where it finds none, it fails, and the run goes on without it.
- `species/<species>/candidates/scaffold/telomeres/`: the contigs'
  telomeres, which the joins are weighed against (`<species>.telomeres.tsv`,
  as the genome's), tidk explore's candidate repeats
  (`<species>.tidk.explore.tsv`, where the samplesheet gives none), and the
  repeat chosen among them (`<species>.telomere_repeat.tsv`: each candidate's
  ends where its tracts point outwards and inwards).
- `species/<species>/candidates/scaffold/yahs/`: YaHS's scaffolds and AGP of
  each pass, in its names (the first's, `<species>.yahs_scaffolds_final.fa` and
  `.agp`; the second's, the genome's before its cuts,
  `<species>.yahs_rescaffold_scaffolds_final.fa` and `.agp`), and their logs;
  and YaHS's candidate, finished as the genome would be (`<species>.fa.gz`,
  its sizes, names and AGP), its telomeres in `telomeres/`.
- `species/<species>/candidates/scaffold/contigs/`: the contigs' candidate,
  finished the same way, its telomeres in `telomeres/`.
- `species/<species>/candidates/scaffold/centromeres/`: the centromeres of
  YaHS's scaffolds (`<species>.centromeres.tsv`, as the genome's above), from
  the pairs on the contigs: a scaffold holding two is two chromosomes joined,
  and the join between them likeliest their fusion is cut.
- `species/<species>/candidates/scaffold/junctions/`: each join of YaHS's
  second pass scored, in its names (`<species>.junctions.tsv`, as the genome's
  above); those `unsupported` are the ones cut, and the genome's log
  (`species/<species>/genome/`) lists them. A scaffold cut once is two in the
  table of names, `scaffold_1.1` and `scaffold_1.2` its `original_name`.

The genome is what YaHS makes of the contigs, its unsupported joins cut and
otherwise uncurated: a join too thin to judge stays (unless a contig of five
windows or more fits it reversed, it joins two telomeres, or it is the likeliest
fusion between a scaffold's two centromeres), the chromosomes are its
longest scaffolds whatever they hold. The joins' scores say where to look
first, on the map, and a chromosome with two centromeres, where two were
joined.

### Hi-C maps

Each species' Hi-C pairs, aligned to its genome (bwa-mem2), parsed, sorted
and deduplicated ([pairtools](https://github.com/open2c/pairtools): each
mate's unique 5' alignment, MAPQ 30 or more), binned at `--map_resolution`
and zoomed out, balanced ([cooler](https://github.com/open2c/cooler)).

- `species/<species>/hic/<species>.mcool`: the map, every resolution from
  `--map_resolution` up, balanced; chromosomix and HiGlass open it.
- `species/<species>/hic/<species>.pairs.gz`: the unique pairs, in the
  [4DN pairs format](https://github.com/4dn-dcic/pairix/blob/master/pairs_format_specification.md),
  and their numbers (`<species>.pairs.stat`); the parse's numbers, duplicates
  included (`<species>.pairsam.stat`).
- `species/<species>/hic/qc/<species>_<resolution>.mapreport.report.html`:
  the map's report, by [chromosomix](https://chromosomix.app)'s command line
  ([`chromosomix mapreport`](https://doc.chromosomix.app/analyses/mapreport/)),
  read at `--map_resolution`: its contacts and their cis, trans and cis
  ≥ 10 kb shares, its P(s) and its slope, its coverage, and the contacts each
  bin size holds, from the finest up. Its tables beside it
  (`<species>_<resolution>.mapreport.report-*.tsv`), and its sections in
  MultiQC's report, the map named `<species>_<resolution>`. Not under conda's
  profiles, and not with `--skip_map_checks` ([usage](usage.md#chromosomes)).

### The pooled RNA-seq, split

Each pooled RNA-seq library, aligned by [STAR](https://github.com/alexdobin/STAR)
to its pool's genomes at once (introns capped at 5 kb), and split between the
species by [`plexembler split --type rnaseq`](cli.md#split): each species' pairs
are the alignments they were, on its genome already.

- `species/<species>/rnaseq/<species>.<library>.bam` (and `.bai`): the
  species' pairs of the library, sorted.
- `pools/<pool>/deconvolution/rnaseq/`: each library's split, as for the WGS
  and Hi-C libraries, and STAR's report of each (`star/<library>.Log.final.out`).

### Annotation

Each species' repeats, found de novo by
[RepeatModeler2](https://github.com/Dfam-consortium/RepeatModeler) and masked
soft by [RepeatMasker](https://www.repeatmasker.org) (`--repeats`); its genes,
predicted by [BRAKER3](https://github.com/Gaius-Augustus/BRAKER) (`--fungus`)
with its RNA-seq alignments and `--orthodb_proteins`, or by
[AUGUSTUS](https://github.com/Gaius-Augustus/Augustus) ab initio with
`--augustus_species` when it has neither; named and written by
[`plexembler genes`](cli.md#genes), translated with its genetic code, the
samplesheet's or [Codetta](https://github.com/kshulgina/codetta)'s; its
tRNAs, rRNAs and other non-coding RNAs; its genes' functions; its
mitochondrion's genes; and the annotation's checks.

- `species/<species>/annotation/`: the genes, `<species>.gff3.gz` and
  `<species>.gtf.gz`, named `<species>_000010`, … in the genome's order; the
  proteins, `<species>.proteins.faa.gz`, translated with the species'
  `genetic_code`; the CDS, `<species>.cds.fna.gz`; the table of genes,
  `<species>.genes.tsv`; its MultiQC table and the command's log.
- `species/<species>/annotation/repeats/`: RepeatModeler's families
  (`<species>.families.fa`, `.stk`, `.log`), RepeatMasker's table and its repeats (`<species>.out`,
  `.tbl`, `.gff`).
- `species/<species>/genome/<species>.softmasked.fa`: the genome, its repeats in
  lower case.
- `species/<species>/annotation/ncrna/`: [tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE)'s
  tRNAs (`trnascan/<species>.tsv`, `.gff`, `.stats`) and
  [barrnap](https://github.com/tseemann/barrnap)'s rRNAs (`barrnap/<species>.gff`).
  With `--rfam_cm`, [Infernal](http://eddylab.org/infernal/)'s hits of Rfam's
  families (`rfam/<species>.rfam.tbl.gz`, `.txt.gz`: cmscan's table and its
  alignments).
- `species/<species>/annotation/genetic_code/`, with `--codetta_db`:
  Codetta's inference (`<species>.codetta.genetic_code.out`) and the table it
  fits, `<species>.genetic_code.tsv` ([format](formats.md#genetic-code)), and
  the command's log.
- `species/<species>/annotation/<species>.functions.tsv`, with `--eggnog_db`
  or `--interproscan_db`: each gene's functions
  ([format](formats.md#functions-table)); in `functions/`, eggNOG-mapper's
  own (`eggnog/<species>.emapper.annotations`, `.seed_orthologs`, `.hits`)
  and InterProScan's (`interproscan/<species>.interproscan.tsv`).
- `species/<species>/annotation/mitochondrion/`: the mitochondrion's genes,
  by [MFannot](https://github.com/BFL-lab/Mfannot) (`--mito_annotator
  mfannot`): `<species>.mito.gff3` and `<species>.mito.tsv`
  ([format](formats.md#mito-table)), MFannot's masterfile
  (`<species>.mfannot.new`) and log.
- `species/<species>/annotation/qc/busco/`: BUSCO on the proteins.
- `species/<species>/annotation/qc/agat/`: AGAT's statistics of the genes
  (`<species>.agat.stats.txt`).
- `species/<species>/annotation/qc/omark/`, with `--omamer_db`:
  [OMArk](https://github.com/DessimozLab/OMArk)'s summary
  (`<species>.omark.sum`: the completeness and the consistency of the
  proteins), its results (`<species>_omark/`) and OMAmer's placements
  (`<species>.omamer`).
- `species/<species>/candidates/genes/`: the predictor's own files
  (`braker3/braker.gtf`, `.aa`, `.codingseq`, `.log`; `augustus/<species>.augustus.gff3`).

### Expression and tracks

Each species' read pairs of each pooled RNA-seq library, counted on its genes
by [featureCounts](https://subread.sourceforge.net) (exons, by gene,
`--rnaseq_strandedness`); and each pooled library quantified by
[Salmon](https://combine-lab.github.io/salmon/) against its pool's transcripts
(each species' spliced by [gffread](https://github.com/gpertea/gffread)),
every species' genome as decoy, its library type found from the reads: its EM
shares a read two species' genes could both explain, a pair the split leaves
out. The tables are written by [`plexembler expression`](cli.md#expression).

- `species/<species>/expression/<species>.counts.tsv`: the pairs, genes by
  libraries, each library's column named `<condition>_<replicate>`, after each
  gene's length.
- `species/<species>/expression/<species>.tpm.tsv`: the TPM, Salmon's, within
  the species: each gene's, as a share of the species' genes', times a million.
- `species/<species>/expression/<species>.ambiguous.tsv`: each gene's share of
  the reads it could explain that another species' transcripts could explain
  too (Salmon's equivalence classes), by library.
- `species/<species>/annotation/<species>.transcripts.fasta`: each transcript's
  spliced sequence, which Salmon quantifies.
- `pools/<pool>/expression/salmon/<library>/`: Salmon's quantification of
  each pooled library: `quant.sf` (transcripts), `quant.genes.sf` (genes),
  `lib_format_counts.json` (the library type it found), `aux_info/` (its
  equivalence classes, `eq_classes.txt.gz`), and MultiQC's section.
- `species/<species>/expression/featurecounts/`: featureCounts' table and its
  summary.
- `species/<species>/tracks/`: [deepTools](https://deeptools.readthedocs.io)'
  bigWigs: each library's coverage of the genes on each strand, in counts per
  million (`<species>.<library>.forward.bigWig`, `.reverse.bigWig`); each WGS
  library's depth on the genome, its pairs split on the final genomes
  (`<species>.<library>.bigWig`); and the nanopore reads' depth on the genome
  (`<species>.ont.bigWig`).

### The closest known genome

Unless `--skip_closest_genome` ([usage](usage.md#the-closest-known-genome)),
each species' genome matched against a sourmash database of genomes (by
default sourmash's of NCBI's fungi, downloaded at the start), its closest
one's sequence downloaded from NCBI, and the species' genome drawn against it.

- `species/<species>/closest/<species>.closest.tsv`: its closest genomes, best
  first ([`plexembler closest`](cli.md#closest),
  [format](formats.md#closest-genomes)): each one's accession, name, ANI,
  shared k-mers and lineage, and what became of the first one's sequence
  (`downloaded`; `offline`, without network; `not_found`, `not_ncbi`): a
  species without it has no dotplot. With the command's log, and
  `<species>.gather.csv.gz`, sourmash gather's matches.
- `species/<species>/closest/<species>.dotplot.svg`: the dotplot, the closest
  genome's sequences along x, the species' along y
  ([`plexembler dotplot`](cli.md#dotplot)); `<species>.dotplot.tsv`, every
  sequence of both genomes, how much of it aligns to the other, how well and
  to which sequence most ([format](formats.md#dotplot-table));
  `<species>.dotplot.json`, the dotplot for the report; and
  `<species>.closest.paf`, minimap2's alignments (`-x asm20 -c`), which other
  viewers read (D-GENIES). The closest genome's sequence itself is not kept:
  its accession names it.

### Reports

[`plexembler report`](cli.md#report) gathers what the pipeline made of each
species ([format](formats.md#the-report-of-a-species)), and
[`plexembler pool-report`](cli.md#pool-report) what it made of each pool
([format](formats.md#the-report-of-a-pool)).

- `species/<species>/<species>.report.html`: its page: its contigs (the
  assembly's candidates and choice, the polishing, the screen), its share of
  each pooled library (the pool's split on the final genomes), its
  chromosomes and its karyotype (each chromosome and organelle to scale, its
  telomeres, centromere and rDNA loci), its scaffolding and its joins, BUSCO
  and QV, its genes and expression, its ploidy (its chromosomes' copies, its
  heterozygous sites' allele balance), and its closest known genome, with the
  dotplot against it.
- `species/<species>/<species>.report.txt`: every number of it, for scripts.
- `species/<species>/<species>.report_mqc.yaml`: its row of MultiQC's General
  Statistics table.
- `pools/<pool>/<pool>.report.html`: the pool's page: its species, each
  linked to its own page; each library's pairs, a share by species and those
  no species could take; the ANI between its species and their Hi-C contacts
  with each other; the screen's verdicts; and the genes whose RNA-seq reads
  another species' transcripts explain too. With `.report.txt` and
  `.report_mqc.yaml`, as a species'.

### The browser

`chromosomix.store.json`, at the top of the results:
[chromosomix](https://chromosomix.app)'s store
([`plexembler browser`](cli.md#browser)), a card per species, its genome and
Hi-C map each with its genes and tracks placed, every file named by its path in
the results. Connect the results folder in chromosomix's app; or, once the
results are on a bucket, open chromosomix.app with `?store=<its URL>`, the
run's `--browser_base` its address.

### MultiQC

`multiqc/multiqc_report.html`: the reads' QC, each candidate's BUSCO and
gfastats numbers, the table of candidates of every species, the identity
between the species of every pool, each library's split (the second, on the
screened contigs), each species' polishing and its Hi-C reads' digestion, the
contig screen, each genome's BUSCO and gfastats numbers and its joins'
verdicts, each map's pairs and its report (P(s), coverage, cis and trans, the
contacts per bin), each RNA-seq library's split and STAR's report, each species'
genes and BUSCO on its proteins, featureCounts' assignments and each
library's pairs on genes, each species' closest known genome, each species'
row of the General Statistics (its report), and the software versions, in one
report,
with the methods' description and its references.

### Pipeline information

`pipeline_info/`: Nextflow's execution report, timeline, trace and DAG; the
parameters of the run; the software versions
(`plexembler_software_mqc_versions.yml`).
