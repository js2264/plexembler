# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org).

## Unreleased

### Added

- **`-profile maestro`, for Institut Pasteur's Maestro**: each step a SLURM
  job, in Apptainer's image, with a QoS (`ultrafast`, `fast` or `normal`: 5
  minutes, 2 hours or a day, the first two on the dedicated nodes too) and a
  size (`single`, `low`, `medium` or `high`: from 1 CPU and 4 GB to 24 CPUs and
  96 GB), each step its own (`conf/maestro.config`). A step killed at its time
  limit is retried on the next QoS up, one killed for its memory with twice as
  much. With `gpu`, Dorado's polish gets a GPU, on the `gpu` partition. A
  block of your own for a step, by its name, overrides its classes, as for the
  long QoS
  ([compute](https://js2264.github.io/plexembler/guides/compute/#on-institut-pasteurs-maestro)).

### Changed

- **A pool with WGS or Hi-C alone: the run's start says what its species
  get**. They are polished with the short reads the pool has: its WGS pairs,
  or else its Hi-C reads cut at their ligation junctions. They are scaffolded
  only with Hi-C: without it, each genome is its contigs, with no Hi-C map.
  Without WGS, their QV is counted against their own nanopore k-mers. The run
  says the same for a pool left without short reads to polish with, by
  `--polish_reads` or a Micro-C library. It used to say only that `the steps
  that need one will be skipped for its species`, without naming them
  ([usage](https://js2264.github.io/plexembler/usage/#a-pool-with-wgs-or-hi-c-alone)).
- **A pool without Hi-C, or without WGS and Hi-C, skips work it has no use
  for**. A species without Hi-C pairs no longer has its genome indexed for a
  map it does not get (`BWAMEM2_INDEX_GENOME`). A pool without Hi-C no longer
  indexes its reference for a pool map (`SAMTOOLS_FAIDX_POOL`). A pool with
  neither no longer builds and indexes a reference that splits nothing
  (`CAT_REFERENCE`, `BWAMEM2_INDEX`).

### Fixed

- **Polishing with Hi-C, in a pool with a Micro-C library**: a species
  polished with its Hi-C reads (its pool has no WGS, or `--polish_reads hic`)
  was given every Hi-C library of its pool, including those made without an
  enzyme (`enzymes` `none`, Micro-C). Their reads have no junction to cut at,
  so `PLEXEMBLER_DIGEST` stopped on them (`'none' names no enzyme`), and the
  run with it. Only the libraries made with an enzyme are cut now.

- **`-profile maestro,apptainer`** stopped at its start, `Cannot enable more
  than one container engine`, in either order: nf-core's `maestro` profile,
  read after the pipeline's profiles, turned Singularity on again. The
  pipeline's `maestro` profile, which extends it, runs Apptainer.

- **Apptainer and Singularity on a cluster's nodes**: Nextflow starts each
  step's container with an emptied environment, its `TMPDIR` kept but not
  mounted. The proxy is now passed into it (`http_proxy`, `https_proxy`,
  `no_proxy` and their upper-case names, those set): on nodes that reach the
  internet only through one, as Maestro's, `BUSCO_DOWNLOAD` failed with
  `Network is unreachable`. And `$TMPDIR` is now mounted, where it is set: on
  a node whose `TMPDIR` is outside the container's folders
  (`/local/scratch/tmp` on Maestro), LRGE stopped with `No such file or
  directory`. `runOptions` of your own replace the pipeline's: keep
  `${TMPDIR:+-B "$TMPDIR"}` in them, as `-profile maestro` does
  ([compute](https://js2264.github.io/plexembler/guides/compute/#on-a-slurm-cluster)).
- **`-profile gpu,docker` keeps the GPU**: profiles apply in `-profile`'s
  order, and the docker profile's options replaced gpu's `--gpus all` when it
  came after it, and `emulate_amd64`'s `--platform`. Docker's default options
  are now set outside the profiles; `-profile docker,gpu` was not affected.
- **bwa-mem2's index of a gzipped genome, given the memory it needs**: its
  module, nf-core's, asks 280 MB for every 10 MB of FASTA, four times as much
  gzipped, but asked whether the FASTA ends with `gz` with Path's `endsWith`,
  which compares whole names, and never found it gzipped. A species' contigs
  and genome, gzipped, got a quarter of the memory wherever it is enforced (a
  SLURM job's limit, Docker's `--memory`): on Maestro, a species' 23 Mb
  contigs got 280 MB, then 560 MB on the retry, where bwa-mem2 peaks at some
  550 MB, and `BWAMEM2_INDEX_SPECIES` stopped with exit status 137. The module
  is patched to test the file's name (1.1 GB there); the pool's reference,
  plain, was not affected.
- **MFannot under Apptainer and Singularity, two tasks on a node at once**:
  MFannot and the programs it calls (RNAfinder, HMMsearchWrapper,
  HMMsearchCombiner) work in `/tmp/<program>.<its PID>`, and Nextflow starts
  each task in a PID namespace of its own, where those PIDs are the same from
  one task to the next. Two `MFANNOT` tasks on a node at once, of a pool's
  species or of two runs, shared the node's `/tmp` folders, each overwriting
  and deleting the other's files: MFannot stopped, or wrote a wrong annotation
  (a gene's introns lost). Each task's `/tmp` is now its own folder. Docker and
  Podman, which give each container its own `/tmp`, were not affected.
- **MFannot's searches, as many at once as its task has CPUs, each on one
  thread**: MFannot and RNAfinder counted the node's processors, not the
  task's, and hmmsearch started a thread for each of the node's CPUs. On a
  node of 96 CPUs, MFannot ran all its hmmsearch at once in a task of one CPU
  (56 on *Sarcodon imbricatus*' 48 kb mitochondrion), each on 96 threads,
  with 8.3 GB of memory against 0.5: on Maestro, `MFANNOT` was killed for its
  memory at 4 GB, then at the retry's 8 GB. Its annotation is the same.
- **tRNAscan-SE under Apptainer and Singularity, in a node's `TMPDIR`**:
  tRNAscan-SE writes its temporary files in `TMPDIR`, whatever its module's
  configuration says, as `tscan<its PID>.*`, and Nextflow starts each task in
  a PID namespace of its own, where that PID is the same from one task to the
  next. In the node's `TMPDIR`, which the pipeline passes to every task, a
  task that found another's file, of a task running or killed, asked whether
  to overwrite it, with no one to answer, until its time limit, writing the
  question to its log some 2.4 GB a minute: on Maestro, `TRNASCANSE` ran out
  its 2 h on a genome it annotates in a minute. Its `TMPDIR` is now its task's
  folder. Docker and Podman, which pass no `TMPDIR`, were not affected.

## [0.6.0] - 2026-12-03

**The complete workflow**: every step of the six milestones of
[the implementation plan](https://js2264.github.io/plexembler/plan/), from
each species' contigs to its report and its pool's, and `-profile test_full`,
the benchmark pool's easy set, passing every check that gates
([the benchmarks](https://js2264.github.io/plexembler/benchmarks/)). The
steps left out of it are in the plan's decisions, each of which could come
back as a step of its own. plexembler stays at 0.x: a minor release may still
break, and says so.

### Added

- **One scaffolding kept, of two candidates** (milestone 3): YaHS's
  scaffolds, their unsupported joins cut, and the contigs as they are, each
  finished as a genome (`species/<species>/candidates/scaffold/yahs/` and
  `contigs/`) and its telomeres found; `plexembler select --step scaffold`
  keeps the one with no unsupported join, then the most chromosomes telomere
  to telomere, each join in them supported, then the number of its scaffolds
  of `--min_chromosome` bases or more nearest `n_chromosomes`, then the
  longest N50, and the pipeline finishes it again as the species' genome. A
  species whose contigs already are its chromosomes now stays unscaffolded: on
  a real pool, YaHS joined *S. pombe*'s chrI and chrII end to end, by a join
  too thin to judge, where its contigs were its three chromosomes. A new
  samplesheet column, `scaffolder`, names the one to keep (`yahs`, which needs
  the pool's Hi-C, or `contigs`). The table of candidates is
  `species/<species>/genome/<species>.scaffold.selection.tsv`; the report
  gives the candidates, the one kept and why, and its karyotype against
  `n_chromosomes`, and the log warns when they differ.
- **Each species' telomeres** (milestone 3): its telomeric repeat, the
  samplesheet's `telomere_repeat`, or, where it is NA, chosen among the
  candidates [tidk](https://github.com/tolkit/telomeric-identifier) `explore`
  finds at its contigs' ends (nf-core's module); then each sequence's
  telomeres, at its ends and inside it, on its contigs and on its genome, by
  `plexembler telomeres`, a new command:
  `species/<species>/genome/qc/telomeres/`. Its chromosomes telomere to
  telomere are in its report (`t2t`, and a column of MultiQC's General
  Statistics), each chromosome's telomeres in the report's table of
  chromosomes, and every tract a track of the browser's
  (`<species>.telomeres.bed`). The repeat is the one, of tidk's candidates
  and a few known repeats (TTAGGG, TTTAGGG, TTAGG, budding and fission
  yeasts'), whose tracts sit at the most sequence ends, pointing outwards:
  tidk's first candidate is often a subtelomeric repeat, which points both
  ways (`AAATAAT` on the benchmark's *S. cerevisiae* contigs). A tract is scored on the repeat's 3-mers, so that
  irregular repeats, budding yeast's TG1-3 or fission yeast's
  GGTTACA(C)G1-8, are found whole, where a count of one exact unit (tidk
  search) finds a few units in a telomere and as many between subtelomeric
  Y′ elements.
- **Each species' map report, by chromosomix**: `chromosomix mapreport` on
  each species' `.mcool`, read at `--map_resolution`, in chromosomix's image
  (`ghcr.io/js2264/chromosomix:0.21.0`): its P(s), coverage, cis and trans
  contacts and the contacts each bin size holds, as one page and its tables
  in `species/<species>/hic/qc/`, and as sections of MultiQC's report.
  `--skip_map_checks` leaves it out. chromosomix has no conda package: conda's
  profiles leave it out, and refuse `--skip_map_checks false` at the start.
- **The annotation, completed** (milestone 4). Each species' genetic code is
  inferred from its genome by [Codetta](https://github.com/kshulgina/codetta)
  with `--codetta_db` (Codetta's Pfam, `Pfam-A_enone.hmm`): `plexembler
  code`, a new command, names NCBI's table it fits, the code a species is
  translated with when its samplesheet's `genetic_code` is NA, and a warning
  when the samplesheet gives another (`annotation/genetic_code/`). Codetta is
  in plexembler's image, with HMMER. Its genes' functions, with
  `--eggnog_db` (eggNOG-mapper) or `--interproscan_db` (InterProScan), or
  both, gathered by `plexembler functions`, a new command, in
  `<species>.functions.tsv`: names, GO terms, KEGG orthologues, EC numbers,
  Pfam and InterPro. Its non-coding RNAs, Rfam's families too, with
  `--rfam_cm` (Infernal's `cmscan`). Its mitochondrion's genes, with the
  yeast mitochondrial code, by MFannot (`--mito_annotator mfannot`, the
  default; `none` to leave it out), written as GFF3 and a table by `plexembler
  mito`, a new command (`annotation/mitochondrion/`): on C. glabrata's, its 8
  proteins, the 3 ORFs of cox1's introns, both rRNAs, RNase P's RNA and 23
  tRNAs. And the annotation's checks: AGAT's statistics of the genes, and
  OMArk with `--omamer_db` (OMAmer's `LUCA.h5`). The species' report gives the
  code, OMArk's completeness and consistency, the genes with a function, and
  the mitochondrion's genes. Codetta and MFannot have no conda package: conda's
  profiles refuse `--codetta_db` and `--mito_annotator mfannot`, and leave
  MFannot out.
- **Each species' WGS depth, as a track** (milestones 3 and 5): the pool is
  split a third time, on the final genomes (`pools/<pool>/deconvolution/genome/`):
  each species' WGS pairs kept as its alignments on its genome, with no second
  alignment, and each library's depth written as `<species>.<library>.bigWig`
  in `species/<species>/tracks/`, and in the browser's store; Hi-C's pairs
  counted alone. Each species' share of each library, in its report and in
  MultiQC, is now that third split's, on its genome, where it was the screened
  contigs'. `plexembler split --write` (`reads`, `alignments` or `none`) says
  what is written of each species' pairs.
- **Each genome's scaffolding, in the real pool's summary**: `real-pool.yml`
  writes each species' scaffolding candidates and the one kept, YaHS's joins
  with their verdicts and the cuts made, and the genome's chromosomes with
  their telomeres (`benchmarks/real_pool/scaffolding.py`) into its log and its
  summary whatever the pipeline's outcome, and keeps those tables in its
  artifact: on GitHub's runner, the pipeline stops at its time limit in the
  annotation, after its genomes.
- **Each species' centromeres** (milestone 6): `plexembler centromeres`, a
  new command, finds each chromosome's centromere where its Hi-C contacts with
  the other chromosomes' centromeres peak together, as a yeast's nucleus
  clusters them (the Rabl configuration): `species/<species>/genome/qc/centromeres/`,
  a table and a BED, a track of the browser's; each chromosome's centromere in
  the report's table of chromosomes (`centromere_bp`), and a `centromeres`
  section. Its centromeres are kept only when their contacts beat those of 39
  shuffles of the map, so that noise, or cells out of the Rabl configuration,
  give none. On real maps, it found all 16 of *S. cerevisiae*'s centromeres
  within 9 kb, and *S. pombe*'s three, each in its interval.
- **A scaffold holding two centromeres is cut** (milestone 3): YaHS's scaffolds'
  centromeres are found from the pairs on the contigs
  (`species/<species>/candidates/scaffold/centromeres/`), and the join
  between a scaffold's two likeliest their fusion (a telomere at it, else the
  fewest pairs across for those expected, a thin join's few pairs telling
  little) is unsupported, and cut (`plexembler junctions --centromeres`, a new
  option). On a real map of *S. cerevisiae*, each of 12
  fusions of two chromosomes end to end held a second centromere, no normal
  chromosome one. The table of joins has a new column, `centromeres`.
- **The benchmark's data, version 5**: its Hi-C clusters each species'
  centromeres, 15 % of its pairs between chromosomes near both, as on real
  maps, and their true places are in `truth/<species>.centromeres.tsv`.
  Milestone 6's checks, reported: each centromere found within 20 kb, and two
  chromosomes joined end to end found holding two, their join cut.
- **Layouts as AGP** (milestone 3): `plexembler agp`, a new command, writes
  instaGRAAL's layout (`info_frags.txt`) as an AGP, or takes an AGP, checks it
  against the contigs (each part within its contig, none used twice), keeps
  each part the layout leaves out as an unplaced sequence, and writes the
  scaffolds it lays out.
- **Salmon's TPM** (milestone 5): each pooled RNA-seq library is quantified
  by Salmon against its pool's transcripts (each species' spliced by gffread,
  `species/<species>/annotation/<species>.transcripts.fasta`), every species'
  genome as decoy, so that a read two species' genes could both explain is
  shared by its EM rather than left out by the split
  (`pools/<pool>/expression/salmon/`). Each species' `<species>.tpm.tsv` is now
  Salmon's, within the species; the counts stay featureCounts', on the split's
  pairs. A new table, `<species>.ambiguous.tsv`, gives each gene's share of
  its reads another species' transcripts could explain too.
  `plexembler expression --salmon` (a new option) reads Salmon's folders.
- **The pool's Hi-C map** (milestone 2): every Hi-C pair of a pool, those
  between species included, on every species' contigs and on their final
  genomes, deduplicated as each species' map's are, as a `.metacool` whose
  genomes are the species (metacooler, in Seqera Containers' image of its
  PyPI release): `pools/<pool>/hic/`, with its checks in `qc/` (its quality
  species by species, each species' P(s), the contacts between species) and
  its report, the final genomes' a row of MultiQC's. The contigs' map is
  written again as the screen assigned them, `<pool>.screened.metacool`: a
  moved contig in its new species, a dropped one in none (metacooler
  `reassign`).
- **Each species' ploidy, heterozygosity and aneuploidy** (milestone 6):
  `plexembler ploidy`, a new command, weighs three kinds of evidence on the
  final genome: each chromosome's copies, from the depth of the nanopore reads
  and of each WGS library in windows of 10 kb (mosdepth); the heterozygous
  sites' allele balance, Clair3's on the nanopore reads and bcftools' on each
  WGS library, fitted as nQuire does by a mixture of binomials for a ploidy of
  2, 3 or 4; and Smudgeplot on the WGS reads' k-mers (FastK), whose failure
  to find a smudge, as on a haploid's noisy reads, the run goes on without.
  `species/<species>/genome/qc/ploidy/`: a table of chromosomes and organelles
  (their copies, heterozygous sites and balance, and each chromosome gained or
  lost), the variants, Smudgeplot's plots, and the verdicts, which the report
  gives (a `ploidy` section) and MultiQC's table too. The samplesheet's
  `ploidy` is checked against each estimate, and the log warns when they
  differ, and of each chromosome gained or lost. On by default;
  `--skip_ploidy` leaves it out, and `--clair3_model` names Clair3's model
  (by default, by chemistry).
- **The reports, their own pages** (milestone 6): each species' page is now
  plexembler's own template on chromokit's report kit, a section per step,
  its values labelled, and plots: its karyotype (each chromosome and organelle
  to scale, with its telomeres, centromere and rDNA loci, from barrnap's rRNA
  genes), its share of each library, its chromosomes' copies and its allele
  balance. Its report gains a key, `rdna_loci`, and its table of chromosomes
  a column, `rdna_bp`. And each pool has its report,
  `pools/<pool>/<pool>.report.html` (`plexembler pool-report`, a new
  command): its species, each linked to its own page, each library's pairs by
  what became of them, the ANI and the Hi-C contacts between its species, the
  screen, and the genes whose reads another species explains too; with its
  `.report.txt` and its row of MultiQC's.
- **`-profile test_full`**: the benchmark pool's easy set, three yeasts and
  their pool, simulated, read from its data release on GitHub
  (`benchmark-data-v<N>`), whose files the benchmark's workflow now publishes
  one by one with samplesheets naming them so (`benchmarks/flatten.py`): the
  whole pipeline on a pool whose truth is known.
- **The benchmarks page**, at
  [/benchmarks/](https://js2264.github.io/plexembler/benchmarks/) on the
  documentation's site: each set's checks, milestone by milestone, and each
  run's time and memory, step by step (`benchmarks/benchmarks.qmd`,
  `benchmarks/timing.py`), rendered by every release's benchmark run and
  attached to its release.
- **Fungal pools to run** (`benchmarks/fungi/`): 447 fungal species of ENA in
  99 pools of species of different genera and similar genome sizes, each with
  nanopore reads and Hi-C and/or WGS pairs of one BioSample, or with no genome
  in NCBI at all: each species' runs, chemistry, Hi-C enzymes, genome to
  compare with and the papers behind its data (`CATALOG.md`), each pool's
  samplesheets and settings, and the scripts that download, prepare and run a
  pool, on one machine or on a SLURM cluster with Apptainer.
  `benchmarks/README.md` keeps these runs apart from the benchmarks.
- **A run on a SLURM cluster, in the README**: Nextflow as a job of its own,
  each step another, in Apptainer's images; the config, the `sbatch` script
  and what the samplesheets need, for Institut Pasteur's Maestro.

### Fixed

- **A task whose image download is cut off is retried**: Docker and Podman
  stop a task with exit status 125 when they cannot start it, as when the
  download of its image is cut off; such a task is now retried once, as one
  killed for its memory or its time is. On the benchmark, two runs of the same
  set stopped so, at NanoPlot's image (Seqera's registry) and then at
  Merqury's (quay.io).
- **Medaka on R9.4.1 reads, under Docker and Podman**: Medaka downloads R9's
  model (`r941_min_sup_g507`), which its image lacks, and keeps it in
  `$HOME/.medaka`; the step's user has no home in the image (`HOME=/`), so it
  could keep it nowhere, and stopped with `sequence item 0: expected str
  instance, PosixPath found`, its own error message failing. Its `HOME` is now
  `/tmp` there. Found on the real pool's *S. pombe*, on GitHub's runner.
- **Whole chromosomes joined end to end**: on a real pool, YaHS joined
  *S. pombe*'s chrI to its chrII, and *S. cerevisiae*'s chrIX to its chrI,
  drawn by the contacts between telomeres; `plexembler junctions` called each
  join `thin`, next to no pair expected where subtelomeres leave few bins to
  count, and the genomes kept them. A join between two contig ends that each
  hold a telomere is now `unsupported`, whatever its pairs (`plexembler
  junctions --telomeres`, from the contigs' telomeres), and is cut. The table
  of joins has two more columns, `left_telomere` and `right_telomere`, the
  telomere at the join on each side.
- **The same reads, the same contigs, run after run**: chopper, which filters
  each species' nanopore reads, runs on one CPU. On several, it wrote each
  run's reads in another order, which Filtlong keeps, and Flye, given the same
  reads in another order, assembled them otherwise: on the benchmark's easy
  set, *S. paradoxus*' chrIII ended 7 kb short of its right end in one run of
  four, which failed the benchmark's gate, and the species' errors before
  polishing went from 1.94 to 4.17 per 100 kb between two runs of the same
  reads. One thread filters 56 Mb of reads in a second.
- **The README's metro map, on GitHub's light page**: the README chose between
  a light map and a dark one by the system's colour scheme, which GitHub's own
  theme need not follow, and showed the dark map on GitHub's light page. It is
  now one map, `docs/assets/metro_map.svg`, on a white card of its own, light
  or dark page alike; its ploidy station names Smudgeplot, with Clair3.

## [0.5.0] - 2026-12-01

### Added

- **The repository**: the pipeline on nf-core's template (nf-core/tools 4.2.2)
  and the Python package on chromokit's (CONVENTIONS.md), with their docs, CI
  and tests.
- **Two samplesheets**: the species and their nanopore runs (`--input`), and the
  pooled Hi-C, WGS and RNA-seq libraries (`--libraries`), checked against each
  other. A relative path in them is read from the samplesheet's folder.
- **The species' nanopore chemistry**, a `chemistry` column: `r10`, `r9`, or
  `NA` to tell it from the reads. ([#1](https://github.com/js2264/plexembler/pull/1))
- **Unknown values**: `NA`, or an empty cell, in a species' `genome_size`,
  `ploidy`, `n_chromosomes`, `busco_lineage`, `genetic_code` and
  `telomere_repeat`; the step that needs one estimates it. A library's ID or
  condition that looks like a number (`37`) is read as text. ([#1](https://github.com/js2264/plexembler/pull/1))
- **The package's image**, `ghcr.io/js2264/plexembler`, published at each
  release, which the pipeline's own steps run in; PyPI's publishing is opt-in.
  ([#1](https://github.com/js2264/plexembler/pull/1))
- **The reads' QC**: NanoPlot for each species' nanopore reads, FastQC for each
  pooled library, and MultiQC.
- **`plexembler rename`**, which names each contig after its species
  (`<species>_<contig>`), and the command line's log, beside its outputs.
- **The test profile**: two species of a few dozen kilobases and their pool,
  written by `tests/data/make_test_data.py`.
- **Example samplesheets** of ten species in three pools, each pool sequenced
  differently (`assets/examples/`).
- **The implementation plan**, `docs/plan.md`.
- **Each species' contigs** (milestone 1): its nanopore reads as one FASTQ,
  filtered (chopper) and capped at `--ont_max_depth` (Filtlong); every
  assembler of `--assemblers` (Flye; hifiasm in its `--ont` mode) a candidate,
  named after the species, polished (`--ont_polisher`: Medaka, or `dorado
  polish`, experimental) and checked (gfastats, BUSCO, Merqury); one kept,
  `species/<species>/assembly/<species>.assembly.fa.gz`, with its table of
  candidates.
- **The species samplesheet's `ont` takes Dorado's unaligned BAMs**, their
  tags kept, and a new column, `assembler`, names the candidate to keep.
- **What the samplesheet leaves NA, estimated**: the chemistry from the reads'
  median quality, the genome size by LRGE; and GenomeScope2's fit of each
  species' nanopore k-mers, a hint of its heterozygosity (nanopore errors
  inflate it).
- **The QV of each candidate** against its pool's WGS k-mers, or its own
  nanopore k-mers when the pool has no WGS library; its completeness against
  its own nanopore k-mers.
- **BUSCO's lineages, downloaded once**: when every species' lineage is named
  (its `busco_lineage`, or `--busco_lineage`) and `--busco_db` gives none,
  they are downloaded at the start (nf-core's busco/download), and every BUSCO
  run reads them offline, where each run downloaded its own; the download can
  run on a cluster's login node. With `auto_euk`, each BUSCO run still
  downloads the lineage it chooses.
- **`plexembler select`**, which keeps one candidate of a step by its checks
  and writes why; **`plexembler ani`**, the identity between the species of a
  pool (skani), with a warning above 95 %.
- **The benchmark pool** (`-profile benchmark_easy`, `benchmark_medium` or
  `benchmark_hard`, `benchmark` the medium one; each task within 4 CPUs and
  12 GB, GitHub's runner): three yeasts, two of a genus, their nanopore reads
  and their pool's WGS, Arima Hi-C and RNA-seq simulated from their references
  and annotations by `benchmarks/make_benchmark_data.py`, in three sets from
  the easiest to the hardest, published as the release `benchmark-data-v4`
  with each file's checksum: each plants more of the repeats yeast genomes
  hold, S288C's own (Ty1 upstream of tRNA genes, Y' arrays inside the
  telomeres, an rDNA array), and gives R10 reads and Hi-C less able to resolve
  them (the easy set's reads without Badread's junk, random or chimeric
  reads); errors the nanopore reads share, for the polishing to fix; RNA-seq at
  known levels; each gene characterized or not. `benchmarks/evaluate.py` checks
  milestones 1 to 5's "Done when" on a set's results, all of them on every set
  for every release (`benchmarks.yml`; the easy set gating, the others
  reported).
  ([#8](https://github.com/js2264/plexembler/pull/8))
- **The pool, split** (milestone 2): each pooled WGS and Hi-C library aligned
  to every species' contigs of its pool at once (bwa-mem2) and split between
  them by `plexembler split`: a pair to a species when both mates are unique
  (`--deconvolve_mapq`) and near-identical (`--deconvolve_min_identity`); the
  ambiguous pairs of each pair of species, the pairs between species and the
  Hi-C random-ligation rate (epsilon) counted, under
  `pools/<pool>/deconvolution/`.
- **Short-read polishing**: each species with its WGS pairs, or, in a pool
  without WGS, its Hi-C reads cut at their ligation junctions (`plexembler
  digest`); Polypolish (`--careful`, which leaves out the reads aligned more
  than once: a single read from a repeat aligns to every copy, and on the
  benchmark's easy set took Spar's errors from 2.14 to 5.51 per 100 kb; 0.51
  with it) then pypolca (nf-core's module), each candidate in
  `species/<species>/candidates/polish/` (`<species>.polypolish.fasta`,
  `<species>.pypolca.fasta`, with pypolca's VCF of its changes and its
  report), judged by pairs held out of the
  polishing where it changed the draft: the draft's k-mers they lack that it
  removed, against those it made that they lack (`MERYL_CHANGES`); the one
  that removed the most more than it made is kept, if one did (`plexembler
  select --step polish`, the selection table's `kmers_fixed` and
  `kmers_introduced`). A QV on thin held-out pairs, Hi-C's above all, sits far
  below the genome's and hid a polishing's gain: on the benchmark's medium
  set, the Hi-C polishing that took Cgla's errors against its reference from
  5.00 to 0.65 per 100 kb raised that QV by 0.01, and was not kept.
  `--polish_reads`, `--sr_polisher`, `--polish_holdout`.
  ([#8](https://github.com/js2264/plexembler/pull/8))
- **The contig screen**, `plexembler screen`: each contig kept, moved to
  another species of its pool, dropped, or named its species' mitochondrion
  (`<species>_chrM`), from each species' nanopore depth on it, its identity to
  the other species' contigs and its Hi-C contacts (which move a contig only
  when its own species' reads cover it thinly: `--hic-own-depth`; a duplicate
  goes when its own reads are thin on it or another species' twice as deep,
  `--depth-ratio`; an alignment between two contigs counts for both); a moved
  contig is named after the species it goes to, its name kept; each species'
  contigs after it in `species/<species>/contigs/`. A species' depth is taken
  on the contigs its own reads cover the most: on the benchmark's easy set,
  bleed-through assembled into all of Cgla's genome, longer than Spar's own
  contigs, set Spar's depth, and the screen kept it as Spar's.
  ([#8](https://github.com/js2264/plexembler/pull/8)) A haploid species'
  (`ploidy` 1) contig half of which a longer contig of its own holds, 90 %
  identical, and its reads cover thinly (`--own-duplicate-share`,
  `--own-duplicate-depth`) is dropped: a stretch its assembler wrote twice. On
  the benchmark's medium set, Scer's contig 1, a repeat of Flye's graph
  written alone, held 73 % of its errors against the reference.
  ([#12](https://github.com/js2264/plexembler/pull/12))
- **The test data**, version 2: 30× of nanopore reads per species and 10,000
  WGS pairs, so that the test profile assembles; its second species leaves its
  chemistry and genome size to the pipeline.
- **Each species' genome** (milestone 3): the pool split again on the screened
  contigs; each species scaffolded with its own Hi-C pairs by YaHS, told its
  library's restriction motifs, in two passes: from 1 kb up, then on its own
  scaffolds from 5 kb up, which joins what the first left apart (YaHS's own
  choice of resolutions joins nothing below a contig N50 of 100 kb);
  `plexembler finalize`, which names the scaffolds, chromosomes first, longest
  first (`<species>_chr01`, …, the samplesheet's `n_chromosomes` of them or
  every scaffold of `--min_chromosome` bases or more), the mitochondrion
  (`<species>_chrM`) and the unplaced, and writes the genome, its sizes, the
  table of names and the AGP in the new names; the genome's gfastats, BUSCO and
  Merqury checks; all in `species/<species>/genome/`. A species of a pool
  without Hi-C is finished from its contigs.
- **`plexembler junctions`**, which scores each join of a species' scaffolds
  by the Hi-C pairs across it against the species' contact decay, from the
  pairs within its contigs: `supported`, `unsupported` (a misjoin, likely) or
  `thin` (`species/<species>/genome/qc/junctions/`). Both the pairs across a
  join and those expected are counted on the positions whose mates' coverage
  is half to twice the genome's mean (`left_seen`, `right_seen`): a repeat at
  a contig's end, which the pairs see nothing of, or see another copy's
  contacts in, is left out. Each of a join's contigs at least two windows long
  is tried reversed too, and a join whose pairs fit another orientation twice
  as well is `unsupported` (`flip`, `flip_ratio`): a contig laid the wrong way
  round. On the benchmark's easy set, the planted inversion of Spar's chrIII,
  whose two sides are a Ty1 and a repeat chrVI's end shares, passed the ratio
  alone (0.203); reversed, it fits at 0.85.
  ([#12](https://github.com/js2264/plexembler/pull/12))
- **The joins the Hi-C pairs do not support, cut**: each of YaHS's joins is
  scored before the genome is written, from the species' pairs on its contigs,
  each mate placed on its scaffold through YaHS's AGP (`plexembler junctions
  --contigs`, `species/<species>/candidates/scaffold/junctions/`), and each
  `unsupported` join is cut, its scaffold's two sides two scaffolds, named as
  any other (`plexembler finalize --cut`; `scaffold_1.1` and `scaffold_1.2` in
  the table of names). A `thin` join is kept. On the benchmark's medium set,
  YaHS's join of Scer's chrI to its chrVI, at their two Y' ends, is cut.
  ([#12](https://github.com/js2264/plexembler/pull/12))
- **Each species' Hi-C map** on its genome: its pairs aligned (bwa-mem2),
  parsed, sorted and deduplicated (pairtools), binned at `--map_resolution`
  (1 kb) and zoomed out, balanced (cooler): `species/<species>/hic/<species>.mcool`.
- **The pooled RNA-seq, split** (milestone 4): each library aligned by STAR to
  its pool's genomes at once (introns capped at 5 kb) and split by
  `plexembler split --type rnaseq`, each species' pairs kept as the alignments
  they are, sorted and indexed, in `species/<species>/rnaseq/`; a
  multimapper's secondary alignments say between which species it is
  ambiguous.
- **Each species' annotation**: its repeats found de novo (RepeatModeler2) and
  masked soft (RepeatMasker, `--repeats`); its genes predicted by BRAKER3 with
  AUGUSTUS's model of `--augustus_species`, its RNA-seq and `--orthodb_proteins`
  as hints, without training (`--braker_train` to train on the species), or by
  AUGUSTUS ab initio when it has neither (`--gene_predictor`); named,
  translated with its genetic code and written by `plexembler genes`; BUSCO on
  its proteins; its tRNAs (tRNAscan-SE) and rRNAs (barrnap); all in
  `species/<species>/annotation/`.
- **`plexembler genes`**, which names a predictor's gene models in the
  genome's order (`<species>_000010`, …) and writes GFF3, GTF, the proteins,
  translated with the species' genetic code (any of NCBI's translation
  tables, as the samplesheet's `genetic_code` takes), the CDS and a table of
  the genes.
- **Each species' expression** (milestone 5): featureCounts on its pairs of
  each pooled RNA-seq library (`--rnaseq_strandedness`); `plexembler
  expression`, which writes its counts and TPM, genes by libraries, each
  library named `<condition>_<replicate>`, in `species/<species>/expression/`.
- **Each species' tracks**: each RNA-seq library's coverage on each strand, in
  counts per million, and the nanopore reads' depth on its genome, as bigWig
  (deepTools), in `species/<species>/tracks/`.
- **Each species' report** (milestone 6), `plexembler report`, on chromokit's
  report kit: its page, its numbers as text and its row of MultiQC's General
  Statistics (its genome's length, chromosomes, BUSCO and QV, its genes, BUSCO
  on its proteins), from the files the pipeline wrote for it and its pool.
- **The results in chromosomix**: `plexembler browser` writes
  `chromosomix.store.json` at their top, a card per species, its genome and
  Hi-C map with its genes and tracks placed (`--browser_base`, where the
  results will be served).
- **Each species polished after the screen**, with the pairs of the pool's
  second split, on the screened contigs: in the first, a species whose DNA
  another species' contigs held (bleed-through, assembled) lost those pairs
  as ambiguous between the two; the benchmark's Cgla lost three quarters of
  its WGS pairs to Spar's copies of its chromosomes. Polypolish gets the
  screened contigs decompressed: it reads a gzipped FASTA's first member
  alone, 64 kb of a bgzipped one.
- **The test data**, version 4: genes every 6 kb (open reading frames of
  yeast's codon usage, which AUGUSTUS's yeast model finds), the RNA-seq read
  from them; the second species of the CUG-Ser clade (table 12).
- **A circle written twice, cut to one copy**: `plexembler rename` cuts a
  contig that is two or more near-identical copies of a unit, end to end, to
  its first copy, and logs it. On some runs, Flye wrote the benchmark's
  20,063-bp *N. glabratus* mitochondrion as one 40,128-bp contig, kept as
  `Cgla_chrM`, which QUAST counted as a misassembly; it is now one copy from
  the assembly on, polished and screened as one. The copies are found on the
  sequence; Flye's `assembly_info.txt`, which the pipeline now gives the
  command (`-a, --assembly-info`), keeps the contigs it says are linear whole.
  `--no-collapse`, `--min-unit` and `--min-identity` set it; the names table
  has three more columns: `original_length_bp`, `copies` and `circular`.
  ([#9](https://github.com/js2264/plexembler/pull/9))
- **`plexembler run`**, the pipeline at the package's version: `nextflow run
  js2264/plexembler -r v<version>`, every other argument going to Nextflow as
  it is (`-profile`, `-resume`, `--input`, …); the folder or the commit the
  package was installed from, when it was; `--pipeline` and `-r` for another,
  `--dry-run` to print the command. ([#10](https://github.com/js2264/plexembler/pull/10))
- **The pipeline with nothing installed but uv and Java**: `uvx plexembler run
  <plexembler run's arguments>`. plexembler depends on PyPI's `nextflow`,
  Nextflow's launcher, which `plexembler run` finds beside its Python and which
  fetches Nextflow at its first run; a machine needs nothing else but a
  container engine. ([#10](https://github.com/js2264/plexembler/pull/10))
- **Java from PyPI**, the `java` extra, `plexembler[java]` (jdk4py), whose
  Java `plexembler run` gives Nextflow: with micromamba for the steps, a Linux
  machine runs the pipeline with nothing else installed, `uvx --from
  'plexembler[java]' plexembler run -profile micromamba …`. ([#10](https://github.com/js2264/plexembler/pull/10))
- **The pipeline without a container engine**: `-profile micromamba`, beside
  `conda` and `mamba`, conda's environments made by micromamba, a single
  executable. With conda's profiles, the run refuses at its start the two
  steps that have no conda environment: BRAKER3 (`--gene_predictor braker`:
  choose `augustus`) and `dorado polish` (`--ont_polisher dorado`). The steps
  that run plexembler install it at the release's tag, which bump-my-version
  now writes into their environments, and its dependencies from conda-forge:
  pip took one that `~/.local` held for installed, which the steps, run
  without it, did not see. Two patches of nf-core's modules:
  tRNAscan-SE's step keeps the paths of its configuration when its environment
  is under `/tmp` (the module rewrote every `/tmp` of it, its temporary
  folder's meant), and `cooler cload`'s environment pins numpy, as `cooler
  zoomify`'s does, without which micromamba took 14 GB to solve it. ([#10](https://github.com/js2264/plexembler/pull/10))
- **Each species' closest known genome, and a dotplot against it**
  (`--sourmash_db`): its genome's k-mers matched against a sourmash database
  of genomes (sourmash gather; `--sourmash_ksize`, 51), its closest genomes
  named with their ANI and, with `--sourmash_taxonomy` (sourmash's CSV or
  SQLite), their lineages (`sourmash tax annotate`, then `plexembler
  closest`); the closest one's sequence downloaded from NCBI
  Datasets, the species' genome aligned to it (minimap2) and drawn against it,
  its chromosomes ordered and turned to follow the other's
  (`plexembler dotplot`: SVG, a table of how each sequence aligns, and the
  dotplot in the species' report). Everything under
  `species/<species>/closest/`. The download never fails the run: without
  network, a species gets a warning and no dotplot. Usage's page lists every
  step that downloads, and what to do without network.
- **Each species' share of each pooled library, from the split its genome is
  built from**: its report and MultiQC's table of the pool's split give its
  pairs of each library in the pool's second split, on the screened contigs,
  whose pairs polish and scaffold it, not in the first, on the contigs before
  the screen, where another species' copies of its DNA (bleed-through,
  assembled) make its pairs ambiguous: on the benchmark's easy set, the report
  gave *N. glabratus* 4,794 of the WGS library's pairs, where it was polished
  with 326,616. The first split's tables stay in
  `pools/<pool>/deconvolution/contigs/`.
- **The pipeline's metro map**, at the top of the README: each species'
  nanopore reads, then its contigs and its genome, on one line, which the
  pooled WGS, Hi-C and RNA-seq libraries join where they are used; each tool a
  station, plexembler's own commands in bold, the optional steps dashed. Light
  and dark, both written by `docs/assets/metro_map.py`.
- **Every number and boolean parameter typed** (`main.nf`'s `params` block,
  kept in step with the schema by a test): Nextflow 26.10 passed a value given
  on the command line as text, so `--ont_max_depth 50` stopped the run (*Cannot
  compare java.lang.String with value '50' and java.lang.Integer with value
  '0'*), and `--braker_train false`, `--save_split_reads false` or
  `--validate_params false` read as true. A value that is not a number fails at
  the start, and so does a parameter the pipeline does not have, on the command
  line or in a params file, where nf-schema warned. The usage page says where
  parameters go: on the command line or in a params file, not in a `-c` config,
  whose parameters the pipeline's own config does not see.
  ([#14](https://github.com/js2264/plexembler/pull/14))
- **Polypolish runs `--careful` on WGS pairs too**, not on Hi-C pieces alone:
  on a real pool of *S. pombe* and *S. cerevisiae*, WGS pairs from a family of
  near-identical genes voted for each other's bases, and Polypolish added 396
  substitutions to *S. cerevisiae*'s genome against R64 (IMA3/IMA4, VTH1/VTH2,
  the ERR and PAU genes) and 98 to *S. pombe*'s; with `--careful`, 6 and 18,
  fixing as many indels. ([#14](https://github.com/js2264/plexembler/pull/14))
- **Resource requests sized for yeast-sized pools**: the steps whose nf-core
  label asked far more than they use ask for what a pool of two 12 Mb yeasts
  measured, with room, memory doubling on a retry (`conf/base.config`):
  Polypolish 12 GB, not 200; most `process_high` steps 8 to 16 GB, not 72; the
  single-threaded steps one or two CPUs. The compute guide gives the time,
  memory, disk and network a yeast pool needs.
  ([#14](https://github.com/js2264/plexembler/pull/14))
- **Runs on real data**, a page of the site: each run on public reads of real
  species, its data, how it went, its genomes against their references, and
  what it found in the pipeline, with what came of it. The first, a pool of
  *S. pombe* and *S. cerevisiae*, with the scripts that run it again
  (`benchmarks/real_pool/`): the reads' download, the pool and its
  samplesheets, the run's settings, and the comparison, with the references
  and of the split, read by read.
  ([#16](https://github.com/js2264/plexembler/pull/16))
- **Release candidates**: a release can be tried first as `vX.Y.ZrcN`, which
  publishes everything a release does, as a pre-release: a GitHub release
  that is never the latest, its notes the changes to come; the image
  `ghcr.io/js2264/plexembler:X.Y.ZrcN`, never `latest`; on PyPI, a
  pre-release, which pip and uv take only when asked once a release is out
  (before the first, a candidate is all PyPI has, and they take it); and the
  benchmark run on it. `nextflow run js2264/plexembler -r vX.Y.ZrcN` runs it.
  A version bump-my-version cannot read (`0.5.0-rc1`) is refused: it was read
  as `0.5.0`, a release where a candidate was meant.
  ([#17](https://github.com/js2264/plexembler/pull/17))
- **The real pool on GitHub Actions**: `real-pool.yml`, run by hand at any
  branch or tag, downloads the pool of *S. pombe* and *S. cerevisiae*, runs
  the pipeline on it with the run's settings, and measures each genome
  against its reference, the tables in the run's summary; on GitHub's runner,
  which stops it at 6 hours, or on a self-hosted one, which may keep the
  reads between runs. `real_pool.config` now holds each task within 4 CPUs
  and 12 GB, as the first run was.
  ([#17](https://github.com/js2264/plexembler/pull/17))
- **Each species' closest known genome, on by default**: sourmash's fungal
  reference genomes of NCBI's eukaryotes (January 2025, k=51, 173 MB) and
  their lineages are the defaults of `--sourmash_db` and
  `--sourmash_taxonomy`, downloaded once, at the start (`SOURMASH_DOWNLOAD`,
  nf-core's aria2, patched to check the server's certificate), as BUSCO's
  lineages are. Each takes a URL, downloaded the same way, or a file, read
  where it is, as before; `--skip_closest_genome` leaves the step out, and
  its downloads with it. A cluster whose nodes have no network runs the
  download on its login node (the usage page's *The network*).
  ([#18](https://github.com/js2264/plexembler/pull/18))

### Fixed

- **A contig laid the wrong way round, its end at the join a repeat**:
  `plexembler junctions` called its join `thin` when the repeat left none of
  its window at the join to count, though its other orientation fitted the
  pairs as a neighbour's would; the scaffolds kept such a join. Now it is
  `unsupported` when that orientation was judged, fits at twice
  `--min-ratio` or more, and each contig it reverses is five windows long or
  more (100 kb by default), far enough that a true join's far end fits far
  worse (0.16 at five windows in a decay as slow as 1/s); a shorter one's
  join stays `thin`. On 0.5.0rc1's benchmark, the easy set's planted
  inversion of *S. paradoxus*'s chrIII, its side at the join chrIII's end, a
  repeat chrVI's end shares, went unflagged so (its reversed fit 0.90).
  ([#21](https://github.com/js2264/plexembler/pull/21))
- **pypolca with conda**: under `-profile conda`, `mamba` or `micromamba`,
  pypolca 0.4.0 (nf-core's module) took conda's newest samtools, 1.24, which
  refuses its `samtools index -@ <file>` ("invalid thread count"): every
  species with short reads stopped there, in 0.5.0rc1 too. Its environment
  now pins samtools 1.22.1, its image's, which lets the call pass (an nf-core
  patch, `modules/nf-core/pypolca/run/pypolca-run.diff`).
  ([#20](https://github.com/js2264/plexembler/pull/20))
- **A failed run's error, alone**: a run stopped by a step's error no longer
  adds an error of its own (`Invalid method invocation call … on _closure`):
  where a step's outputs are joined to their species, an output whose species
  the run stopped before is left out.
  ([#20](https://github.com/js2264/plexembler/pull/20))
