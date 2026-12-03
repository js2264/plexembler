# Implementation plan

How plexembler gets from its scaffold to the pipeline that [concepts](concepts.md)
describes. The work is cut into **milestones**, each a stage of the pipeline that runs
on real data, and **tracks** that run beside them. A box is ticked in the pull request
that delivers it; a decision taken along the way is written where it applies.

```mermaid
flowchart LR
  M0[M0 Foundations] --> M1[M1 Contigs]
  M1 --> M2[M2 The pool, split]
  M2 --> M3[M3 Chromosomes]
  M3 --> M4[M4 Annotation]
  M4 --> M5[M5 Expression]
  M3 --> M6[M6 Reports and extras]
  M5 --> M6
  M6 --> C[The complete workflow<br>a 0.x release]
  T2[T2 Test data, benchmark pool] -.-> M1
  T1[T1 The package's container] -.-> M1
  T7[T7 chromosomix, metacooler] -.-> M2
  T8[T8 plexembler run, uv] -.-> C
```

## Progress

Where the plan stands on 2026-12-03: each milestone's boxes, its "Done when"
on the benchmark, and its release. A milestone is done when every box of it
is ticked and its "Done when" passes on the benchmark's easy set, which gates
the benchmarks; the medium and hard sets are reported (T2), whatever they
pass (Decisions, "Benchmark gate"). The first release, 0.5.0, is out
(2026-12-01): on PyPI, as the GitHub release `v0.5.0` and as the image
`ghcr.io/js2264/plexembler:0.5.0`. It holds milestones 1 to 5 as they stand,
their open boxes to come, and M6's first steps
([Versions](#versions-0x-for-good)). Its code was benchmarked as its second
release candidate: 0.5.0rc2's run
([2026-11-30](https://github.com/js2264/plexembler/actions/runs/46533342165))
passed every check of the easy set, and 0.5.0 changes nothing but the
version (its own run, [46606204241](https://github.com/js2264/plexembler/actions/runs/46606204241),
runs the same code). The two changes to the polishing that the run of 29
November had not seen are benchmarked with it: #14's Polypolish `--careful`
on the WGS pairs too, and #15's pypolca, nf-core's module (0.4.0); milestones
1 and 2 pass on the easy and medium sets with them. (0.5.0rc1's run failed one
check of the easy set, one of Spar's planted misjoins unflagged, which #21
fixed.) On 2026-12-02, the maintainer left some of the plan's steps out of
the complete workflow ([Decisions](#decisions), "Left out"): their bullets have
no box, and the tables count none of them. With `test_full` green, every box
of M1 to M6 is ticked: the next release is the complete workflow
([Versions](#versions-0x-for-good)). A pull request that ticks a box, or
adds one, updates these tables (`tests/test_plan.py` checks them).

| Milestone | Boxes ticked | "Done when", on the easy set | On the medium set | Release |
|---|---|---|---|---|
| M0 · Foundations | 8 of 9 | (none) | (none) | 0.5.0 |
| M1 · Contigs, per species | 8 of 8 | passes: the milestone is done | passes | 0.5.0: done |
| M2 · The pool, split | 8 of 8 | passes: the milestone is done | passes | 0.5.0, in part; the rest unreleased |
| M3 · Chromosomes | 11 of 11 | passes: the milestone is done | fails: one of Scer's chromosomes not 90 % in one sequence, Spar's chrIII not end to end (T2) | 0.5.0, in part; the rest unreleased |
| M4 · Annotation | 9 of 9 | passes | passes | 0.5.0, in part; the rest unreleased |
| M5 · Expression and tracks | 3 of 3 | passes | passes | 0.5.0, in part; two boxes unreleased |
| M6 · Reports and extras | 6 of 6 | (none) | (none) | 0.5.0, in part; the rest unreleased |

| Track | Boxes ticked |
|---|---|
| T1 · The package's container | 4 of 4 |
| T2 · Test data and the benchmark pool | 7 of 10 |
| T3 · Nextflow's language | 1 of 3 |
| T4 · instaGRAAL and hicstuff, upstream | 0 of 1 |
| T5 · GitHub and the infrastructure | 2 of 4 |
| T6 · nf-core | 1 of 3 |
| T7 · chromosomix and metacooler | 2 of 2 |
| T8 · plexembler run, and uv | 4 of 5 |

## Versions: 0.x, for good

plexembler stays at 0.x, the complete workflow included: there is no 1.0.0 in
this plan. CONVENTIONS.md § 18 allows a minor release before 1.0 to break the
interface, and that is the freedom kept.

- **A milestone is not a release.** The first release, 0.5.0 (2026-12-01),
  holds M1 to M5 as they stood, each one's "Done when" passing on the easy
  set, M2 to M5 with boxes still open, and M6's first steps: there was no
  v0.1.0 to v0.4.0. A minor release is cut when its changes are ready (a
  milestone's open boxes, a step), however many there are: the minor number
  has no ceiling (v0.10.0 follows v0.9.0). `uv run bump-my-version bump
  minor` or `bump patch`, never `bump major`.
- **The complete workflow** is the first release in which every box of M1 to M6
  is ticked and `test_full` is green: a 0.x release like the others, named so
  in its changelog section and in the README.
- **A patch release only fixes**, and never breaks a run.
- **A minor release may break**, said where it does: a *Breaking changes*
  section in its changelog, and `docs/upgrading.md`, a page on moving a run to
  it (CONVENTIONS.md § 9). What can be renamed is first deprecated, with a
  warning, for one minor release (§ 18): a parameter, a samplesheet column, an
  output path, a key of the report.
- **Runs pin their release** (`nextflow run js2264/plexembler -r v0.7.2`):
  [usage](usage.md) says so, and every report names the release it was made
  with.
- **A release candidate first** (`v0.7.0rc1`), when a release needs trying
  before it is out ([contributing](contributing.md#release-candidates)): a
  pre-release of everything a release publishes, its image never `latest`,
  the benchmark and the real pool run on it; its changes stay under
  Unreleased until the release.
- **nf-core releases a pipeline from 1.0.0**, so plexembler stays
  nf-core-compatible rather than becoming an nf-core pipeline (T6).

## Decisions

Taken on 2026-11-26, from the maintainer's answers; each is written again where
it applies.

| Topic | Decision |
|---|---|
| Nanopore data | Mixed or unknown chemistries: a samplesheet column `chemistry` (`r10`, `r9`, or `NA`, told from the reads' median quality), R10.4.1 assumed until then |
| Strains | Haploid or homozygous: one collapsed assembly per species. hifiasm is opt-in; HapHiC and purge_dups were, and are left out (2026-12-02) |
| Hi-C | Arima's kit (DpnII and HinfI): its four junctions are the default; YaHS and instaGRAAL, in its `cpu` mode, were the scaffolders, and YaHS is (instaGRAAL left out, 2026-12-02) |
| Compute | Workstations with and without a GPU, SLURM clusters with and without GPU nodes: every GPU step is opt-in (`-profile gpu`) and has a CPU path |
| GPU steps | Not tested yet: `dorado polish` and Helixer are marked experimental, in the docs and in their parameters' help, until their tests (nf-test's tag `gpu`) have been run on a GPU workstation. CI tests the CPU paths |
| The species of a pool | Of the same genus at most, some pairs at 85 to 95 % ANI: a read goes to a species only when its alignment is unique (`--deconvolve_mapq`) and near-identical (`--deconvolve_min_identity`), and the ambiguous share of each pair of species is reported (M2). Above 95 %, the pair is warned about (M1) |
| RNA-seq | Counts and TPM per species and library; no differential expression (M5) |
| Delivery | A pull request per milestone into `main`, squash-merged by the maintainer: each milestone on its own branch, its pull request stacked on the previous milestone's until that one is merged, then rebased onto `main` |
| Benchmark | Public data of yeasts with T2T references, mixed in silico (T2) |
| Benchmark sets | Three, from the easiest to the hardest (2026-11-27): each plants more of the repeats yeast genomes hold and gives worse long reads and Hi-C, R10 in all three. Milestone 4 counts the characterized genes, not the uncharacterized ORFs (T2) |
| Benchmark checks | A misassembly is a misjoin between two pieces over 10 kb each, QUAST's translocations included (a subtelomere's copy at a contig's end is not one); epsilon is judged on the screened contigs, the first split's, before the screen, reported (2026-11-27) |
| Benchmark gate | The easy set gates the benchmarks; the medium and hard sets are reported, and the medium set does not become the gate when the pipeline passes it (2026-12-01) |
| Telomeres at a join | A join is cut for its telomeres only when both of its sides hold one; a telomere on one side alone is not enough (2026-12-01) |
| Centromeres | Found from the Hi-C contacts between chromosomes (the Rabl configuration), and checked on the benchmark, whose Hi-C now clusters each species' centromeres (its data's version 5); milestone 6's checks, each centromere within 20 kb and two chromosomes joined end to end found holding two, are reported, M6 having no "Done when" (2026-12-02). A scaffold holding two centromeres has the join between them likeliest their fusion cut (a telomere at it, else the odds of its pairs across), as worth trying while it works (2026-12-02) |
| Hi-C polishing | The fallback of a pool without WGS, never a rival to WGS's (2026-11-27): a pool with WGS polishes with it. Milestone 2 asks that it never leave a genome with more errors and be kept when it fixes some; its gain against WGS's is reported, 80 % its aim |
| Upstream | hicstuff, instaGRAAL, chromosomix and metacooler are attached: their changes are prepared there (T4, T7), and worked around here until they are released |
| Left out (2026-12-02) | The maintainer's call: none of these is in the complete workflow, and each could come back as a step of its own. Foreign DNA (FCS-adaptor, FCS-GX, Tiara), haplotigs (purge_dups) and Micro-C's polishing (M2); contamination, further (EukCC, the GC × depth plot), each species' identity (ITS, D1/D2) and the comparative steps (OrthoFinder, synteny; M6); chromosomix's further steps, `pairsqc`, `stats` and `expected` (M3), `magpurity` in the screen (M2), and its pinned store formats (T7); instaGRAAL and HapHiC as scaffolders, curation (`curated_agp`, each candidate's `.pretext` and `.hic`), and the `.hic`, `.pretext` and PNG maps (M3), and the boxes of T4 that would have brought instaGRAAL in; and `manifest.diagram`, the README's metro map being the pipeline's diagram. Their bullets have no box |
| `test_full` | The benchmark's easy set, from its data release, rather than a pool of public data (2026-12-02, T2) |
| The package's container | An image on GHCR per release, `ghcr.io/js2264/plexembler:X.Y.Z`, built from the released wheel; PyPI later (T1), from 0.5.0 on (T8) |

## How a step is built

Every box below is done when all of this is:

1. **Its tools.** An nf-core module (`nf-core modules install`), or a local
   module in nf-core's form: `modules/local/<tool>/`, a conda environment and
   its Seqera container, a `stub:` block, versions in the `versions` topic, a
   `meta.yml`. Logic of plexembler's own is a `plexembler <command>` (Python,
   tested in-process, 80 % covered) that a local module runs: never a `bin/`
   script.
2. **Its subworkflow**, under `subworkflows/local/<name>/`, with nf-test: a real
   test and a `-stub` test, on `tests/data/` (the plumbing) and, from M1, on the
   benchmark pool's small set (T2).
3. **Its configuration.** Arguments and publishing in `conf/modules.config` (a
   species' results under `species/<species>/`, a pool's under `pools/<pool>/`),
   resources by label in `conf/base.config`, parameters in `nextflow.config` and
   `nextflow_schema.json` (then `docs/parameters.md`).
4. **Its documentation.** Its outputs in `docs/output.md`, its parameters and
   columns in `docs/usage.md`, its tools in `CITATIONS.md` and
   `toolCitationText()`, its entry in `docs/changelog.md`.
5. **Its numbers in MultiQC**, through MultiQC's own module for the tool or the
   step's `_mqc` file, and, from M6, in the species' report.

## M0 · Foundations

The repository, and what every later step relies on. Released in 0.5.0,
with M1 to M5.

- [x] The pipeline on nf-core's template (nf-core/tools 4.2.2, strict syntax,
      topic channels, nf-schema 3, Nextflow ≥ 26.04.0), the package on
      chromokit's copier template, the docs site in chromokit's look.
- [x] The species and pooled libraries samplesheets: relative paths read from
      the samplesheet's folder, rows of a species or a library merged, pools
      checked against each other.
- [x] The reads' QC: NanoPlot per species, FastQC per pooled library, MultiQC.
- [x] `plexembler rename` (`<species>_<contig>`), and the command line's log
      (CONVENTIONS.md § 11).
- [x] CI: the package (`ci.yml`), the pipeline (`pipeline.yml`: lint, nf-core
      lint, nf-test on Nextflow 26.04.0 and the newest), the docs, the
      changelog check, the release, Dependabot.
- [x] Unknown values (`NA`) in the species samplesheet, and its `chemistry`
      column.
- [ ] GitHub's settings (T5).
- [x] The benchmark pool (T2): its three sets, `benchmark-data-v4`, released by `benchmarks.yml` (v1 never was; v2 was, by the workflow's first run).
- [x] The package's container, which M1's local modules need (T1).

## M1 · Contigs, per species

**Goal:** for each species, its nanopore contigs, polished, with their checks;
usable as a draft genome on its own.

- [x] **Nanopore input.** FASTQ or Dorado's unaligned BAM (`samtools fastq -T '*'`,
      keeping its tags), a species' runs as one FASTQ; filtered by length and
      quality (`chopper`, the quality by chemistry); capped at
      `--ont_max_depth` (100×) of the longest and best reads (`filtlong
      --target_bases`). The samplesheet's `ont` takes `.bam`. The species'
      `chemistry` sets Flye's mode (`--nano-hq` for `r10`, `--nano-raw` for
      `r9`) and Medaka's model; `NA` is told from the reads' median quality
      (NanoPlot; Q15 and above: `r10`).
- [x] **What the samplesheet leaves unknown** (`NA`): the genome size, from the
      nanopore reads (LRGE), before the depth cap needs it; the k-mer spectrum
      of the species' nanopore reads fitted by GenomeScope2 as a diploid's,
      reported (nanopore errors inflate its heterozygosity: a hint, not an
      answer), the species treated as haploid. Each estimate is reported as
      one, beside what the samplesheet gave when it gave something. To come:
      its own WGS reads, once M2 has split them, fitted again, with Smudgeplot
      (M6, "Ploidy").
- [x] **Assemblers, as candidates** (`--assemblers flye`, by default): Flye,
      `--no-alt-contigs` for a haploid species; hifiasm `--ont` opt-in
      (`--assemblers flye,hifiasm`), for R10 reads, `-l0` for a haploid species
      (nf-core: `flye`, `hifiasm`, `gfatools/gfa2fa`).
- [x] **Contigs named after their species:** `plexembler rename`, in a local
      module `PLEXEMBLER_RENAME` (plain FASTA: Medaka indexes it). A circle
      that the assembler wrote as copies of itself is cut to one copy there,
      before Medaka, the checks and the screen see it: on some runs of the
      benchmark, Flye wrote Cgla's 20 kb mitochondrion as one 40 kb contig,
      which QUAST counted as a misassembly. The copies are found on the
      sequence (whole, near-identical); Flye's `assembly_info.txt` keeps the
      contigs it says are linear whole, and hifiasm gives no such table.
- [x] **Nanopore polishing** (`--ont_polisher medaka|dorado|none`): Medaka
      (nf-core `medaka`); `dorado polish` (local, `process_gpu`, experimental
      until tested on a GPU) for Dorado's BAMs. Its nf-test is its stub's
      alone: the real one, tagged `gpu` (Decisions), is to be written.
- [x] **The genome checks**, a subworkflow `GENOME_QC` that every later stage
      reuses: `gfastats` (contiguity); BUSCO in genome mode, with the
      samplesheet's lineage or `--busco_lineage` (BUSCO's choice by default),
      the lineages downloaded once, at the start, when every species' is named
      (nf-core's `busco/download`, `BUSCO_LINEAGES`), or given (`--busco_db`),
      and read offline by every BUSCO run; Merqury's QV against the pool's WGS k-mers
      (valid per species: an assembly k-mer missing from the pool is an error)
      or, for a pool without WGS, the species' own nanopore k-mers; its
      completeness against the species' own nanopore k-mers (the pool's short
      reads mix the species) (subworkflow `KMERS`); the assembly graph (GFA).
      compleasm's summary is read by `plexembler select`, for a later option.
- [x] **One candidate kept:** `plexembler select --step assembly`: BUSCO
      complete minus duplicated, then QV, then contig N50, each with a
      tolerance; a samplesheet column `assembler` names one instead. Every
      candidate stays under `species/<species>/candidates/assembly/`.
- [x] **Identity between the species of a pool:** `skani triangle`, then
      `plexembler ani` → a matrix and each pair's verdict; a warning above 95 %
      ANI, where the pool's short reads stop telling two species apart, and a
      pair of the same genus named as one from 85 %.

**Done when**, on the benchmark pool (T2): each species' BUSCO is within 1 point
of its reference's; QV ≥ 40 after polishing; QUAST against the T2T references
finds no misassembly over 10 kb in the kept candidate (a misjoin between two
pieces over 10 kb each: Decisions, "Benchmark checks").

## M2 · The pool, split { #m2-the-pool-split-v020 }

**Goal:** the pooled libraries split between the species; the contigs polished
with their own species' short reads (WGS, or Hi-C cut at its junctions), and
screened.

- [x] **`POOL_DECONVOLVE`**, the pool-level subworkflow
      ([concepts](concepts.md#deconvolution)): the contigs of every species of a
      pool in one reference; `bwa-mem2` (`-5SP` for Hi-C), a pair's records
      together as it writes them; `plexembler split` (`samtools view`'s SAM, in
      a local module) gives each pair to the species
      of its best unique alignments: WGS proper pairs, Hi-C pairs whose mates
      both land in one species (pairs between species counted, not kept), at
      `--deconvolve_mapq` (20) and an identity of at least
      `--deconvolve_min_identity` (98 %): a read of a region missing from its
      own species' contigs would otherwise go, unique, to a sister species'
      copy, 85 to 95 % identical (Decisions). It writes each species' pairs (FASTQ;
      alignments, for RNA-seq: M4) and the pool's numbers: each species' share of each
      library, the ambiguous fraction of each pair of species, the pairs between
      species and the random-ligation rate ε (Hi-C: the pairs between species
      over 1 − Σpᵢ²), and, for Hi-C, the unique pairs between contigs (the
      screen's Hi-C signal); 10 % of each library's pairs held out, by a hash of
      their names, for the QV guard. Duplicates are dropped by `plexembler split`
      itself (the mates' 5' ends), not by `pairtools dedup`. To come: a pool's
      channels grouped with `groupKey(pool, n_species)`, so that a pool starts as
      soon as its own species are ready (today, every pool waits for all).
- [x] **The polishing reads** (`--polish_reads auto|wgs|hic`, `auto` by
      default): a species' WGS pairs when its pool has a WGS library; when it has
      none, its **Hi-C reads, cut at their ligation junctions**. A Hi-C read is
      chimeric at a junction, but the pieces between junctions are genome, read
      with the same chemistry as WGS. `plexembler digest` cuts each read with
      hicstuff's rule (`cutsite_read`: 4 bases into the junction, so that each
      piece keeps its half of the site), from the junctions of the library's
      `enzymes` (DpnII's `GATCGATC`; Arima's four); drops the pieces under
      40 bp (`--min-piece`); and writes every piece once, as single-end reads:
      a Hi-C pair is two loci, not a fragment, and its pairing would mislead a
      polisher. Before cutting, duplicate pairs go (Hi-C libraries carry more
      PCR duplicates than WGS: `plexembler split` drops them, as above),
      and a piece takes the species its pair was given. The reads with 0, 1 and
      2 or more junctions are counted: a ligation-efficiency figure for the
      report. (hicstuff's own `cutsite` pairs the pieces again; a mode of it
      that writes them once, unpaired, would replace `plexembler digest`, T4.)
      To come: `both`, and `--min_polish_depth` (30×), Hi-C for a species whose WGS
      depth is too low: the WGS pairs and the Hi-C reads pooled in one round,
      where the WGS alone are too thin. Not Hi-C after WGS, nor the two side by
      side with the best kept: both are Illumina reads, of one error profile,
      and Hi-C adds depth, unevenly, not evidence; WGS fixed more for every
      species of the benchmark's medium set. Measured on the benchmark first.
- [x] **Short-read polishing** (`--sr_polisher polypolish,pypolca|none`):
      Polypolish on `bwa mem -a` alignments of the species' reads, single-end for
      Hi-C pieces (its insert-size filter needs true pairs), alignments with
      more than 5 clipped bases dropped (a junction the cutting missed), and
      `--careful`, which leaves out the reads aligned more than once: a single
      piece from a repeat aligns to every copy, and voted there for the other
      copies' bases (on the benchmark's easy set, Spar's errors against its
      reference went from 2.14 to 5.51 per 100 kb, 0.51 with it). WGS pairs ran
      without it at first, but they do the same in a family of near-identical
      genes: on a real pool of *S. pombe* 972 h⁻ and *S. cerevisiae* S288C
      (public reads; R9.4.1 and R10 nanopore, 40× WGS), Polypolish without it
      added 396 substitutions to *S. cerevisiae*'s genome against R64, in
      tight clusters in IMA3/IMA4, VTH1/VTH2 and the ERR and PAU genes, and 98
      to *S. pombe*'s; with it, 6 and 18, while it fixed as many indels (153
      against 138; 3,140 against 3,143). Held-out pairs cannot see these: the
      k-mers they introduce are real, the other copy's. Then pypolca
      (nf-core's `pypolca/run`). Hi-C's coverage is uneven, highest near
      restriction sites: a base it does not cover is left as it was, not
      changed. The guard: Merqury's QV
      before and after on k-mers of 10 % of the pairs, held out of the polishing
      (the polishing reads' own k-mers would flatter it, and Hi-C's uneven
      coverage makes a QV from its k-mers pessimistic); the polished version is
      kept only if it is better (`plexembler select --step polish`): by the
      k-mers it changed, since the next item, the QVs of the draft, Polypolish's
      and pypolca's reported beside them. pypolca runs `--careful`.
- [x] **A polishing guard that sees past the held-out pairs' sampling.** The
      held-out pairs are thin: on the benchmark's medium set, a held-out tenth
      of the Hi-C reads misses 197,501 to 272,975 of a genome's 21-mers by
      chance, which holds their QV near 18 whatever the genome's quality. A
      polishing's gain or harm moves it by hundredths, and the QV's tolerance
      (1, then 0.1) kept every draft there: the Hi-C polishing raised it by
      0.01 to 0.07, although, against the references, it took Cgla's errors
      from 5.00 to 0.65 per 100 kb, Spar's from 8.03 to 5.52 and Scer's from
      47.92 to 45.62. A polishing is now judged by the k-mers it changed
      (`MERYL_CHANGES`): the draft's that the held-out pairs lack and that it
      removed (fixed), against those it made that they lack (introduced). The
      k-mers the pairs miss by chance, where no polishing touched the draft,
      are the same in every candidate, and cancel out. There, the Hi-C
      polishing fixed 2,233 for 147 introduced (Scer), 920 for 108 (Spar) and
      920 for 211 (Cgla), and is kept; the WGS pairs' choices are unchanged
      (2,101 for 80, 1,248 for 7, 968 for none). The selection table gives both
      counts (`kmers_fixed`, `kmers_introduced`).
- *Left out ([Decisions](#decisions), 2026-12-02):* **Micro-C** (`enzymes` is
      `none`) has no junction sequence to cut at: such a pool's species stay
      polished with nanopore reads alone, by default. Polishing with the clipped
      local alignments of its reads (primary and supplementary segments, the
      clipped bases left out) is tried on the benchmark first, and offered only
      if it helps.
- [x] **The pool's Hi-C map, species as genomes:** every Hi-C pair of the
      pool, those between species included, binned on the pool's contigs as a
      `.metacool` whose genomes are the species (`metacooler create pairs`, the
      contig-to-species table from the contigs' names). `metacooler qc`, `ps
      --by genome` and `network` give each species' contacts, P(s) and the
      contacts between species, the noise floor's raw material; chromosomix
      opens it as it opens a metagenome's map. Done: on the contigs and on the
      final genomes (`pools/<pool>/hic/`), each library's pairs from its
      alignment for the split, deduplicated as each species' map's are, and
      `metacooler report`'s row in MultiQC (T7's image); the contigs' map
      again as the screen assigned them (`metacooler reassign`).
- [x] **The contig screen,** `plexembler screen`, which weighs three signals for
      each contig: the nanopore reads of every species of the pool mapped on the
      pool's contigs (`minimap2 -x map-ont`, the pool's cross-talk matrix); its
      identity to the other species' contigs (`minimap2 -x asm10`); and its Hi-C
      contacts outside its species, from `plexembler split`'s unique pairs
      between contigs (`chromosomix magpurity` on the pool's `.metacool` was
      left out, 2026-12-02). A verdict per contig, keep, move, drop or organelle,
      with its evidence and thresholds; a move renames the contig
      `<species>_<contig>` (`metacooler reassign` for the pool's map:
      `<pool>.screened.metacool`).
      Each depth is against the species' own: on the contigs its reads cover
      the most. On the benchmark's easy set, bleed-through assembled into all
      of Cgla's genome, longer than Spar's own contigs, had set Spar's depth;
      the screen kept it as Spar's, and the pool's split then found 360,598 of
      Cgla's WGS pairs ambiguous, leaving it 4,856 (js2264/plexembler#8).
      A haploid species' contig (its `ploidy` 1) half of which a longer contig
      of its own holds, 90 % identical, and its reads cover under 0.75 of
      their depth, is dropped too: a stretch the assembler wrote twice (on the
      benchmark's medium set, Scer's contig 1, below). A diploid's such contigs
      are its haplotigs, which purge_dups would take (left out, below).
- [x] **Organelles and plasmids:** the mitochondrial contig, by circularity, GC,
      depth and `miniprot` hits of a small set of yeast mitochondrial proteins
      (`assets/`), kept apart as `<species>_chrM`. Today by depth and GC (the
      screen's `organelle` verdict); circularity (Flye's table, which
      `plexembler rename` reads already: its names table's `circular`) and
      miniprot's hits to come.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Foreign DNA:** FCS-adaptor
      always; FCS-GX with `--fcsgx_db` (nf-core's subworkflow
      `fasta_clean_fcs`); Tiara's labels (eukaryote, prokaryote, organelle) for
      the report.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Haplotigs:** purge_dups
      for a species whose new column `purge` says so; never by default, never
      for a hybrid (it would remove a subgenome). A haploid species has none:
      what the screen drops of its contigs is the assembler's.
- [x] **The pool's Hi-C on the screened contigs** (a second `POOL_DECONVOLVE`,
      its WGS too): the pairs each species is polished and scaffolded with
      (M3), none lost to another species' copy of its DNA as in the first
      split; its tables give each species' share of each library, in its
      report and in MultiQC (`pools/<pool>/deconvolution/screened/`).

**Done when**, on the benchmark pool: ≥ 99.5 % of the assigned pairs go to their
true species (the reads' names carry it) for pairs of species below 90 % ANI;
ε within 10 % of the simulated rate, on the screened contigs; every planted bleed-through contig moved
or dropped; no species' QV lower after polishing; polishing with digested Hi-C
alone, the fallback of a pool without WGS, never leaves a species with more
errors, and is kept when it fixes some, species by species (its gain against
WGS's reported, 80 % its aim: Decisions, "Hi-C polishing").

## M3 · Chromosomes { #m3-chromosomes-v030 }

**Goal:** each species' genome, scaffolded with its Hi-C pairs and finished, and
its Hi-C maps.

- [x] **Pairs per species:** `pairtools parse/sort/dedup` on the species'
      Hi-C alignments to its genome (4DN `.pairs.gz`, with the `#chromsize`
      lines instaGRAAL reads; pairtools' stats in MultiQC). On the contigs too,
      from YaHS's alignments, to score its joins before the cut (below).
- [x] **Scaffolders, as candidates:** YaHS (nf-core `yahs`), its motifs from
      the library's `enzymes` (none for Micro-C), in two passes, the second
      (`-a`) on the first's scaffolds, its candidate in
      `candidates/scaffold/yahs/`, beside the contigs as they are (below).
      Left out (2026-12-02, [Decisions](#decisions)), and `--scaffolders`
      with them: instaGRAAL, a local module `INSTAGRAAL_ENDTOEND`
      (`instagraal-endtoend contigs.fa pairs.gz -e <enzymes> --mode cpu`, or
      its MCMC and refine on a GPU), which waited for its CPU image (T4); and
      HapHiC, opt-in, for species with a `ploidy` of 2 or more and an
      `n_chromosomes`.
- [x] **Layouts as AGP:** `plexembler agp`: instaGRAAL's `final_info_frags.txt`
      to AGP (until instaGRAAL writes one, T4); AGP to FASTA, checked against the
      contigs. Done: the fragments of a contig that follow each other merged
      into one component; each component checked against the contigs (its
      contig, its bounds, no part twice), and the parts the layout leaves out
      kept as unplaced sequences, so that no base is lost. A command of its
      own: the pipeline was to run it on instaGRAAL's layouts, which are left
      out (above).
- [x] **Each join scored:** `plexembler junctions`: the pairs across each
      join against the species' own contact decay P(s), from the pairs within
      its contigs, and the joins they do not support (`genome/qc/junctions/`).
      (`instagraal-refine` as a second opinion went with instaGRAAL.)
- [x] **The unsupported joins cut:** YaHS's joins scored before the genome is
      written, from the pairs on the contigs placed through its AGP
      (`plexembler junctions --contigs`, `candidates/scaffold/junctions/`),
      and each join they do not support cut, its two sides two scaffolds
      (`plexembler finalize --cut`); a join too thin to judge kept, unless
      a contig five windows long or more fits it reversed (on 0.5.0rc1's
      benchmark, Spar's planted inversion on the easy set: the coverage rule
      counted none of chrIII's end, a repeat chrVI's end shares, and its
      reversed fit, 0.90, was not weighed). Both
      counts on the positions whose mates' coverage is half to twice the
      genome's mean, which leaves out the repeats contigs end in. On the
      benchmark's medium set it cuts YaHS's join of Scer's chrI to its chrVI,
      at their two Y' ends; on the hard set, one of Spar's (QUAST's
      misassemblies 3 to 2). Without the coverage rule it would have cut both
      of Cgla's hard joins (0.18 and 0.03 of their expected pairs), both true,
      and Spar's across its Ty1 array. Each of a join's contigs at least two
      windows long is tried reversed too, and a join whose pairs fit another
      orientation twice as well is unsupported: on the easy set, the planted
      inversion of Spar's chrIII joins its middle, a Ty1, to its right end, a
      7 kb unit twice in tandem that chrVI's end shares. The coverage rule
      leaves both out (a fifth of the right side counts), and the bins left,
      far from the join, have about as many pairs across as chrIII's middle
      and end share, 180 kb apart: 25 where 123 are expected (0.203), which
      the ratio alone passed (1 of Spar's 2 planted misjoins flagged, on CI
      and locally). With the right side reversed they fit at 0.85, and the
      join is unsupported; the true joins' best other orientations fit at
      0.07 to 0.23, theirs 0.84 to 1.25. And a join between two contig ends
      that each hold a telomere is unsupported, whatever its pairs
      (`plexembler junctions --telomeres`): on a real pool, YaHS joined
      *S. pombe*'s chrI to its chrII end to end, and *S. cerevisiae*'s chrIX
      to its chrI, each join `thin`, the coverage rule trusting next to no bin
      near a chromosome's end (docs/real-runs.md). And a scaffold holding two
      centromeres (`plexembler centromeres` on the same pairs, M6) has the
      join between them likeliest their fusion cut (`plexembler junctions
      --centromeres`):
      on a real map of *S. cerevisiae*, each of 12 fusions of two chromosomes
      end to end held a second centromere 0.79 or more of the first, each
      normal chromosome 0.18 at most.
- [x] **Telomeres:** `tidk explore` (nf-core's module) finds candidate
      repeats at the contigs' ends when the samplesheet has none, and
      `plexembler telomeres` chooses, among them and a few known repeats, the
      one whose tracts point outwards at the most ends (tidk's first is often
      a subtelomeric repeat, which points both ways: `AATAGAT` on
      *S. paradoxus*' reference, `AAATAAT` on the medium set's
      *S. cerevisiae* contigs; and its exact runs rank *S. pombe*'s irregular
      units 180th and lower on its reads' ends), then finds each sequence's
      telomeres, at its ends and inside it, on the contigs and on the genome,
      and counts the chromosomes with telomeres at both ends. Not `tidk
      search`, nor nf-core's subworkflow `fasta_explore_search_plot_tidk`
      around it: its count of one exact unit, `TGTGGG`, found 0 to 17 in R64's
      terminal windows of 200 bp and up to 16 in its internal ones, budding
      yeast's TG1-3 being irregular; a tract is scored on the repeat's 3-mers
      instead, and counts as a telomere only at an end, pointing outwards (on
      nanopore reads of *S. cerevisiae* and *S. pombe*, 447 and 156 read ends
      with a tract pointing outwards, 4 and 0 inwards). Internal tracts are as
      long as telomeres in yeasts (up to 323 bases in *S. paradoxus*'
      reference, between subtelomeric repeats); a G-rich tract followed by a
      C-rich one is two ends joined. The contigs' telomeres tell YaHS's joins
      of two chromosome ends (below).
- [x] **One candidate kept:** `plexembler select --step scaffold`: no unsupported
      join (unless every candidate has some), then the most T2T chromosomes,
      then the number of scaffolds nearest `n_chromosomes` (a term left out when
      it is `NA`), then N50; a samplesheet
      column `scaffolder` names one instead. The karyotype found, T2T
      chromosomes first, is reported against the one given. Done, each
      candidate finished as a genome (`candidates/scaffold/<candidate>/`) and
      its telomeres found, the kept one finished again as the species'
      genome. The candidates are YaHS's scaffolds, its unsupported joins cut,
      and the contigs as they are (decided on 2026-12-01), so that a species
      whose contigs already are its chromosomes stays unscaffolded (the
      samplesheet's `scaffolder`: `yahs` or `contigs`). A chromosome counts
      as T2T only when each join in it is supported (decided on 2026-12-01):
      on a real *S. pombe* assembly, chrI kept its left telomere alone and
      chrII its right, and YaHS's chrII+chrI, a `thin` join, would have been
      one T2T chromosome. "The number of scaffolds" counts those of
      `--min_chromosome` bases or more. `finalize`'s naming is unchanged
      (decided on 2026-12-01): with `n_chromosomes` given, the longest that
      many are the chromosomes, fragments too.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Curation:** a samplesheet
      column `curated_agp` replaces the kept layout with a curated one, checked
      against the contigs; each candidate's `.pretext` and `.hic` with its AGP
      are written for PretextView and Juicebox.
- [x] **Finishing:** `plexembler finalize`: chromosomes named by size
      (`<species>_chr01`, …, the samplesheet's `n_chromosomes` of them, or every
      scaffold of `--min_chromosome` or more), `<species>_chrM`,
      `<species>_unplaced_01`; bgzip, `.fai`, `.gzi`, `chrom.sizes`, the names'
      table, the AGP in the new names; a species without Hi-C finished from its
      contigs. To come: gap closing (TGS-GapCloser, local) and telomere
      extension (teloclip, local) behind `--close_gaps` and
      `--extend_telomeres`; a related reference (`--orient_reference`) to
      orient the chromosomes (`ragtag`), never reorder them.
- [x] **The pool on the final genomes** (a third `POOL_DECONVOLVE`: WGS, Hi-C):
      each species' WGS pairs written as its alignments on its genome
      (`plexembler split --write alignments`), its depth's track (M5), with no
      second alignment; Hi-C counted alone (`--write none`). Its tables, each
      species' share of each library on its genome, are MultiQC's and the
      reports'. The second split, on the screened contigs, gives the pairs each
      species is polished, scaffolded and mapped with.
- [x] **Maps:** `cooler cload pairs`, `zoomify --balance` (`.mcool`, done:
      `species/<species>/hic/`); the pool's map on the final genomes, a
      `.metacool` again, where the blocks between species show the noise
      (done: `pools/<pool>/hic/`, M2). Left out (2026-12-02,
      [Decisions](#decisions)): `.hic` (hictk, local), `.pretext` and PNG
      (`pretextmap`, `pretextsnapshot`).
- [x] **The maps' checks, by chromosomix's command line**, in its image (T7),
      which conda's profiles leave out (`--skip_map_checks`): `chromosomix
      mapreport` (the map's report, its MultiQC sections; done:
      `species/<species>/hic/qc/`). Left out (2026-12-02,
      [Decisions](#decisions)): `chromosomix pairsqc` per species (pair
      classes against the library's enzymes, distance to the cut, the four
      orientations' P(s)), `chromosomix stats` (pairtools' counts, for
      MultiQC), `chromosomix expected` (the P(s) that `plexembler junctions`
      scores joins against).

**Done when**, on the benchmark pool: ≥ 90 % of the reference chromosomes are
T2T in the kept candidate; no misjoin against the T2T references (between two
pieces over 10 kb each: Decisions, "Benchmark checks"); the
benchmark's planted misjoins are flagged by `plexembler junctions`.

## M4 · Annotation

**Goal:** each species' genes (GTF, GFF3, proteins), repeats, non-coding RNAs and
mitochondrial genes.

- [x] **Repeats:** RepeatModeler2 (a library per species), RepeatMasker →
      soft-masked genome (`--repeats`). The repeat landscape, to come.
- [x] **RNA-seq, split:** STAR on the pool's final genomes (introns capped at
      5 kb, `--alignIntronMax 5000 --alignMatesGapMax 5000`: compact genomes get
      false splices otherwise), `plexembler split --type rnaseq` (unique hits,
      each species' pairs kept as alignments, already on its genome: no second
      alignment); each species' libraries merged for the gene models.
- [x] **Genes:** BRAKER3 `--fungus` (nf-core `braker3`) with the species' RNA
      alignments and OrthoDB's fungal proteins (`--orthodb_proteins`, given;
      its download to the cache, to come), as hints to AUGUSTUS's model of
      `--augustus_species`, without training: on the benchmark's second set,
      GeneMark-ET failed on S. cerevisiae's 14 introns, and the models BRAKER3
      trained on Spar and Cgla found 88.8 and 87.4 % of their genes, where
      S. cerevisiae's model found 94.0 and 95.1 % ab initio. `--braker_train`
      trains on the species (far from any model, rich in introns). Without
      RNA-seq, BRAKER on the proteins alone; with neither, AUGUSTUS ab initio
      with a trained species (`--augustus_species`, local module). To come: GALBA, if it does better
      than BRAKER on proteins on the benchmark; Helixer (local, GPU,
      experimental until tested on one) as a second candidate
      (`--gene_predictors braker,helixer`), scored by BUSCO's proteins and
      OMArk.
- [x] **Formats:** `plexembler genes`, in place of AGAT: GTF and GFF3, locus
      tags `<species>_000010`, proteins translated with the species'
      `genetic_code`, any of NCBI's tables (CUG is a sense codon in tables 1,
      12 and 26 alike: gene structures do not change, proteins do; a protein
      with a stop inside is warned of), CDS, a table of the genes. AGAT's
      statistics with the checks.
- [x] **The genetic code, checked:** Codetta (Shulgina and Eddy 2021) infers each
      species' nuclear code from its genome, the organelles left out: it is
      the code used when the samplesheet says `NA`, and a warning when it
      differs from the one given (`plexembler code`: the table with the
      fewest disagreements, on a tie the one given). With `--codetta_db`
      (Codetta's Pfam), a large database: off by default (Decisions). Codetta
      has no package: plexembler's image holds it, at v2.0's commit, with
      HMMER 3.4 (bioconda has Codetta's 3.3.2 for amd64 alone).
- [x] **Non-coding RNAs:** tRNAscan-SE (`-E`), barrnap (`--kingdom euk`: the rDNA
      locus), Infernal with Rfam (`--rfam_cm`, `cmscan --cut_ga --rfam`).
- [x] **Functions:** eggNOG-mapper (orthologue names, GO, KEGG, EC, Pfam) and
      InterProScan, each with its data (`--eggnog_db`, `--interproscan_db`),
      either or both → `functions.tsv` (`plexembler functions`).
- [x] **The mitochondrial genome's genes,** with the yeast mitochondrial code
      (table 3): MFannot, then `plexembler mito` (GFF3, a table). On the
      benchmark's mitochondria, MFannot finds the 8 proteins of each yeast's,
      their introns' ORFs, RNase P's RNA and most tRNAs (S. cerevisiae's 25,
      S. paradoxus' 23, C. glabrata's 23), and misses three rRNAs of six
      (S. cerevisiae's rnl, S. paradoxus' rns and rnl). MitoHiFi was not
      measured: its contig mode needs a related mitogenome, downloaded from
      NCBI per species, which a pool's run does not have, and it has no conda
      package either. MFannot runs in its authors' image of 2021, pinned: their
      1.0 keeps its data in `/root`, which only root can read, so it ran
      neither under Docker as the user (the benchmark's first run of it failed
      so) nor under Apptainer; and MFannot needs a name for its user, which
      Docker's has none of in the image, so it runs as root there, its files
      handed back. The two images find the same genes on the benchmark's
      S. cerevisiae and C. glabrata mitochondria; 4 of them start a few bases
      apart (1.0's match the R64 reference's).
- [x] **Annotation checks:** BUSCO's proteins, OMArk (local, with
      `--omamer_db`), AGAT's statistics, the RNA-seq reads in genes
      (featureCounts' summary in MultiQC, M5's counts); OMArk's completeness
      and consistency in the species' report.

**Done when**, on the benchmark species with reference annotations: ≥ 90 % of
the characterized reference genes found, the uncharacterized ORFs left out
(Decisions; a predicted CDS over 80 % of each reference CDS, at 95 % identity:
the genome's coordinates are not the reference's, which gffcompare would need);
BUSCO's proteins within 2 points of BUSCO's genome.

## M5 · Expression and tracks

**Goal:** each species' expression tables, counts and TPM, and its coverage
tracks. Differential expression is out of scope (Decisions).

- [x] **Counts:** featureCounts on each RNA-seq library's per-species
      alignments, its strandedness `--rnaseq_strandedness` (from Salmon's
      library type, to come).
- [x] **TPM:** Salmon on the pool's transcripts, every species with its genome
      as decoy, so that a read of a gene shared by two species is shared by
      Salmon's EM; TPM within each species, from that species' reads alone.
      `plexembler expression` writes `<species>.counts.tsv` and
      `<species>.tpm.tsv`: genes × libraries (`<condition>_<replicate>`), and each
      gene's ambiguous fraction. Done: the counts, featureCounts', on the
      split's pairs; the TPM, Salmon's on the pooled library (each species'
      transcripts spliced by gffread; its library type found from the reads),
      each gene's as a share of its species' genes'; and each gene's share of
      its compatible reads another species' transcripts could explain too
      (`<species>.ambiguous.tsv`, from Salmon's equivalence classes).
- [x] **Tracks:** bigWig of the RNA-seq (by strand), the WGS and the nanopore
      reads (`deeptools bamCoverage`): each WGS library's depth from the pool's
      split on the final genomes, `<species>.<library>.bigWig`, in the
      browser's store too.

**Done when**, on the benchmark pool's simulated RNA-seq (known TPMs):
Spearman's ρ ≥ 0.9 for every species.

## M6 · Reports and extras

- [x] **`plexembler report`**, on chromokit's report kit (CONVENTIONS.md § 12):
      per species, `report.txt`, its MultiQC row and its page: the summary;
      its share of the pool; the candidates and the choice; contamination; a
      karyotype (chromosomes, telomeres, centromeres, rDNA, chrM); BUSCO, QV,
      OMArk; the annotation; the expression; versions and methods. A pool's
      report beside it (`pools/<pool>/`). Done on the kit's own page: the
      assembly and polishing, the share of each library, the screen, the
      chromosomes, BUSCO and QV, the joins, the genes and BUSCO on the
      proteins, the expression, the closest known genome and its dotplot.
      And then its own template and plots (`src/plexembler/templates/`,
      the kit untouched): a section per step, labelled; its karyotype, each
      chromosome and organelle to scale with its telomeres, centromere (two
      on a dicentric one) and rDNA loci (barrnap's 18S, 5.8S and 28S genes
      within 20 kb); its share of each library; its chromosomes' copies and
      allele balance. And the pool's report (`plexembler pool-report`,
      `pools/<pool>/`): its species, each linked to its own page, each
      library's pairs by what became of them, the ANI and the Hi-C contacts
      between its species, the screen, and the reads its species share.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Contamination, further:**
      EukCC; a GC × depth plot of the contigs, labelled by Tiara, FCS-GX and the
      screen.
- [x] **Ploidy, heterozygosity, aneuploidy:** Clair3 (nanopore) and bcftools (WGS)
      → allele balance; `mosdepth` by chromosome → copy number; Smudgeplot on the
      species' WGS reads. Done: `plexembler ploidy` on the final genome
      (`genome/qc/ploidy/`, on by default, `--skip_ploidy`): each chromosome's
      copies from the median depth of its windows of 10 kb, by library, a
      chromosome gained or lost when every library says so; the heterozygous
      sites' balance fitted, as nQuire does (Weiß et al. 2018), by a mixture of
      binomials at each ploidy's fractions (2, 3, 4) and a share of noise, the
      smallest BIC winning, which told the three apart on simulated sites of 15
      to 40 reads; fewer than 0.1 sites per kb says haploid, or homozygous;
      Clair3's model by chemistry (`--clair3_model`), every contig called, no
      phasing; Smudgeplot when its table of k-mer pairs holds 100 rows or more,
      a haploid's too few, on which it fails, and, where it finds no smudge even
      so (a haploid's pairs from noisy reads, all errors: the benchmark's hard
      set, whose run it stopped), its failure ignored, the ploidy weighed
      without it. The samplesheet's ploidy checked against each estimate, in
      the log, the report and MultiQC.
- [x] **Centromeres from Hi-C:** `plexembler centromeres`, from the
      inter-chromosomal contacts of the Rabl configuration, as centurion does
      (Varoquaux et al. 2015; Marie-Nelly et al. 2014) → `centromeres.bed`.
      Done: each chromosome's centromere where its contacts with the others'
      centromeres peak together (`genome/qc/centromeres/`, the report's table
      of chromosomes, a track of the browser's), held to 39 shuffles of the
      map, and a chromosome with two found (`dicentric`). On real maps (GEO):
      all 16 of *S. cerevisiae*'s within 9 kb, with 200,000 pairs or 2
      million, growing or quiescent; *S. pombe*'s 3, each interval holding its
      centromere. On the benchmark's simulated Hi-C, each species' within
      5 kb in every set. YaHS's scaffolds' centromeres too
      (`candidates/scaffold/centromeres/`), whose two in one scaffold cut the
      join between them likeliest their fusion (M3).
- [x] **Each species' closest known genome, and a dotplot against it**
      (by default; `--skip_closest_genome` to go without): the genome's k-mers against a sourmash database of
      genomes (sourmash's prepared NCBI ones; `sourmash gather`), its closest
      genomes named with their ANI and lineage (the database's taxonomy, CSV
      or SQLite, by `sourmash tax annotate`; `plexembler closest`); the
      closest one's sequence downloaded from NCBI Datasets, the genome aligned
      to it (minimap2 `-x asm20`) and drawn against it (`plexembler dotplot`,
      also in the report). Decided on 2026-11-27: the database is given
      locally, and the download never fails a run: without network, a warning
      and no dotplot. Decided on 2026-11-30: on by default, sourmash's
      fungal reference genomes of NCBI's eukaryotes (k=51) and their
      lineages downloaded once, at the start (nf-core's aria2, which checks
      the server's certificate, patched), as BUSCO's lineages are; a file
      given is read where it is: the real yeast run of 28 Nov had neither
      closest genome nor dotplot. (BUSCO's lineages and Medaka's R9 model come from the
      network too: [usage](usage.md#the-network) lists each download.) To come: the
      closest genome as `--orient_reference`'s default (M3), which needs the
      search on the contigs.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Each species' identity:**
      ITS (ITSx, local) and the D1/D2 domain of the 28S rRNA, against a local
      UNITE or NCBI set (BLAST): sample swaps show.
- *Left out ([Decisions](#decisions), 2026-12-02):* **Comparative**, per pool
      (`--comparative`): OrthoFinder (orthogroups, species tree), synteny
      (GENESPACE, local), the ANI matrix of M1.
- [x] **A browser for the delivery: chromosomix.** Done: the store, checked
      by chromosomix's own `check_store` in the package's tests, where
      chromosomix's repository sits beside plexembler's (CI has no checkout
      of it and skips the check: its pinned version, T7); the
      species' workspaces, which name absolute URLs only, wait for
      `--browser_base`. `plexembler browser` writes,
      for each species, a workspace (`<species>.chromosomix.json`: its map with
      its genome, genes, repeats, telomeres, centromeres and coverage tracks
      placed, a colour scale, a first window), and, at the top of the results, a
      store (`chromosomix.store.json`, `layout: cards`, one card per species,
      grouped by pool) whose rows name every map, genome, track and workspace
      by a relative path. The results then open in chromosomix as they are: its
      web app, desktop app or single-file HTML with the results folder
      connected, or chromosomix.app with `?store=<url>` once the folder is on a
      bucket; the species' report embeds its view (`?embed=1`) where the results
      are served. Checked with chromosomix's own `scripts/make_store.py check`.
- [x] **The complete workflow** (a 0.x release, see [Versions](#versions-0x-for-good)):
      `test_full` green on the benchmark, every page written, the README's
      metro map (`docs/assets/metro_map.py`; `manifest.diagram` left out,
      2026-12-02), the benchmarks page (CONVENTIONS.md § 20). Done: the
      benchmarks page, `benchmarks/benchmarks.qmd`, each set's checks
      milestone by milestone and its run's time and memory
      (`benchmarks/timing.py`, from Nextflow's trace), which `benchmarks.yml`
      renders on each release, attaches to it and publishes at
      [/benchmarks/](https://js2264.github.io/plexembler/benchmarks/)
      (`docs.yml`), and keeps as an artifact on a run by hand; `test_full`,
      the benchmark's easy set from its data release (T2), green: every
      milestone's "Done when" passes on its files, in the run that
      published them ([46971151232](https://github.com/js2264/plexembler/actions/runs/46971151232)); the
      pages, the steps left out taken off them.

## Tracks

### T1 · The package's container

The local modules that run `plexembler <command>` need it in a container: an
image on GHCR per release (Decisions), a deviation from CONVENTIONS.md § 15,
which publishes images only for what pip cannot install. Its reason: the
pipeline's own steps need a container before the package is anywhere else.

- [x] `Dockerfile` and `.dockerignore` (the released wheel, on a pinned
      micromamba base; chromokit's template with `image: true`), and
      `release.yml`'s image job: `ghcr.io/js2264/plexembler:X.Y.Z` and
      `latest`, linux/amd64 and linux/arm64, `docker run … plexembler --version`
      before it is pushed.
- [x] PyPI's publishing, opt-in: `release.yml` publishes to PyPI only once the
      repository variable `PUBLISH_PYPI` is `true` (after PyPI's trusted
      publisher is set up), so that a release does not fail before.
- [x] `pipeline.yml` builds `ghcr.io/js2264/plexembler:<version>` from the
      checkout before nf-test, so that a pull request tests its own code.
- [x] The local modules that run `plexembler`: `container
      "ghcr.io/js2264/plexembler:${workflow.manifest.version}"`, and for conda
      an environment that installs the package at the release's tag (M1),
      which bump-my-version writes and `pipeline.yml`'s lint checks.

### T2 · Test data and the benchmark pool

- [x] `tests/data/`: two species of a few dozen kilobases and their pool, for
      the plumbing (`make_test_data.py`).
- [x] **`benchmark-data-v1`**, a release asset (CONVENTIONS.md § 13, § 20),
      and its generator beside it (`benchmarks/make_benchmark_data.py`): two or
      three chromosomes and the mitochondrion each of three yeasts with complete
      references, two of a genus (*S. cerevisiae*, *S. paradoxus*) and one far
      (*N. glabratus*); nanopore reads by Badread (R10 error model) with
      planted bleed-through; a pooled WGS by InSilicoSeq; a pooled Arima Hi-C
      simulated by the generator itself (ligation junctions in the reads,
      contacts decaying with distance, noise between species, PCR duplicates).
      `-profile benchmark`; `benchmarks/evaluate.py` checks a milestone's "Done
      when"; `.github/workflows/benchmarks.yml` fetches the release, or makes
      and publishes it, and runs both.
- [x] **`benchmark-data-v2`**: a 9 kb repeat planted every 200 kb and
      nanopore reads under 7 kb, so that the drafts break where the scaffolds
      must join them; errors the nanopore reads share, for the polishing;
      the references' annotations (M4) and RNA-seq at known levels (M5);
      misjoins laid out at evaluation (M3). What it found (js2264/plexembler#8
      holds the numbers): the polishing guard too strict for the held-out
      QV's floor (its tolerance now 0.1); YaHS's own resolutions joining
      nothing below a contig N50 of 100 kb, and a clear join left apart (its
      resolutions given, from 1 kb, and a second pass on its scaffolds);
      BRAKER3's training failing on a yeast's few introns (the clade's
      AUGUSTUS model, `--braker_train` to train). And what it could not
      measure: reads under 7 kb collapse the yeasts' own subtelomeric
      paralogs as well as the planted repeat, so chromosome ends went
      missing before any scaffolding.
- [x] **`benchmark-data-v3`**: three sets, from the easiest to the hardest,
      each planting more of the repeats yeast genomes hold, S288C's own (Ty1
      upstream of tRNA genes, Ty1 in tandem, Y' arrays inside the telomeres,
      an rDNA array), with R10 reads and Hi-C less able to resolve them
      (`benchmarks/README.md`); each reference gene characterized or not,
      milestone 4 counting the characterized ones; milestone 3 leaving out the
      tandem arrays no read crosses. `benchmarks.yml` runs the three, the easy
      set gating, the medium and hard ones reported.
- [x] **`benchmark-data-v4`**: the easy set's nanopore reads without
      Badread's artifacts (junk, random and chimeric reads, glitches), its
      recipe for good reads. Its junk reads, a short motif repeated over the
      whole read (up to 37 kb), stalled Flye for hours on `Scer`: two of them
      share millions of k-mer matches, which its overlapper chains in
      quadratic time. The
      medium and hard sets keep Badread's defaults, their reads v3's (the
      seed kept).
- [ ] **Long junk nanopore reads** (js2264/plexembler#8): a short motif
      repeated over tens of kb, which real runs have too, stalls Flye as
      above. Drop such reads before assembling (a read mostly one
      short-period repeat), then give the easy set Badread's junk reads back.
- [x] **What the medium set found** (js2264/plexembler#8), the next pull
      requests; the medium set gates the benchmarks once they pass it:
      - YaHS joins two chromosomes' ends through a subtelomeric Y' the
        assembly collapsed (Scer, in its first pass at 5 kb; Spar on the hard
        set): `plexembler junctions` flags the join (6 % of the pairs
        expected across it). Done: the joins it flags are cut before the
        genome is written (M3, "The unsupported joins cut").
      - A contig that repeats its neighbour's end: Scer's contig 1 (22 kb). In
        Flye's graph it is a repeat edge, joined to both ends of chrI's main
        edge and to the Y' edge chrVI's two ends share: contig 3 holds it at
        its end (its path the edge, chrI's main edge, the edge reversed), and
        contig 1 is the edge again, alone. It is a mixture of chrI's two ends:
        mostly its left 6.8 to 28 kb (97 % identity by QUAST), its first 8.6
        kb nearer its right 229 to 238 kb. The medium set's reads (N50 11 kb)
        do not resolve it; the easy set's (25 kb) do, chrI end to end. YaHS
        lays it after contig 3, rightly, and QUAST counts their 15 kb overlap
        as a misassembly. It also holds 73 % of Scer's errors against its
        reference: without it, the polished contigs have 11.42 errors per 100
        kb, not 42.39 (QV 39.4, not 33.7). The screen keeps it (its depth
        17.8, the species' 30), as it compares no species' contigs with each
        other. Drop such a contig before scaffolding, as purge_dups would (and
        lose the 6 kb of chrI's left end it alone holds), or trim the overlap
        at the join; chrI's ends themselves wait for reads that cross them.
        Done: the screen drops it (70 % of it in contig 3, its reads at 0.61
        of Scer's depth), a haploid species' duplicate.
      - The Hi-C polishing was never kept, its held-out pairs too thin for
        the guard's QV to see a gain; the guard now counts the k-mers a
        polishing changed (M2). Kept, it fixes 42 % of the errors the WGS
        pairs' polishing fixes against the references for Scer and 37 % for
        Spar (87 % for Cgla): 80 % is now its aim, reported, not a bar
        (Decisions, "Hi-C polishing").
      - The first split's epsilon, on the contigs before the screen, is 14 %
        low (0.0259 of 0.03); the second split's is within 10 % (M2).
      - A circular contig that Flye writes as two copies of itself (Cgla's
        mitochondrion, once, on the first set) is kept as it is. Done:
        `plexembler rename` cuts it to one copy (M1, js2264/plexembler#9).

      All done (2026-11-29). The medium set still fails milestone 3 (benchmark
      run 46209064412), and is not the gate yet: one of Scer's chromosomes is
      no longer 90 % in one sequence (3 of 3 before the screen dropped contig
      1, which alone held chrI's left 6 kb), and Spar's chrIII lacks its left
      28 kb.
- [ ] **What the hard set found** (benchmark run 46047521383, at
      js2264/plexembler#8's head; again in 0.5.0rc2's run, 46533342165, whose
      numbers these are, #8's in brackets), beyond the medium set's:
      - One of Spar's screened contigs is not its DNA (`Spar_contig_23`; two,
        `Spar_contig_16` and `Spar_contig_20`): bleed-through the screen kept
        (M2, "Done when"), a different contig from run to run.
      - Spar's WGS pairs of the first split are 99.71 % its own (99.48 %,
        under the 99.5 %); on the screened contigs, 100.00 %.
      - Scer's genome has 2 misassemblies that its assembly does not have,
        Spar's and Cgla's 1 each (4, 4 and 1), and `plexembler junctions`
        flags none of their 10 joins: misjoins it cannot see, or overlaps at
        true joins, which QUAST counts too, to be told apart.
      - Every planted misjoin is flagged, 2 of 2 in each species, and every
        true join (the chromosomes cut in two and laid back) scored
        supported, 3, 3 and 2 of them (one of Cgla's planted misjoins
        unflagged, one of Spar's true joins not supported). Cgla's planted
        inversion, which the coverage rule leaves no pair to count at the
        join (0 expected), fits reversed at 1.14, and is unsupported since
        js2264/plexembler#21.
      - The QV after polishing is under 40 for every species: 30.9, 36.6 and
        38.8 against the references, Scer's, Spar's and Cgla's (32.1, 38.5
        and 39.3).
      - Few chromosomes are whole: 1 of Scer's 3 is 90 % in one sequence, 2
        of Spar's 3, 1 of Cgla's 2; none of Scer's is end to end, 2 of
        Spar's and 1 of Cgla's are.
- [ ] **What the hard set found, with the cut** (a local run of
      js2264/plexembler#12), the next pull requests:
      - YaHS lays two of Scer's chrI contigs of 20 kb the wrong way round, and
        joins chrI's right-end contig to its left-end region (QUAST's three
        misassemblies on chrI). `plexembler junctions` supports the three
        joins: a contig shorter than its window is counted whole either way
        round. Each contig at least two windows long (40 kb) is now tried
        reversed (M3, "The unsupported joins cut"); these, of 20 kb, are not:
        try them on a window of half their length, against the join as laid
        on the same window.
      - QUAST counts a join across an unassembled planted array as a
        relocation: Scer's chrIII, joined in order across its rDNA array (93
        kb) and its Ty1 array (26 kb, the rest of it in an unplaced contig),
        Scer's two other misassemblies. The misassembly check could leave out
        relocations across the planted arrays, as the cover check leaves the
        arrays out (a change of its decided criterion, to settle first).
      - Spar: a misassembly inside one of Flye's contigs (a relocation of 100
        kb in its contig 12), which no join check sees.
      - Spar, on CI with each contig tried reversed (benchmark run
        46209064412): 3 joins in its genome where the two runs before had 4,
        2 of its chromosomes 90 % in one where they had 3, and 2
        misassemblies where they had 3 (0.5.0rc2's run: 3 joins, 2
        chromosomes in one, 1 misassembly). Whether the cut took one more of
        YaHS's joins, and for a contig that fits reversed, the scaffold-stage
        table says (`candidates/scaffold/junctions/`), which the benchmark's
        artifact does not keep: report YaHS's joins cut in M3's table. A
        contig laid the wrong way round, cut, splits its chromosome where
        reversing it would mend it: lay it reversed (the join's `flip`)
        instead of cutting.
- [x] **`test_full`**: the benchmark's easy set, read from its data release
      (`benchmark-data-v<GENERATOR_VERSION>`), whose files `benchmarks.yml`
      publishes there one by one with samplesheets naming them so
      (`benchmarks/flatten.py`; `tests/test_benchmarks.py` checks the
      version): `-profile test_full` runs it from anywhere, the easy set's
      checks its verdict. Decided on 2026-12-02, in place of an in-silico pool
      of public data of five to ten yeasts on Zenodo. Done: the profile, and
      the files published with their set (a set's run with `publish-data`, or
      a release's): version 5's, by the benchmark run of
      [46971151232](https://github.com/js2264/plexembler/actions/runs/46971151232), on which every
      milestone's "Done when" passes. `-profile test_full -preview` reads its
      samplesheets from the release, each file found there; each file,
      staged by Nextflow from the release, is the set's, as its checksums
      (`easy.sha256`) say.

### T3 · Nextflow's language

- [x] Strict syntax (the default since Nextflow 26.04), topic channels for the
      versions, nf-schema 3.
- [ ] **Workflow outputs** (`output {}` and `publish:`) in place of `publishDir`,
      once nf-core's template has them: their index becomes the delivery's
      manifest (`<outdir>/manifest.csv`).
- [ ] **Static types and records:** nf-core adds them to its template in Q4 2026
      and makes them mandatory in Q2 2027. Local modules take one meta map and
      give one back, so that their rewrite as records is mechanical;
      `nf-core pipelines sync` brings the template's changes, `uvx copier update`
      chromokit's.

### T4 · instaGRAAL and hicstuff, upstream

instaGRAAL, left out of M3 on 2026-12-02, takes with it the boxes that would
have brought it in; hicstuff's `cutsite` mode serves M2's polishing.

- *Left out ([Decisions](#decisions), 2026-12-02):* with instaGRAAL: an AGP
      beside `final_genome.fa` (then `plexembler agp` loses that job).
- *Left out ([Decisions](#decisions), 2026-12-02):* with instaGRAAL: a seed for
      the MCMC, for reproducible runs and tests.
- *Left out ([Decisions](#decisions), 2026-12-02):* with instaGRAAL: versioned
      image tags, a CPU-only image for `--mode cpu`, and a bioconda recipe (then
      Seqera Containers and BioContainers for free).
- *Left out ([Decisions](#decisions), 2026-12-02):* with instaGRAAL: nf-core
      modules for `instagraal-endtoend` and `hicstuff pipeline`.
- [ ] hicstuff: a `cutsite` mode that writes each piece once, unpaired, for
      polishing (M2), so that `plexembler digest` can go.

### T7 · chromosomix and metacooler

The project's own tools for maps (CONVENTIONS.md § 22), which plexembler uses
from M2 on.

- [x] **metacooler** in a container: its bioconda recipe (metacooler's item 1.1),
      or the Seqera Containers image of its PyPI release until then. Done:
      Seqera Containers' image of metacooler 0.5.1 from PyPI on Python 3.13,
      for which its compiled dependencies have wheels: without Python pinned,
      the image failed to build, pip compiling h5py for Python 3.15; with
      those dependencies from conda-forge and bioconda, its build ran out of
      time three times. The same environment for conda's profiles.
- [x] **chromosomix's command line** in a container: its npm package needs Node
      22.12 or newer, which neither bioconda nor Seqera Containers' pip path
      gives. Done: chromosomix's release publishes its image
      (`ghcr.io/js2264/chromosomix:<version>`, for linux/amd64 and arm64, from
      0.21.0), which `CHROMOSOMIX_MAPREPORT` runs in, pinned to a version.
      Without a conda package, conda's profiles leave chromosomix's steps out;
      a bioconda recipe would bring them back there, and is what nf-core's
      modules need (T6).
- *Left out ([Decisions](#decisions), 2026-12-02):* **The workspace and store
      formats** pinned to a chromosomix version, and checked in plexembler's
      tests with that version's `make_store.py check`.

### T5 · GitHub and the infrastructure

- [x] `main` as the default branch (the repository was empty: the first branch
      pushed may have become the default): it is, the docs deploying from it,
      which they do from the default branch alone.
- [ ] The default branch's ruleset (CONVENTIONS.md § 16): pull requests,
      squash-merging, and the required checks: CI's `lint` and stable `test`
      legs, the docs build, the pipeline's lint and nf-test. The release
      commit, which bump-my-version pushes to `main` (docs/contributing.md),
      needs a bypass.
- [x] Pages from GitHub Actions: the docs deploy from `main`.
- [ ] A `CODECOV_TOKEN` secret (koszullab's organisation secret does not reach
      js2264's repositories): without it, each upload from `main` fails
      ("Token required because branch is protected"), which `ci.yml` lets
      pass (`fail_ci_if_error: false`); Zenodo's integration; CodeQL and the
      dependency review (CONVENTIONS.md § 19).

### T6 · nf-core

- [x] **nf-core's modules before local code** (2026-11-27): the package and
      the local modules, surveyed against nf-core/modules. pypolca
      (`pypolca/run`), the closest genomes' lineages (`sourmash/taxannotate`)
      and BUSCO's lineages, downloaded once (`busco/download`), now come from
      nf-core's modules. What stays is plexembler's own logic (the split, the
      screen, the selections, the joins' scores, the names), or has no module
      in nf-core (LRGE, AUGUSTUS, `dorado polish`, the k-mers a polishing
      changed); the closest genome's download stays in `plexembler closest`,
      nf-core's `ncbigenomedownload` resolving an accession through NCBI's
      summaries of whole sections.
- [ ] Each local module that is useful beyond plexembler, contributed to
      nf-core/modules once stable (hicstuff, metacooler, chromosomix,
      `dorado polish`, OMArk, Helixer, LRGE, AUGUSTUS).
- [ ] plexembler itself stays here, nf-core-compatible: nf-core releases a
      pipeline from 1.0.0, which plexembler does not plan
      ([Versions](#versions-0x-for-good)), and nf-core's layout would replace some
      of the conventions' choices (`CHANGELOG.md`, the docs' site).

### T8 · plexembler run, and uv

The pipeline, run by a machine that has uv, and micromamba or a container
engine, nothing else: the package runs the pipeline of its own version, and
brings Nextflow's launcher with it, and Java with its `java` extra.

- [x] **`plexembler run`**: `nextflow run js2264/plexembler -r v<version>`,
      every other argument going to Nextflow as it is
      ([command line](cli.md#run)).
- [x] **PyPI's `nextflow`**, Nextflow's launcher, a dependency of the package:
      `uvx plexembler run …` ([installation](installation.md#with-uv)), with
      Java. `pipeline.yml`'s `uv` job runs it, from the checkout, on the test
      profile in preview, with Java 17 and 25.
- [x] **Java from PyPI**, the `java` extra (jdk4py), which `plexembler run`
      gives Nextflow: with micromamba for the steps' environments, a machine
      needs uv and micromamba alone (`pipeline.yml`'s `conda` job).
- [x] **PyPI's publishing turned on** (T1): PyPI's trusted publisher for
      `release.yml`, then the repository variable `PUBLISH_PYPI`. `uvx
      plexembler` runs from the first release published. Done: 0.5.0rc1,
      0.5.0rc2 and 0.5.0 were published by trusted publishing.
- [ ] **bioconda's recipe**, optional (docs/contributing.md, CONVENTIONS.md
      § 0), from PyPI's sdist: `conda install plexembler`, its BioContainers
      image, and `pixi exec` or `pixi global install` of the package; then
      chromokit's `bioconda` answer, for its badge and install line.

## Questions that change defaults

All answered ([Decisions](#decisions)):

1. ~~**The nanopore chemistry and basecalling**~~: mixed or unknown, a
   `chemistry` column.
2. ~~**The strains**~~: haploid or homozygous.
3. ~~**The Hi-C protocol of each pool**~~: Arima.
4. ~~**Where it runs**~~: all four of workstation and cluster, with and without
   GPUs.
5. ~~**How close the species of a pool are**~~: of the same genus at most, some
   pairs at 85 to 95 % ANI.
6. ~~**The RNA-seq design**~~: counts and TPM; no differential expression.

## Risks

| Risk | What it would do | What the plan does about it |
|---|---|---|
| Two species of a pool too close | Their short reads cannot be told apart in conserved regions; polishing could mix them | The ANI warning (M1); ambiguous reads go to neither species (M2); the QV guard keeps a polishing only when it helps |
| A species scarce in a pooled library | Too few Hi-C pairs or RNA reads for it | Each species' share and depth reported (M2); its steps run with a warning below thresholds |
| Bleed-through between nanopore runs | Contigs of one species in another's assembly | The three-signal screen (M2) |
| The Rabl configuration | Scaffolders join chromosomes at their centromeres | Each join scored against the species' P(s), and the unsupported ones cut (M3); and the same signal annotates the centromeres (M6) |
| Large databases (InterProScan) | Steps that cannot run on a workstation | Optional, behind their `--*_db` parameter; skipped with a note in the report |
| No network on a cluster's nodes | BUSCO's lineages, Medaka's R9 model and the closest known genome's sequence cannot be downloaded | `--busco_db`, or BUSCO's download, once, on the login node; the sourmash database downloaded at the start, on the login node too, or local (`--sourmash_db`), and the closest genome's download warns and stops, never fails the run, and can run on the login node too; R9 reads polished where there is network ([usage](usage.md#the-network)) |
| nf-core's template and language move | Rewrites of the template's files | `nf-core pipelines sync`; local modules ready for records (T3) |
