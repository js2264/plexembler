# Runs on real data

The benchmark simulates its reads, so that every answer is known
([`benchmarks/README.md`](https://github.com/js2264/plexembler/blob/main/benchmarks/README.md)).
A run on real data takes public reads of species with finished references,
pools them as one pool's libraries would hold them, and measures what the
pipeline made against each species' reference. This page keeps those runs,
newest first: the commit each ran, its data, how it went, what it measured,
and what it found in the pipeline, with what came of it. Each run's scripts
are in the repository, to run it again at another commit.

## 30 Nov 2026: the same pool, resumed at `9bc7aa0`

The pool of 28 Nov run again, with `-resume`, at `9bc7aa0`: main after #12
to #16, and each species' closest known genome on by default, its database
downloaded at the start ([#18](https://github.com/js2264/plexembler/pull/18)).
The run of 28 Nov's settings, results in their own folder. Everything up to
the candidates' assemblies came from the cache, so the contigs are 28 Nov's,
*S. cerevisiae*'s chimera included; every step after them ran again. Each
species found its reference as its closest genome, and *S. cerevisiae*'s
short-read polishing now helps it.

### How the run went

It ran in 2 h 09 min on the same 4 CPUs: 153 tasks run, 33 cached, none
failed. Its first start stopped within a minute, at `SOURMASH_DOWNLOAD`:
aria2 reads a proxy from `https_proxy`, not from the `HTTPS_PROXY` this
machine sets, so it was given its proxy and that proxy's CA in the run's
config. The task folders the rerun replaced were deleted as it went, each
once its replacement had completed: the disk never had less than 7.6 GB free.

### The closest known genome

| | *S. pombe* | *S. cerevisiae* |
|---|---|---|
| Closest genome (sourmash's NCBI fungi, k=51) | GCF_000002945.2, ASM294v3 | GCF_000146045.2, R64 (S288C) |
| ANI | 99.99 % | 100.00 % |
| The species' k-mers in it, its k-mers in the species | 99.00 %, 99.66 % | 99.82 %, 99.37 % |
| Lineage, sequence | *Schizosaccharomyces pombe*; downloaded from NCBI | *Saccharomyces cerevisiae* S288C; downloaded from NCBI |

Each dotplot shows what the comparison below measures: *S. pombe*'s chr01 is
chrI and chrII end to end, and its mitochondrion is missing; *S. cerevisiae*'s
chromosomes are each a sequence of their own but chrIX and chrI, and chrXI
with chrVIII (the assembly's chimera).

### Against the run of 28 Nov

| | *S. pombe*, 28 Nov | 30 Nov | *S. cerevisiae*, 28 Nov | 30 Nov |
|---|---|---|---|---|
| Sequences | 3 | 3 | 18 | 20 |
| Misassemblies (pieces over 10 kb) | 13 | 13 | 8 | 6 |
| Mismatches + indels per 100 kb | 5.6 + 5.8 = 11.4 | 4.8 + 5.7 = 10.5 | 11.8 + 4.4 = 16.2 | 8.6 + 4.1 = 12.7 |
| The same, Flye and Medaka → the short reads' polishing | 38.4 → 11.4 | 38.4 → 10.5 | 14.9 → 16.0 | 14.9 → 12.7 |
| Nuclear chromosomes in one sequence, end to end | 3 of 3 | 3 of 3 | 14 of 16 | 14 of 16 |
| BUSCO, genome and proteins | 51.3 %, 58.7 % | 51.3 %, 58.6 % | 99.6 %, 98.7 % | 99.7 %, 99.0 % |
| Merqury's QV (nuclear) | 46.1 | 45.9 | 34.2 (36.6) | 34.2 (36.6) |
| The reference's nuclear CDS found | 4,735 (92.4 %) | 4,733 (92.4 %) | 5,287 (88.1 %) | 5,296 (88.2 %) |

The WGS and Hi-C splits are the same, pair for pair; STAR aligned a few
hundred more RNA-seq pairs to the new genomes. What changed:

- **Polypolish `--careful` on WGS pairs**
  ([#14](https://github.com/js2264/plexembler/pull/14)), on real data:
  *S. cerevisiae*'s short-read polishing no longer adds substitutions to its
  near-identical genes. Its mismatches stay at Medaka's 8.6 per 100 kb and its
  indels go from 6.3 to 4.1, where on 28 Nov the polishing made it worse.
- **Fewer of YaHS's joins:** *S. cerevisiae*'s chrXIII–chrXV and
  chrI–chrVIII joins are gone. Two joins are left: chrIX to chrI end to end,
  and chrVIII's two pieces, their 4 kb overlap held twice. Both are still
  `thin`, no pair across them, and kept. The contigs YaHS scaffolded differ
  (Polypolish), and so does the junctions' check (#12 as merged, which adds
  each join's orientation): this run does not tell which made the difference.
- **Unchanged:** *S. pombe*'s chrI and chrII end to end, its mitochondrion
  not assembled, and `n_chromosomes` naming fragments (*S. pombe*'s chr03,
  56 kb; *S. cerevisiae*'s chr16, 27 kb): open, as on 28 Nov.

## 28 Nov 2026: *S. pombe* and *S. cerevisiae*

Two yeasts with finished references, *S. pombe* (ASM294v3) and
*S. cerevisiae* S288C (R64), each with its own nanopore run, their Hi-C, WGS
and RNA-seq pairs pooled; plexembler at the head of
[#12](https://github.com/js2264/plexembler/pull/12), `0e370dc`. The run
finished after three stops, with two genomes close to their references: each
of *S. pombe*'s 3 chromosomes and 14 of *S. cerevisiae*'s 16 in one sequence,
end to end; 11 and 16 errors per 100 kb; 92 and 88 % of the reference's genes
found. The split gave each species 99.95 % or more of its own pairs. It found
eight things to fix in the pipeline: three are fixed, two documented, three
open.

### The pool

| Species | Library | ENA run (study) | Strain, as ENA gives it | Sequencer | Taken |
|---|---|---|---|---|---|
| *S. pombe* | Nanopore, R9.4.1 | SRR37366436 (PRJNA1428304) | SZY44 | MinION | 108,124 reads, 1.45 Gb (115×) |
| *S. cerevisiae* | Nanopore, R10.4.1 | SRR37344447 (PRJNA1426933) | S288C, prototrophic haploid | PromethION | 151,927 reads, 1.39 Gb (115×) |
| *S. pombe* | Hi-C | SRR12692583 (PRJNA336337) | 972, from the sample's name | HiSeq 4000, 2 × 151 | 2M pairs |
| *S. cerevisiae* | Hi-C | SRR5077811 (PRJNA356300) | S288C | HiSeq 2000, 2 × 102 | 2M pairs |
| *S. pombe* | WGS | SRR13602373 (PRJNA416790) | 972 | MiSeq, 2 × 151 | 1.67M pairs (40×) |
| *S. cerevisiae* | WGS | SRR37344480 (PRJNA1426933) | S288C, prototrophic haploid | NovaSeq 6000, 2 × 151 | 1.6M pairs (40×) |
| *S. pombe* | RNA-seq, WT 1 and 2 | SRR35259339, SRR35259338 (PRJNA1315931) | 972 h⁻ | NovaSeq X, 2 × 151 | 2M pairs each |
| *S. cerevisiae* | RNA-seq, WT 1 and 2 | SRR20139750, SRR20139749 (PRJNA858273) | S288C | HiSeq 2500, 2 × 150 | 2M pairs each |

Each library takes the first reads of each run: the downloads are the first
bytes of ENA's FASTQ files, cut to whole records. The pipeline kept 50× of
each species' nanopore reads (`--ont_max_depth 50`). The pooled libraries are
four: Hi-C (DpnII, as `libraries.csv` gives it), WGS, and two RNA-seq
replicates of one condition. The run began with 3M Hi-C pairs, 60× of WGS
and 3M RNA-seq pairs a species and library, and was cut to these to fit its
disk (below).

### The code and its settings

- plexembler at `0e370dc`, Nextflow 26.10.7, `-profile singularity` on
  Apptainer 1.5.4, each task within 4 CPUs and 12 GB (`resourceLimits`), on a
  disk with 60 GB free at the start.
- Not in that code: each species' closest known genome and its dotplot
  against it, merged to main
  ([#11](https://github.com/js2264/plexembler/pull/11)) after #12's branch
  last took main. The run has no closest genome and no dotplot; of the
  genomes' identities, it has the pool's own, between its species
  (`pools/yeasts/ani/`).
- plexembler's own steps in an image built from the checkout's `Dockerfile`:
  no image of version 0.0.0 is on GHCR.
- Each yeast its own AUGUSTUS model in the one run,
  `schizosaccharomyces_pombe` and `saccharomyces_cerevisiae_S288C`, BRAKER3
  otherwise as the pipeline runs it (the evidence as hints, no training); Flye
  and Medaka in scratch folders; Medaka's R9.4.1 model, `r941_min_sup_g507`,
  given as a file, taken from ONT's image (`ontresearch/medaka`).
- `--ont_max_depth 50`, `--publish_dir_mode link`, BUSCO's lineages
  downloaded beforehand (`--busco_db`), and `--save_split_reads`, which,
  given in the `-c` config, was not seen: `compare.py` read the split reads in
  the work folder instead.

The scripts that run it again are in
[`benchmarks/real_pool/`](https://github.com/js2264/plexembler/tree/main/benchmarks/real_pool)
([Running it again](#running-it-again)).

### How the run went

| Time (UTC) | |
|---|---|
| 09:14 | Started. |
| 09:27 | Stopped at `ONT_READS`: Nextflow 26.10 passed `--ont_max_depth 50` as the text `'50'`, which `max_depth > 0` cannot compare (*Cannot compare java.lang.String with value '50' and java.lang.Integer with value '0'*). Set in the config instead; resumed. |
| 10:53 | Stopped at Medaka, on *S. pombe*: its image holds R10.4.1 models only, and the R9.4.1 one it then downloads from GitHub was out of the machine's reach. Given as a file; resumed. |
| 11:57 | Stopped after the pool's first split: the work folder held 13 GB of the 40 GB then free, and the steps to come would have taken about 31 GB of the 28 GB left. The pooled libraries cut to 2M Hi-C pairs, 40× of WGS and 2M RNA-seq pairs a species, each run's first pairs; the nanopore reads kept, so that the assemblies stayed cached. |
| 12:00 | Resumed. The folder of an aborted Chopper task (*S. cerevisiae*), deleted to free space, made the resume run it again, and every step after it: *S. cerevisiae* was assembled again, and Flye's second assembly joins chrXI to a piece of chrVIII, which its first did not. |
| 15:37 | Finished: 159 tasks run, 13 cached, none failed, in 3 h 37 min. The disk never had less than 18 GB free. |

### The genomes against their references

QUAST 5.3.0's misassemblies, between pieces of over 10 kb each, and its
mismatches and indels per 100 kb of the reference, for each genome, for the
contigs it was scaffolded from (polished with the short reads), and for Flye's
contigs, polished by Medaka alone; for *S. cerevisiae*, Flye's first assembly
too:

| Assembly | Sequences | Misassemblies | Mismatches + indels per 100 kb | Genome fraction | NGA50 |
|---|---|---|---|---|---|
| *S. pombe*, genome | 3 | 13 | 5.6 + 5.8 = 11.4 (QV 39.4) | 99.68 % | 2.94 Mb |
| its contigs | 3 | 12 | 5.6 + 5.8 = 11.4 (QV 39.4) | 99.68 % | 2.94 Mb |
| Flye and Medaka | 5 | 12 | 5.9 + 32.5 = 38.4 (QV 34.2) | 99.68 % | 2.94 Mb |
| *S. cerevisiae*, genome | 18 | 8 | 11.8 + 4.4 = 16.2 (QV 37.9) | 99.28 % | 813 kb |
| its contigs | 22 | 4 | 11.8 + 4.2 = 16.0 (QV 38.0) | 99.28 % | 813 kb |
| Flye and Medaka | 22 | 4 | 8.6 + 6.3 = 14.9 (QV 38.3) | 99.28 % | 813 kb |
| Flye's first assembly, and Medaka | 21 | 3 | 6.4 + 6.0 = 12.4 (QV 39.1) | 99.72 % | 813 kb |

| Genome | *S. pombe* | *S. cerevisiae* |
|---|---|---|
| Sequences | 3, 12.80 Mb | 18, 12.21 Mb: chr01 to chr16, chrM, 1 unplaced |
| Nuclear chromosomes in one sequence, end to end | 3 of 3 | 14 of 16: chrVIII 87.6 %, chrXII 57.6 % (cut at its rDNA) |
| Mitochondrion | not assembled | end to end |
| BUSCO, genome (the reference's) | 51.3 % (51.5 %), `ascomycota_odb12` | 99.6 % (99.9 %), `saccharomycetes_odb12` |
| BUSCO, proteins | 58.7 % | 98.7 % |
| Merqury's QV, the WGS k-mers (nuclear) | 46.1 (46.1) | 34.2 (36.6) |
| Genes predicted, BRAKER3 | 4,894 | 5,371 |
| The reference's nuclear CDS found | 4,735 of 5,125 (92.4 %) | 5,287 of 6,002 (88.1 %) |
| Repeats soft-masked | 4.5 %, 17 families | 6.9 %, 23 families |

A reference CDS is found when a predicted one covers 80 % of it at 95 %
identity; pseudogenes and the mitochondrion's CDS are left out. *S. pombe*'s
BUSCO is its lineage's: the reference itself scores 51.5 %. *S. cerevisiae*'s
mitochondrion scores a QV of 15 with the WGS k-mers, its AT-rich DNA poorly
covered by Illumina's reads, hence the nuclear QV beside the whole one.

#### Where the misassemblies are

`compare.py` places each side of a misassembly on the reference: in a
centromere (or 20 kb around it), at a chromosome's end (within 100 kb for
*S. pombe*, 30 kb for *S. cerevisiae*), or inside. Read against the contigs'
and Flye's own:

| | *S. pombe* | *S. cerevisiae* | |
|---|---|---|---|
| In repeat arrays | 12 | 0 | 7 in the centromeres of chrII and chrIII, 5 within 100 kb of a chromosome's end (chrIII's rDNA arrays, chrI's and chrII's subtelomeres), all in Flye's contigs already: QUAST cannot tell an error there from a difference between the strain's arrays and the reference's. |
| The strain's own, likely | 0 | 3 | Ty1 elements next to tRNA genes on chrIII (near 150 and 169 kb), which QUAST reads as pieces of chrX's Ty1: in both of Flye's assemblies. |
| The assembly's | 0 | 1 | Flye's second assembly joins chrXI's end to 166 kb of chrVIII (50.6 to 216.3 kb); its first kept them apart. |
| The scaffolding's | 1 | 4 | YaHS's joins of whole chromosomes end to end: *S. pombe*'s chrI to chrII; *S. cerevisiae*'s chrXIII to chrXV, and chrIX to chrI to chrVIII; and chrVIII's two pieces, joined in order, their 4 kb overlap held twice. |

#### What the short reads did

Polishing with the short reads fixed about 3,400 of *S. pombe*'s indels (38.4
errors per 100 kb to 11.4), but added substitutions to *S. cerevisiae*'s
genome (14.9 to 16.0): Polypolish 396, pypolca 9, 94 % of them in tight
clusters in families of near-identical subtelomeric genes (IMA3 and IMA4,
VTH1 and VTH2, ERR1 and ERR2 with PAU21 and PAU22), where the pairs of one
copy align to the other. The held-out pairs' k-mers cannot see it: the k-mers
it introduces are real, the other copy's. Run again with `--careful`,
Polypolish added 6 substitutions to *S. cerevisiae*'s genome and 18 to
*S. pombe*'s, not 396 and 98, and fixed as many indels.

#### The split, read by read

Every pooled read keeps ENA's name, which begins with its run's accession, so
each species' share of its own pairs is known exactly:

| Library | Pairs given a species (*S. cerevisiae* / *S. pombe*) | Assigned to it, held-out pairs included | Its own |
|---|---|---|---|
| WGS | 1.6M / 1.67M | 83.7 % / 78.6 % | 99.957 % / 99.969 % |
| Hi-C | 2M / 2M | 81.6 % / 78.7 % | 100 % / 100 % |
| RNA-seq, WT 1 | 2M / 2M | 90.4 % / 86.7 % | 99.999 % / 100 % |
| RNA-seq, WT 2 | 2M / 2M | 86.8 % / 86.0 % | 99.998 % / 100 % |

WGS and Hi-C are the split on the screened contigs, which matched the split on
the contigs to three pairs; RNA-seq, the pairs STAR aligned to each species. A
pair not assigned fails the split's filters (mapping quality 20, 98 %
identity), and Hi-C loses its PCR duplicates too (137k of *S. pombe*'s pairs,
11k of *S. cerevisiae*'s). *S. cerevisiae*'s Hi-C library does little for
scaffolding: 9 % of its pairs on one scaffold span more than 1 kb, against
85 % of *S. pombe*'s.

### What it needed

Each task within 4 CPUs and 12 GB; the
[guide on compute](guides/compute.md#what-a-yeast-pool-needs) gives what a
yeast pool needs from these measures.

| Step | Longest task | CPUs used, of 4 | Peak memory |
|---|---|---|---|
| Flye | 49 min | 3.4 | 9.9 GB |
| RepeatModeler | 20 min | 2.8 | 0.5 GB |
| BUSCO, genome | 19 min | 3.8 | 2.0 GB |
| BRAKER3 | 9 min | 2.9 | 1.2 GB |
| Medaka | 7 min | 2.3 | 8.0 GB |
| bwa-mem2 | 4.5 min | 3.8 | 0.8 GB |
| meryl count | 3.3 min | 1.7 | 2.6 GB |
| `plexembler split` | 2.8 min | 1.0 | 0.4 GB |

The tasks took 6.2 hours in all, every attempt counted. The work folder held
25 GB at most, beside 12 GB of container images and 1.6 GB of BUSCO's two
lineages; the results, 0.65 GB.

### What it found, and what came of it

| Found | What came of it |
|---|---|
| **Numbers on the command line reached the workflow as text**: `--ont_max_depth 50` stopped `ONT_READS`, and `--save_split_reads false` would have read as true. | Fixed: every number and boolean parameter typed ([#14](https://github.com/js2264/plexembler/pull/14)). |
| **Polypolish rewrote near-identical genes** with the WGS pairs ([above](#what-the-short-reads-did)). | Fixed: `--careful` on WGS pairs too ([#14](https://github.com/js2264/plexembler/pull/14)). |
| **Requests sized for far larger genomes**, Polypolish's 200 GB among them: on a cluster, a request holds a job in the queue whether used or not. | Fixed: requests sized for yeast pools, from this run's measures ([#14](https://github.com/js2264/plexembler/pull/14)). |
| **A `-c` config's `--save_split_reads` is not seen**: the pipeline's config reads it as it loads, before a `-c` file, as it reads `--publish_dir_mode` and `--save_ont_reads`. | Documented: [Usage](usage.md#parameters) says where parameters go ([#14](https://github.com/js2264/plexembler/pull/14)). |
| **Medaka's image holds no R9.4.1 model**, and downloads it from GitHub, out of reach of compute nodes without the internet. | Documented in the [guide on compute](guides/compute.md#what-a-yeast-pool-needs) ([#14](https://github.com/js2264/plexembler/pull/14)). Open: the model fetched by a step of its own. |
| **YaHS joins whole chromosomes end to end, and the junction cut keeps each join**: no Hi-C pair crosses any of the five, yet each is `thin`, not unsupported. Next to a chromosome's end (subtelomeres shared between chromosomes, Y′ elements), the coverage rule trusts few or no 1 kb bins, so 0 to 2 pairs are expected. Yeast chromosomes touch at their centromeres and at their telomeres (the Rabl configuration), which draws YaHS to these joins. | Open: a join judged on bins further from it when those next to it are not trusted; no pair over a long span taken as no support; or a species left unscaffolded when its contigs already match its `n_chromosomes`. |
| ***S. pombe*'s mitochondrion is not assembled**: after Filtlong, its reads are 179.7 Mb, about 9,000× of its 19.4 kb and 29 % of the bases kept, and Flye's filter of repeated k-mers (over 3,127 copies) drops every one of its k-mers. They also take a third of the 50× budget, leaving the nuclear genome about 35×. *S. cerevisiae*'s, at 437×, was assembled and recognized. | Open: an organelle's reads capped before Flye, or the organelles assembled apart. |
| **`n_chromosomes` names fragments as chromosomes** once YaHS has merged chromosomes: the longest 3 or 16 sequences then include *S. pombe*'s chr03, 55 kb of chrIII's rDNA end, and *S. cerevisiae*'s chr14 to chr16, of 27, 2.4 and 2.3 kb. | Open. |

### Caveats

- *S. cerevisiae*'s genome is from Flye's second assembly, made when the
  resume ran the assembly again ([How the run went](#how-the-run-went)): its
  first, from the same reads, had 3 misassemblies, not 4, and 12.4 errors per
  100 kb before the short reads, not 14.9.
- The short-read libraries are shallower than first planned: 2M Hi-C pairs,
  40× of WGS, 2M RNA-seq pairs a species and library.
- *S. pombe*'s nanopore reads come from a strain ENA calls SZY44, its other
  libraries from 972; which basecaller's model called them is not given, and
  Medaka's `r941_min_sup_g507` was assumed.
- Errors against a reference count a strain's own differences from it as
  errors; Merqury's QV, from the run's own WGS k-mers, does not. QUAST cannot
  tell an error in a repeat array (centromeres, rDNA, subtelomeres) from a
  difference between the strain's arrays and the reference's.

### Running it again

In an empty folder, with `<checkout>` a clone of plexembler:

```bash
bash <checkout>/benchmarks/real_pool/download.sh
nextflow run <checkout> -profile docker \
    -c <checkout>/benchmarks/real_pool/real_pool.config \
    -params-file <checkout>/benchmarks/real_pool/params.yaml
python3 -I <checkout>/benchmarks/real_pool/compare.py --data . --run . --out compare
```

- `download.sh` needs curl, aria2c and Python: about 10 GB, the first bytes of
  each run's files and the two references, then `prepare.py` writes `pool/`
  (5 GB): the pooled libraries, each species' nanopore reads, the
  samplesheets, and `provenance.tsv`, what it took from where. `raw/` can go
  once `pool/` is written.
- The run needs about 40 GB more: the work folder, the images and BUSCO's
  lineages. `real_pool.config` holds each task within 4 CPUs and 12 GB, as
  this run was, and gives each yeast its AUGUSTUS model; its commented blocks
  give Medaka's R9.4.1 model as a file, where tasks cannot reach GitHub, and
  plexembler's image, until a release publishes it. `params.yaml` holds the
  run's parameters.
- `compare.py` needs QUAST 5.3.0 (with its minimap2), BUSCO 6.1.0 and
  samtools, each given as a command (`--quast "apptainer exec quast.sif
  quast.py"`), and `--busco-db` where BUSCO cannot download its lineages. It
  writes `compare/summary.json`, and `compare/summary.md`, this section's
  tables; it reuses QUAST's and BUSCO's reports when run again, and
  `--assembly Scer:<label>=<fasta>` measures another assembly beside the
  run's.

#### On GitHub Actions

`real-pool.yml` runs it all, by hand, at any branch or tag (Actions, *Real
pool*, *Run workflow*): the download, plexembler's image built from the
checkout, the run with `real_pool.config` and `params.yaml`, and `compare.py`,
whose tables land in the run's summary. Before them, whatever the pipeline's
outcome, `scaffolding.py` writes each genome's scaffolding into the log and the
summary: the candidates and the one kept, YaHS's joins with their verdicts
and the cuts made, and the genome's chromosomes with their telomeres. Its
artifacts hold the pipeline's trace, reports and MultiQC, and those tables,
then `summary.md` and `summary.json`.

- **On GitHub's runner** (4 CPUs, 16 GB, 109 GB of disk once its other
  toolchains are removed), a job stops at 6 hours: the pipeline gets 4 h 35
  min of them, the comparison 50 min. The summary says how long the pipeline
  took, or how far it got when it was stopped; its trace is an artifact
  whatever happens after it. The pipeline does not finish in that time: on 2
  Dec, its genomes were finished 3 h 36 min in, and it stopped in the
  annotation, so the run gives each genome's scaffolding but not the
  comparison.
- **On a self-hosted runner**, labelled `real-pool`, the job has 3 days, and
  the `data` input names a folder that keeps the reads, the references and
  BUSCO's lineages between runs: an empty folder, which the workflow fills,
  and refuses to touch when it holds anything else. The machine needs Linux on
  x86-64, Docker for the runner's user, about 30 GB free for the run's folder
  (where the runner lives), 12 GB for the images, 17 GB for the reads while
  they download (7 GB kept), and the network the run reaches: ENA, NCBI,
  GitHub, BUSCO's server, sourmash's (`farm.cse.ucdavis.edu`), the container
  registries.

A self-hosted runner of a public repository runs whatever job a workflow sends
it, a fork's pull request's included. Register it for one run, which it takes
and then leaves (GitHub's page *Adding self-hosted runners*; Settings,
Actions, Runners, *New self-hosted runner* gives its download and a token):

```bash
./config.sh --url https://github.com/js2264/plexembler --token <token> \
    --labels real-pool --ephemeral --unattended
./run.sh    # takes one job, then unregisters
```

then run the workflow with `runner` set to `self-hosted`. Keep the repository
asking for approval before it runs the workflows of an outside contributor's
pull request (Settings, Actions, General), so that none reaches the runner
before a maintainer has read it.
