# Fungal pools for plexembler

Public reads of **447 fungal species in 99 pools**, ready to run through
plexembler: every species with nanopore reads and Hi-C and/or WGS pairs of one
BioSample in ENA (group A), and every species with no assembly in NCBI and such
reads of any strain (group B), as found on 30 November 2026. Each pool holds
species of different genera and similar genome sizes, whose Hi-C, WGS and
RNA-seq runs are pooled as one pool's libraries would hold them, as in the yeast
pool of `docs/real-runs.md`.

| File | What it holds |
|---|---|
| [`CATALOG.md`](CATALOG.md) | The list, pool by pool: each species' isolate, runs, chemistry, Hi-C enzymes, genome to compare with, and the papers behind its data, with the references |
| `catalog.tsv` | The same, a species a row (459 rows: the 447 pooled and 12 left out) |
| `runs.tsv` | The download manifest, a run a row: URLs, sizes, md5s, how many bytes to fetch and how many reads or pairs to keep |
| `pools.tsv` | The pools: libraries, species, genome sizes, chemistries, gigabytes to download |
| `references.tsv` | Every paper found (782), with DOI, PMID and PMCID: the 341 the catalog cites as its data's, and those that only cite or reuse the data |
| `no_genome.tsv`, `no_genome_tree.png` | The 56 species without a genome in NCBI, and where they sit on the tree, with their data |
| `excluded.tsv` | The species left out and the runs set aside, and why |
| `paper_search.tsv` | The web search for the 139 studies the archives linked to no paper: each study's finding (verified, likely, related, none), its DOI and the evidence |
| `pools/<pool>/` | Each pool's `species.csv`, `libraries.csv`, `params.yaml` and `pool.config` |
| `scripts/` | `fetch.py`, `prepare.py` and `run_pool.sh`: a pool, from ENA to plexembler's results, on one machine |
| `hpc/` | The same on a SLURM cluster with Apptainer or Singularity: settings (`hpc.env`), resources (`setup.sh`), configs, and the scripts that run the pools (`submit.sh`, `run_login.sh`) |
| `curation/` | The scripts that made the list, and `make_list.sh`, which makes it again |

Commands below run from the repository's root; the paths in a pool's files are
its own folder's.

## Running a pool

```bash
# fetch, prepare, run: <data>/<pool>/ holds the reads, the samplesheets and the results
PROFILE=apptainer ORTHODB_FUNGI=/path/to/Fungi.fa.gz \
    bash benchmarks/fungi/scripts/run_pool.sh hw-01 /path/to/data -resume -c site.config
```

or step by step:

```bash
python3 -I benchmarks/fungi/scripts/fetch.py hw-01 /path/to/data      # ENA's FASTQ prefixes into hw-01/raw/
python3 -I benchmarks/fungi/scripts/prepare.py hw-01 /path/to/data    # whole records, pooled; samplesheets beside them
cd /path/to/data/hw-01
nextflow run js2264/plexembler -profile docker \
    -c <checkout>/benchmarks/fungi/pools/hw-01/pool.config -params-file params.yaml \
    --orthodb_proteins /path/to/Fungi.fa.gz
```

- **What you need:** curl and Python 3.9 or newer (the two scripts use the
  standard library only) to download and prepare; plexembler's own needs to run
  (Nextflow 26.04 or newer, a container engine or conda).
- **Disk:** `pools.tsv`'s `download_gb` for `raw/` (14 GB for the median pool, 50
  GB for the largest of the main tier), about as much again for the prepared
  reads, and the work folder: 25 GB held the yeast pool of `docs/real-runs.md`
  (two species of 12 Mb); expect more for five species, and for filamentous
  fungi of 40 to 60 Mb. `raw/` can go once `prepare.py` has run and
  `provenance.tsv` reads right.
- **Network:** ENA's FASTQ files (`ftp.sra.ebi.ac.uk`, over HTTPS), then what
  the pipeline itself reaches ([`docs/guides/compute.md`](../../docs/guides/compute.md)):
  BUSCO's lineages, sourmash's database, NCBI. 293 species are `r9`: Medaka
  downloads their R9.4.1 model from GitHub, out of reach of nodes without the
  internet; `benchmarks/real_pool/real_pool.config` shows how to give it as a
  file.
- **`pool.config`** gives BRAKER3 each species' closest AUGUSTUS model and runs
  Flye and Medaka in scratch; its `resourceLimits` line, commented, is where a
  machine's limits go. **`params.yaml`** keeps 50x of the nanopore reads
  (`--ont_max_depth 50`), links the results (`publish_dir_mode: link`) and gives
  AUGUSTUS's model for a species predicted ab initio, the pool's most common.
- **`--orthodb_proteins`** (OrthoDB's proteins of the fungi, `Fungi.fa.gz`, from
  <https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/>): without it a
  species without RNA-seq, 349 of the 447, is predicted by AUGUSTUS ab initio,
  with one model for the whole pool; with it, every species goes through BRAKER3
  with its own model.
- **The order:** the Hi-C pools first (`hwr-01`, `hw-01` to `hw-03`,
  `hr-01`, `hr-02`, `h-01`: 24 species, 117 GB in all), then `wr-` (WGS and
  RNA-seq, 17 pools), then `w-` (WGS, 71 pools); `big-` (the rusts and
  *Rhizophagus*, with Hi-C too) and `host-` last.

## On a SLURM cluster, with Apptainer or Singularity

Apptainer or Singularity is the engine to run on a cluster: no root and no
daemon, each image one file in a shared cache, and every step of the pipeline
(BRAKER3 has no conda environment: under conda the run refuses it). The yeast
pool of `docs/real-runs.md` ran with `-profile singularity` on Apptainer; set
`PROFILE` to the engine your cluster has, or to its nf-core profile.

1. **Settings, once:** clone the repository on the cluster, and edit
   `benchmarks/fungi/hpc/hpc.env`: the pipeline's revision, `DATA` (scratch, for the pools),
   `RESOURCES` (shared, for what every pool reads), the partition, how many
   pools at once (`SLOTS`), and whether compute nodes reach the internet
   (`NODES_ONLINE`; `srun curl -sI https://ftp.sra.ebi.ac.uk` tells). In
   `hpc/site.config`, the largest job your queue allows (`resourceLimits`).
2. **Resources, once,** on a login node: `bash benchmarks/fungi/hpc/setup.sh` downloads
   BUSCO's 43 lineages, sourmash's database, OrthoDB's fungal proteins and
   Medaka's R9.4.1 model into `RESOURCES` (about 6 GB). The runs then read them
   offline.
3. **A pilot:** `h-01` (Hi-C, no WGS) and `w-01` (WGS, R9 and R10 reads), 8 GB
   to download in all: `bash benchmarks/fungi/hpc/submit.sh $(bash
   benchmarks/fungi/hpc/pools.sh pilot)`. The first run pulls the images (about 12 GB) into the cache: run
   the pilot before many pools at once.
4. **The pools, by tier:** `bash benchmarks/fungi/hpc/submit.sh $(bash
   benchmarks/fungi/hpc/pools.sh hic)`, then `wgsrna`, `wgs`, `big`, `host`. Each pool is one SLURM job (2
   CPUs, 8 GB, `HEAD_TIME`) that downloads and prepares its reads, runs
   Nextflow, whose tasks are SLURM jobs of their own, and deletes its downloads
   and work folder when the run succeeds; at most `SLOTS` at once (jobs named
   `plexembler-slot<n>`, `--dependency singleton`). `DRY_RUN=1` prints the
   `sbatch` commands instead.
5. **Without the internet on compute nodes:** `bash benchmarks/fungi/hpc/run_login.sh
   <pools>` on the login node, in `tmux`: downloads there, preparation in a
   SLURM job (`srun`), Nextflow there with its tasks on SLURM, and the steps
   that download run there (`hpc/offline.config`). Pools run one after the
   other: a second `tmux` window runs other pools. Check that your cluster
   lets Nextflow (a JVM capped at 6 GB) run on its login node.

- **Following them:** `squeue -u $USER -o '%.10i %.18j %.12k %.8T %.10M %R'`
  (the pool is the job's comment); a pool's log is `DATA/logs/<pool>.<job>.log`,
  Nextflow's `DATA/<pool>/.nextflow.log`, its results `DATA/<pool>/results`.
- **A pool that stops** (its time, a failed task) is submitted again the same
  way: its prepared reads are kept, and Nextflow resumes (`-resume`).
- **Disk:** about 7 times a pool's `download_gb` at its peak (downloads,
  prepared reads, work folder), 100 GB for the median pool: `SLOTS` pools at
  once need that many times it on `DATA`.
- **Time:** a pool of yeasts takes hours, of 40 to 60 Mb genomes about a day,
  of the rusts several days (`HEAD_TIME`).

## The list

| Libraries | Pools | Species | Which |
|---|---|---|---|
| Hi-C, WGS and RNA-seq | 3 | 8 | `hwr-01`; the rusts `big-hwr-01`, `big-hwr-02` |
| Hi-C and WGS | 3 | 9 | `hw-01` to `hw-03` |
| Hi-C and RNA-seq | 3 | 6 | `hr-01`, `hr-02`; `big-hr-01`, *Rhizophagus irregularis* |
| Hi-C | 2 | 5 | `h-01`; `big-h-01`, *Puccinia hordei* |
| WGS and RNA-seq | 17 | 84 | `wr-01` to `wr-16`; `host-wr-01` |
| WGS | 71 | 335 | `w-01` to `w-66`; `big-w-01`; `host-w-01` to `host-w-04` |
| **All** | **99** | **447** | **1.43 TB to download** |

- **Groups:** 391 species in A alone, 47 in A and B, 9 in B alone. Group A's
  genome data are the isolate's own: its Hi-C and WGS runs are of the nanopore
  reads' BioSample (28 Hi-C runs, 428 WGS runs); its RNA-seq runs are of the
  same BioSample (81), the same study (23) or the same strain (38). Group B's 9
  take WGS of the same study, or of another strain for 2 of them (`Vcar`,
  `Tcap`, noted: they polish with that strain's variants).
- **Taxa:** Ascomycota 317, Basidiomycota 104, Mortierellomycota 8,
  Microsporidia 6, Mucoromycota 5, Chytridiomycota 2, and one each of
  Glomeromycota, Entomophthoromycota, Blastocladiomycota and Kickxellomycota;
  43 BUSCO lineages; 27 species of the CUG-Ser clade (genetic code 12).
- **Tiers:** 89 main pools of 2 to 6 species (72 of 5); 5 `big-` pools of
  genomes over 100 Mb (*Puccinia* ×3, *Rhizophagus*, *Podosphaera*,
  *Anisogramma*), each rust alone, being of one genus; 5 `host-` pools of
  species whose reads likely hold their host's DNA (Microsporidia,
  *Pneumocystis*, *Massospora*).
- **Papers:** 360 species have at least one paper behind their data (341
  cited in the catalog); 87 have none, most of them with data released in 2025
  or 2026.
- **Genomes to compare with:** 391 species have an NCBI assembly: of the reads'
  own BioSample for 318 (122 of them chromosome-level or complete), of the same
  strain for 14 (7), another strain's, the species' best, for 59 (23). 56 have
  none under any name, strain or BioSample: the run makes their first genome
  (`no_genome.tsv`, `no_genome_tree.png`).

## How the list was made

1. **The runs** (ENA's portal API, 30 Nov 2026, `tax_tree(4751)`): 13,020
   nanopore runs, 1,526 Hi-C runs and 9,419 more whose names, titles or
   protocols might be Hi-C, 329,656 paired WGS runs (Illumina, MGI, Element,
   Ultima) and 92,944 paired RNA-seq runs. Kept: nanopore runs of genomic DNA,
   not amplicons, with a FASTQ file and a mean read of 1 kb or more (6,732);
   Hi-C runs by strategy, or by a Hi-C, Omni-C, Micro-C, Arima, Proximo or
   proximity-ligation mention, paired, short-read (1,683); WGS runs of strategy
   WGS or WGA, not restriction-digested, reduced or captured, and not a Hi-C
   run labelled WGS; RNA-seq runs of strategy RNA-Seq, of 50 bp reads or longer
   and a million pairs or more.
2. **The species:** each run's taxon raised to its species with NCBI's taxonomy
   of the day; 847 species have nanopore runs, 696 of them Hi-C or WGS runs too.
3. **One isolate a species** (`curation/curate.py`): the BioSample whose nanopore
   reads (15x or more of the genome) come with Hi-C (300k pairs or more) and/or
   WGS (8x or more) of the same BioSample makes group A, scored by its Hi-C,
   WGS, depth, read length, year, RNA-seq and whether NCBI's reference genome is
   of its strain. Without one, a species with no NCBI assembly makes group B
   with its best isolate and any strain's Hi-C and WGS.
4. **How much of each run:** the first reads of each run, as in the yeast pool:
   60x of nanopore reads (the pipeline keeps 50x), 40x of WGS, 150k Hi-C pairs a
   Mb (2M to 30M), two RNA-seq runs of one study, 3M pairs each, as two
   replicates. `fetch.py` downloads 15 % more than these estimate from ENA's
   file sizes; `prepare.py` keeps whole records.
5. **The reads, checked:** the first megabyte of every nanopore run, for its
   chemistry (the basecaller's model in the read names, else the median read
   quality: Q15 and above is `r10`, under Q13 `r9`, between them `NA`, which the
   pipeline decides; any run before 2022 is `r9`) and for what it really is:
   PacBio reads labelled nanopore (3 runs) and reads without qualities (1) set
   aside. The first 4 MB of every Hi-C run, for its ligation junctions
   (GATCGATC: DpnII, MboI or Sau3AI; with GATCANTC as well: Arima's two enzymes;
   TTATAA above a shuffled motif: MseI; none: Omni-C or `none`), and for the
   runs without a clear junction, 6,000 pairs mapped to the species' reference
   (`mappy`): proximity ligation puts 20 to 80 % of them far apart, WGS none
   (one run labelled Hi-C was WGS, one mapped to another genome: both set
   aside). The WGS and RNA-seq runs' metadata, for mate-pair, jumping and
   linked-read libraries, RNA labelled WGS, and runs ENA does not serve as two
   FASTQ files: 82 set aside, a study at a time (`excluded.tsv`).
6. **Each species' samplesheet values:** genome size from NCBI's assemblies (the
   reference's when chromosome-level, else the median of the species'
   assemblies, else the genus' median: 57 species, noted); chromosomes from
   NCBI's assembly reports, from an assembly with 90 % or more of its length in
   chromosomes (173 species; `NA` for the others); genetic code from NCBI's
   taxonomy; BUSCO's deepest odb12 lineage holding the species; ploidy 2 for the
   rusts (dikaryons) and for diploid *Candida*, `NA` otherwise (haploid to the
   pipeline); telomere repeat `NA` (found from the reads).
7. **AUGUSTUS's model:** of the 32 fungal species AUGUSTUS was trained on, the
   one sharing the deepest taxon with the species (NCBI's taxonomy).
8. **The papers** (`curation/papers*.py`, `curation/rank_papers.py`): each study's
   BioProject record (its submitter's publications) and NCBI's BioProject-to-
   PubMed links; the PubMed IDs of the study's assemblies; Europe PMC's full
   text searched for the study's BioProject, SRA study, GEO series, runs,
   BioSamples, assemblies (GCA, GCF, WGS master, first chromosomes); then, for
   the 139 studies still without one, a web search, accepting a paper only when
   it cites the data or reports the same strain's sequencing by the submitting
   group: 60 found and verified, 20 likely (marked so in the catalog), 10 only
   related (the same strain's other work, cited as related), 49 none; a thesis
   is not counted. A paper reached through an assembly and more than a year
   older than the data is dropped (a species' description, cited by its type
   strain's genome); one citing the study itself stands, and the catalog says
   when it was published before the runs' release.
9. **The pools** (`curation/build.py`): species grouped by the libraries they
   have; in size order, each joins the open pool nearest its size (within 1.8x
   of the pool's mean) that holds no species of its genus and the fewest of its
   family, five at most; pools under three then merged or given a member of a
   larger pool where no genus is shared. A group too small for a pool joins one
   with fewer libraries (RNA-seq dropped first, then WGS, never Hi-C). One Hi-C
   library per enzyme set in a pool.

## What to keep in mind

- **Pools are made, not sequenced:** each species' reads come from its own
  runs, so no Hi-C pair joins two species (the noise floor the pipeline measures
  is zero) and each library's species' shares are the downloads', not a mix's.
- **Two Hi-C libraries in a pool:** a species takes its pairs from each, so its
  enzymes are both libraries' when the split gives it a pair of the other. A
  pool with a `hic-none` library (`hwr-01`, `hw-02`) also has WGS, so no Hi-C
  read is cut at a junction there.
- **Group A's RNA-seq** comes from the same BioSample, study or strain only:
  the 98 species with RNA-seq. Another strain's RNA-seq was left out: 115 of the
  349 others have some (`curation/curate.py` takes it with `c.level >= 2` made
  `c.level >= 1` for `rna`).
- **Hi-C enzymes are inferred** from the reads: 20 `DpnII` (the ^GATC enzymes),
  4 `DpnII,HinfI`, 2 `MseI` (*Kwoniella*), 2 `none` (no junction, yet proximity
  ligation by the mapping check: *Fusarium oxysporum*'s, *Morchella
  rufobrunnea*'s). The weakest library, *M. rufobrunnea*'s, puts 20 % of its
  mapped pairs far apart, against 42 % for a DpnII library of *S. cerevisiae*.
- **Chemistry `NA`** for 74 species, whose reads are between Q13 and Q15: the
  pipeline decides from NanoPlot's median quality.
- **Genome sizes** of 57 species are their genus' median (no assembly of
  theirs), and two are unknown; `n_chromosomes` is `NA` for 274 species. The
  pipeline estimates what is `NA`.
- **Papers not found are not proof of none:** the web search's allowance ran
  out partway, so a part of the 60 studies without a paper were checked only
  through Europe PMC, NCBI and ENA, and publishers' and preprint servers' pages
  were out of the searchers' reach. Their notes, study by study, are in
  `paper_search.tsv`.
- **No genome under a species' name is not no genome:** 5 species first
  counted in group B had one under another name, found by their strain or
  BioSample: a new species' name (*Cryptococcus jaspeensis* for DSM 104549), a
  strain's own taxon (*Mycogone* sp. X01501), a provisional name (*Psilocybe*
  sp. 'gandalfiana' for *P. maluti*), another genus (*Komagataea* sp. AT-2023
  for the *Barnettozyma* isolate NCYC 4493, also listed under that name), and an
  *Alternaria* isolate assembled on its own BioSample. The first three moved to
  group A; the last two left the list. Only NCBI was checked: JGI's MycoCosm
  and China's Genome Warehouse were out of reach, and hold genomes NCBI lacks.
- **The first reads of a run** are not a random sample: an Illumina run's first
  reads come from its first tiles, a nanopore run's from the start of its
  sequencing.
- **Families shared:** 22 pools hold two species of one family, two hold
  three (`w-05`, Saccharomycetaceae; `wr-01`, Pichiaceae), and `h-01`'s four
  are Phaffomycetaceae (the only Hi-C yeasts): always of different genera, far
  below the 95 % identity at which the pipeline warns.
