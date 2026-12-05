# Benchmarks, and runs on many species

Two kinds of runs, for two questions:

- **Benchmarks:** does the pipeline get it right? Their answers are known
  (reads simulated from references, or real reads of species with finished
  ones), their checks pass or fail (each milestone's "Done when",
  [docs/plan.md](../docs/plan.md)), and GitHub Actions runs them.
- **Runs on many species:** what does the pipeline make of public data it was
  not tuned on? Dozens to hundreds of species, most without a finished
  reference, some without any genome, run on your own machine or cluster,
  never in CI; nothing checks their results.

| | Benchmarks | Runs on many species |
|---|---|---|
| What | `make_benchmark_data.py`: three yeasts, simulated, in three sets; `real_pool/`: *S. pombe* and *S. cerevisiae*, real | `fungi/`: 447 fungal species of ENA, in 99 pools |
| Truth | Known: the references, and where each read comes from | An NCBI genome for 391 species (of the reads' own isolate for 318), none for 56 |
| Checks | `evaluate.py`, each milestone's; `real_pool/compare.py` | None: `CATALOG.md` names each species' genome to compare with |
| Where | GitHub Actions (`benchmarks.yml`, `real-pool.yml`), or any machine | Your machine, or a SLURM cluster (`fungi/hpc/`); 1.43 TB to download |
| Results | [The benchmarks page](https://js2264.github.io/plexembler/benchmarks/), each release's; the workflows' summaries and artifacts; [docs/real-runs.md](../docs/real-runs.md), a run a section | Each pool's `results/` |

## Benchmarks

### The simulated pool

What each milestone's "Done when" ([docs/plan.md](../docs/plan.md)) is checked
on: a pool of yeasts whose truth is known, simulated from their references, in
three sets, from the easiest to the hardest.

#### The species

`make_benchmark_data.py` writes each set from three references at NCBI and
their annotations:

| Species | Strain | Reference | Kept | Genes (characterized) |
|---|---|---|---|---|
| `Scer` | *Saccharomyces cerevisiae* S288C | GCF_000146045.2 | chrI, chrIII, chrVI, chrM | 391 (339) |
| `Spar` | *S. paradoxus* CBS432 | GCA_002079055.1 | chrI, chrIII, chrVI, chrM | 349 (287) |
| `Cgla` | *Nakaseomyces glabratus* CBS138 | GCF_000002545.3 | chrA, chrB, chrM | 412 (371) |

Each nuclear chromosome's centromere (`truth/<species>.centromeres.tsv`): `Scer`'s
are R64's annotation's (CEN1, CEN3, CEN6). `Spar`'s are not annotated: they are
its point centromeres, found by their elements as S288C's are (a CDEI,
RTCACRTG; a CDEII of 84 to 86 bp, 90 to 92 % A and T; a CDEIII ranked highest
by S288C's 16), one such site on each chromosome. `Cgla`'s are not annotated
either, and S288C's elements are not found in it: the benchmark puts each in
its chromosome's most A- and T-rich 80 bp (a CDEII's mark) of its middle half,
10 kb or more from the repeats any set plants.

`Scer` and `Spar` are a pair of a genus, about 88 % identical: their pooled
short reads are the hard ones to split (docs/plan.md, Decisions). `Cgla` is far
from both. Genes are the nuclear protein-coding ones of the references'
annotations; a gene is characterized unless its annotation calls it
"uncharacterized protein" (`Scer`) or "hypothetical protein" (`Spar`), or, for
`Cgla`, whose annotation calls every gene uncharacterized, unless its note names
an *S. cerevisiae* homolog that is itself characterized
(`truth/<species>.genes.tsv`, each gene's class and why).

#### The three sets

Each set plants more of the repeats yeast genomes hold, and gives nanopore
reads and Hi-C less able to resolve them. The repeats are S288C's own: its Ty1
element YARCTy1-1 (chrI, 5,925 bp from LTR to LTR), which lands upstream of a
tRNA gene, as Ty1 does, and duplicates the 5 bases it lands on; the Y' element
at chrXIV's left end (6,617 bp), planted just inside a chromosome's telomeric
repeat, tandem copies separated by a short telomeric repeat; and a unit of its
rDNA (chrXII, 9,137 bp). Each species' families are S288C's diverged (`Spar`'s
by 8 %, `Cgla`'s by 25 %), each copy diverged a little more from its family's
(Ty1 0.2 %, Y' 0.5 %, rDNA 0.05 %). No repeat lands in a gene.

| | `easy/` | `medium/` | `hard/` |
|---|---|---|---|
| Ty1 elements | one per chromosome | one every 100 kb | one every 70 kb, and three in tandem once per chromosome |
| Y' elements | none | at half the chromosomes' ends, one or two in tandem | at three quarters of the ends, two to four in tandem |
| rDNA | none | none | twelve units in tandem on each species' longest chromosome |
| Nanopore reads (R10's models) | 99.5 % identity, N50 about 25 kb, 50× | 98 %, about 11 kb, 40× | 96 %, about 6 kb, 30× |
| Their shared errors | one every 50 kb | one every 20 kb | one every 10 kb |
| Badread's junk, random and chimeric reads, its glitches | none (its recipe for good reads) | 1 % each, a glitch every 10 kb (its defaults) | the same |
| Hi-C pairs, random ligations | 1,000,000, 1 % | 400,000, 3 % | 150,000, 6 % |
| Hi-C between chromosomes, unligated, duplicates | 10 %, 3 %, 3 % | 12 %, 5 %, 5 % | 15 %, 8 %, 10 % |
| Hi-C between chromosomes near both centromeres | 15 % | 15 % | 15 % |

| Reads | How | Truth in the read's name |
|---|---|---|
| Nanopore, per species (`ont/<species>.fastq.gz`) | Badread 0.4.1, R10.4.1's error and quality models (`nanopore2023`), at the set's identity, length, depth and artifacts; from the genome with its shared errors (70 % of them a homopolymer a base too long or too short, the others substitutions, outside the planted repeats), as a nanopore consensus keeps them, for the short reads' polishing to fix; bleed-through: 15 % of `Spar`'s reads are `Cgla`'s (enough to assemble some), 1 % of the others' another species' | the sequence, strand and position |
| WGS, pooled (`pool/wgs_R{1,2}.fastq.gz`) | InSilicoSeq 2.0.1, NovaSeq's errors, 100× of each species: its held-out pairs (10 %) see a genome's QV past 40 | the sequence |
| Hi-C, pooled (`pool/hic_R{1,2}.fastq.gz`) | here: Arima's DpnII and HinfI, the set's pairs; each pair two restriction fragments' ends ligated, a read through the junction when the molecule is short; contacts decaying as 1/s; of those between chromosomes, 15 % near both centromeres (each mate a normal draw around its chromosome's, 15 kb its standard deviation), the Rabl configuration: on a real map of *S. cerevisiae*, the pairs within 20 kb of two centromeres are 5 to 6 times as many as a uniform draw puts there, here 5 to 7 times; random ligations a partner from anywhere in the pool, by abundance (ε) | both ends, their sites and enzymes |
| RNA-seq, pooled (`pool/rna-<condition>-<replicate>_R{1,2}.fastq.gz`) | here: two conditions (YPD, heat) of two replicates, 500,000 pairs of 100 bp each, reverse-stranded (dUTP); 40, 35 and 25 % of the pairs `Scer`'s, `Spar`'s and `Cgla`'s; each gene's fragments (250 bp on average) drawn by its level and its length, its level log-normal, 15 % of the genes changed in heat (a log2 fold from N(0, 1.5)), each replicate's noise 15 % | the species and the gene |

Each species' mitochondrion is 5 copies per nuclear genome in every library
but the RNA-seq. `truth.json` records every number above, the set's level and
where each repeat sits (its family, copies, and whether it is a tandem array);
`species.csv` and `libraries.csv` are the run's samplesheets. The truth:
`references/<species>.fa` (the genome, its repeats in),
`references/<species>.gtf` (its genes, in the genome's coordinates, each
protein-coding gene's `gene_class`), `references/<species>.cds.fa` (its nuclear
protein-coding genes' CDS), `truth/<species>.genes.tsv` (those genes, each
characterized or not), `truth/<species>.tpm.tsv` (each gene's true TPM in each
RNA-seq library), `truth/<species>.ont_errors.tsv` (the nanopore reads'
shared errors) and `truth/<species>.centromeres.tsv` (its centromeres, in the
genome's coordinates, and where each comes from).

The sets are deterministic: the same `GENERATOR_VERSION` writes the same reads,
and a version keeps the seed of the one before (`SEED`), so that changing one
set leaves the others' reads as they were.
They are published, with that version, as the release `benchmark-data-v<N>`
(`<set>.tar`, and `<set>.sha256`, each file's checksum), which
[the benchmarks' workflow](../.github/workflows/benchmarks.yml) downloads, or
makes and publishes when it does not exist.

```bash
# A set, without the simulators
gh release download benchmark-data-v5 --repo js2264/plexembler --dir benchmarks/data --pattern 'medium.*'
tar -xf benchmarks/data/medium.tar -C benchmarks/data
(cd benchmarks/data && sha256sum -c medium.sha256)
```

Or make them (`--level` for one set):

```bash
# The simulators: Badread and InSilicoSeq
micromamba create -p .bench -c conda-forge -c bioconda python=3.12 badread=0.4.1 insilicoseq=2.0.1
PATH=$PWD/.bench/bin:$PATH python benchmarks/make_benchmark_data.py --outdir benchmarks/data --threads 4
```

#### A run, and its checks

```bash
nextflow run . -profile benchmark_medium,docker --outdir results
python benchmarks/evaluate.py --results results --data benchmarks/data/medium --milestone 1
```

The profiles `benchmark_easy`, `benchmark_medium` and `benchmark_hard` run the
pipeline on a set (`benchmark` is the medium one), each task within GitHub's
runner (4 CPUs, 12 GB). `evaluate.py` runs BUSCO on the references, QUAST and
minimap2 against them, and plexembler's own `junctions` (`--busco`,
`--quast`, `--minimap2`, `--plexembler`: how to run them, on PATH by default)
and writes `results/benchmark/m<N>.md`; it exits 1 when a check fails (a check
with nothing to judge reads "not judged"; a reported one, "(reported)", says how
far the pipeline gets and decides nothing). Each milestone's checks are its
"Done when":

- milestone 1, the kept contigs: BUSCO against the reference's,
  misassemblies (QUAST's, each between two pieces aligned over 10 kb: a
  shorter piece, such as another chromosome's subtelomere at a contig's end,
  is not one); and the QV after polishing, against the reference (QUAST's
  mismatches and indels);
- milestone 2, the two splits (on the contigs, then on the screened contigs)
  and their epsilon (the screened contigs' deciding; the first, which a
  species' assembled bleed-through holds low, reported), the screened contigs
  and the polishing: its QV, and its
  errors against the reference, QUAST's, and a polishing that fixes some kept;
  the same of the Hi-C reads' polishing, a pool's fallback without WGS
  (`--hic-results`: a second run, polished with the Hi-C reads, `--polish_reads
  hic`), and, reported, the errors it fixed against those the WGS pairs' did
  (80 % the aim, deciding nothing);
- milestone 3, each genome's chromosomes against the reference's (whole, end
  to end; the planted tandem arrays, which no read crosses, left out, an array
  at a chromosome's end moving that end inside it; an end missed is named),
  its misassemblies (as milestone 1's) and its flagged joins; and, on its own Hi-C pairs, its chromosomes cut in two and
  laid back (each join supported), and planted misjoins, an inversion and a
  translocation (each flagged);
- milestone 4, its characterized reference genes found among its predicted
  ones (a CDS covering 80 % of the reference's at 95 % identity), BUSCO on its
  proteins against BUSCO on its genome;
- milestone 5, Spearman's rho between its TPM and the true TPM, in every
  RNA-seq library, on its genes paired with the reference's.

#### In CI

[`benchmarks.yml`](../.github/workflows/benchmarks.yml) runs the pipeline on
each set, a job each, in parallel (Docker, on GitHub's runner, the package's
image built from the checkout), then the checks: every set's and every
milestone's for every release tag (`v*`), and by hand (Actions, Benchmarks,
Run workflow: a branch, one set or all, one milestone or all, and whether to
publish the sets to their data release). The easy set must pass; the medium and
hard sets measure how far the pipeline gets, their failures reported, not the
run's, whatever they pass (docs/plan.md, Decisions, "Benchmark gate"). Each
milestone's table lands in the run's summary, its report in the run's
artifact. A run takes hours, so a pull request has the pipeline's
nf-tests instead (`pipeline.yml`).

A set is fetched from its data release, `benchmark-data-v<N>`
(`make_benchmark_data.py`'s `GENERATOR_VERSION`), as `<set>.tar`, or made by the
run when the release lacks it. A release's run, or one asked to publish,
publishes a set it made there, with each file's checksum (`<set>.sha256`), and
each set's files one by one, `<set>-<path, its / a ->`, with samplesheets naming
them so, `<set>.species.csv` and `<set>.libraries.csv` (`flatten.py`): a run
reads them where they are, a relative path from its samplesheet's folder, a
URL's included. `-profile test_full` runs the easy set so
(`conf/test_full.config`, whose version `tests/test_benchmarks.py` checks).

#### The benchmarks page

The run's last job renders [`benchmarks.qmd`](benchmarks.qmd), a Quarto
notebook (CONVENTIONS.md § 20): each set's checks, milestone by milestone,
those that gate passed of those judged, and each run's time and memory, which
[`timing.py`](timing.py) reads from Nextflow's trace: each step's tasks, their
hours and CPU hours, the longest of them and the most memory one used, a task
taken from the cache or retried left out. A release's run attaches the page,
`benchmarks.html`, to its release and deploys the documentation again, which
publishes the newest release's at
[/benchmarks/](https://js2264.github.io/plexembler/benchmarks/) (`docs.yml`,
a page that says so until a release has one, `placeholder.html`); a run by
hand keeps it as its artifact, `benchmarks-page`. Locally, from a run's
results:

```bash
mkdir -p benchmarks/pages/easy && cp -r results/benchmark benchmarks/pages/easy/
python benchmarks/timing.py results/pipeline_info/execution_trace_*.txt \
    -o benchmarks/pages/easy/timing.tsv
uv run --no-project --python 3.13 --with quarto-cli==1.11.9 --with jupyter==1.1.1 \
    --with papermill==2.6.0 --with pandas==2.3.3 --with matplotlib==3.10.3 \
    --with tabulate==0.9.0 quarto render benchmarks/benchmarks.qmd -P results:$PWD/benchmarks/pages
```

The page is `benchmarks/benchmarks.html`; git ignores it, and the folder.

A run is the same as the last on the same code: the sets' reads are fixed,
and each step makes the same results from the same input. chopper, which
filters the nanopore reads, runs on one CPU: on several, it wrote each run's
reads in another order, and Flye, given the same reads in another order,
assembled them otherwise. On the easy set, *S. paradoxus*' chrIII ended 7 kb
short of its right end in one run of four (`90 % of its chromosomes end to
end`, run 46512791091), and its contigs' errors went from 1.94 to 4.17 per 100
kb between two releases' candidates; locally, one of two orders of the same
reads gave a chrIII 356,816 bp long, the other 363,601. Flye itself, given the
same file, gives the same contigs on one thread and on four.

### The real pool

The sets simulate their reads; [`real_pool/`](real_pool/) runs the pipeline
on public reads of real species, measured against their references
(`docs/real-runs.md`, a section a run): `download.sh` fetches the first bytes
of each run's FASTQ files and the references, `prepare.py` pools them as one
pool's libraries would hold them and writes the samplesheets,
`real_pool.config` and `params.yaml` hold the run's settings, and `compare.py`
measures the run with `evaluate.py`'s functions: misassemblies, each placed on
the reference, errors per 100 kb, chromosomes end to end, BUSCO, Merqury's QV,
the reference's genes found, and the split, read by read (each pooled read is
named after its run). `scaffolding.py` gives each genome's scaffolding as
far as the run got: the candidates and the one kept, YaHS's joins and their
verdicts, the cuts, and the genome's chromosomes and telomeres.
`real-pool.yml` runs it all on GitHub Actions, by hand: on GitHub's runner,
which stops it at 6 hours, or on a self-hosted one (`docs/real-runs.md`).

### Pooled nanopore DNA

[`pooled_ont/`](pooled_ont/) asks whether the species' nanopore DNA could be
pooled too, one library for the pool, its reads assembled together, binned
with the pooled Hi-C and split by bin
([docs/pooled-nanopore.md](../docs/pooled-nanopore.md)): `mix_reads.py` draws
each species' reads to its depth, as one run of the pooled DNA would hold
them; `mix_hic.py` gives the real pool's Hi-C its pairs between species;
`simulate_full.py` simulates whole genomes. `run_benchmark_sets.sh`,
`run_sim.sh` and `run_real.sh` assemble, bin, evaluate and scaffold each mix
(`run_mix.sh`, `pooled_ont.py`, `scaffold_mix.sh`), `run_plexembler.sh` runs
plexembler from each bin's reads or from each species' own, and
`summarize.py` writes the tables. None of it runs in CI.

### To come

The sets' next versions: misjoins the scaffolder itself makes (planted ones
are laid out where they are scored), a species of R9.4.1 reads, for the
chemistries' mix, and Badread's junk reads in the easy set too, once the
pipeline drops them before assembling (docs/plan.md, T2).

## Runs on many species

Public reads of many species, chosen and pooled ahead of a run: each species'
runs and samplesheet values, each pool's samplesheets and settings, and the
scripts that download a pool's reads, prepare them and run the pipeline on
them, on one machine or on a cluster. A run makes each species' genome,
annotation, Hi-C map and expression table; nothing here measures them, and a
species' reference, where there is one, may be another isolate's.

### Fungi

[`fungi/`](fungi/): 447 fungal species of ENA in 99 pools, each with nanopore
reads and Hi-C and/or WGS pairs of one BioSample, or with no genome in NCBI at
all, as found on 30 November 2026. [`fungi/README.md`](fungi/README.md) is its
guide: the files, a pool's run on one machine or on a cluster, how the list was
made, and what to keep in mind. [`fungi/CATALOG.md`](fungi/CATALOG.md) gives
each species' runs, its genome to compare with and the papers behind its data.

```bash
# A pool on one machine: its reads from ENA into /path/to/data/hw-01/, pooled, then the pipeline
bash benchmarks/fungi/scripts/run_pool.sh hw-01 /path/to/data -resume

# On a SLURM cluster, with Apptainer: benchmarks/fungi/hpc/hpc.env edited first
bash benchmarks/fungi/hpc/setup.sh                                               # once, on a login node
bash benchmarks/fungi/hpc/submit.sh $(bash benchmarks/fungi/hpc/pools.sh pilot)  # two small pools first
bash benchmarks/fungi/hpc/submit.sh $(bash benchmarks/fungi/hpc/pools.sh hic)    # then a tier at a time
```

### Another collection

Another clade, or another kind of data, goes in a folder of its own beside
`fungi/`, laid out the same way: a guide, a catalog, `pools/<pool>/` with each
pool's samplesheets, `params.yaml` and `pool.config`, and the scripts that
fetch and prepare a pool's reads. What its list is made from, the archives'
metadata of the day, stays out of git (`.gitignore`).
