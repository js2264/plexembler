# plexembler

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![Pipeline](https://github.com/js2264/plexembler/actions/workflows/pipeline.yml/badge.svg)](https://github.com/js2264/plexembler/actions/workflows/pipeline.yml)
[![CI](https://github.com/js2264/plexembler/actions/workflows/ci.yml/badge.svg)](https://github.com/js2264/plexembler/actions/workflows/ci.yml)
[![Docs](https://github.com/js2264/plexembler/actions/workflows/docs.yml/badge.svg)](https://js2264.github.io/plexembler/)
[![Codecov](https://codecov.io/gh/js2264/plexembler/branch/main/graph/badge.svg)](https://codecov.io/gh/js2264/plexembler)
[![License](https://img.shields.io/badge/license-MIT-blue)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

<img alt="plexembler's metro map: each species' nanopore reads, filtered and assembled into contigs; the pooled WGS, Hi-C and RNA-seq libraries split between the species, then the contigs screened, polished, scaffolded into chromosomes, mapped and annotated; each species' expression, tracks, ploidy, closest known genome and report, and its pool's report." src="docs/assets/metro_map.svg">

Reference genomes, gene annotations, Hi-C maps and expression tables for every
species of a pool, from per-species nanopore reads and pooled Hi-C, WGS and
RNA-seq.

Each species of a pool has its own nanopore reads; the Hi-C, WGS and RNA-seq
libraries are made once, from the cells of every species mixed in one tube.
plexembler assembles each species from its nanopore reads, splits the pooled
libraries between the species by competitive mapping, and gives each species
its polished, screened and scaffolded genome, its gene annotation, its Hi-C
map, its expression table and its report.

> [!NOTE]
> plexembler 0.6.0 is the complete workflow, every step of the six milestones
> of [the implementation plan](https://js2264.github.io/plexembler/plan/): it
> makes each species' contigs, splits the pooled libraries between the
> species, screens and polishes the contigs, scaffolds them into chromosomes
> with Hi-C, finds their telomeres, centromeres and ploidy, annotates their
> repeats, genes, non-coding RNAs and mitochondria (and, given their
> databases, their genetic code and genes' functions), writes their
> expression tables, tracks and reports, each pool's report and a chromosomix
> store, and finds each species' closest known genome in sourmash's database
> of NCBI's fungi and draws its dotplot against it. `-profile test_full` runs
> it on the benchmark pool's easy set, whose every check that gates it passes
> ([the benchmarks](https://js2264.github.io/plexembler/benchmarks/)). The
> steps left out of it are in the plan.

## Install

```bash
# 1. uv
curl -LsSf https://astral.sh/uv/install.sh | sh && . ~/.local/bin/env
# 2. [Optional] micromamba, to run the tools without Docker or Apptainer
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C ~/.local bin/micromamba
# 3. plexembler, with Nextflow's launcher and Java
uv tool install 'plexembler[java]'
# 4. Run it on the test data (-profile test,docker without micromamba)
plexembler run -profile test,micromamba --outdir results
```

On an Apple silicon Mac, micromamba's URL ends in `osx-arm64`. Without the
`java` extra, Nextflow runs on the machine's Java, 17 or newer.
`plexembler run` runs `nextflow run js2264/plexembler -r v<version>`, the
pipeline of the release installed, and passes it every other argument: with a
Nextflow of your own (26.04.0 or newer), `nextflow run js2264/plexembler`
takes the same.

## Quick start

```bash
# with micromamba (step 2): AUGUSTUS's genes, BRAKER3 having no conda environment
plexembler run -profile micromamba --gene_predictor augustus \
    --input species.csv --libraries libraries.csv --outdir results

# with a container engine: BRAKER3's genes
plexembler run -profile docker \
    --input species.csv --libraries libraries.csv --outdir results
```

## On a SLURM cluster

Nextflow runs as a SLURM job of its own and submits each step as another, in
Apptainer's images; one run takes every pool of the samplesheets (their `pool`
column). On Institut Pasteur's Maestro, `-profile maestro` gives each step its
QoS, its partitions, its CPUs and its memory
([`conf/maestro.config`](https://github.com/js2264/plexembler/blob/main/conf/maestro.config));
elsewhere, a config of your own gives your partitions and QoS
([compute](https://js2264.github.io/plexembler/guides/compute/#on-a-slurm-cluster)).

```bash
#!/bin/bash
# run.sbatch: Nextflow waits on its steps for days, on the long QoS
#SBATCH -J plexembler -p long -q long -c 2 --mem 8G -t 7-00:00:00 -o plexembler.%j.log
module load java apptainer                              # Java 17 or newer, unless plexembler[java]
export NXF_APPTAINER_CACHEDIR=/path/to/shared/apptainer # the images, some 15 GB, kept between runs
export APPTAINER_CACHEDIR=/path/to/scratch/apptainer    # Apptainer's own cache, out of $HOME
export NXF_OPTS='-Xms1g -Xmx6g'
# -r main: 0.6.0 has no Maestro profile of its own; with a later release, leave it out
plexembler run -r main -profile maestro \
    --input species.csv --libraries libraries.csv --outdir results \
    -w /path/to/scratch/work -resume -ansi-log false
```

`sbatch run.sbatch` starts it, and starts it again after a stop: `-resume`
keeps every step done. The same `plexembler run` with `-preview`, on the login
node, checks the samplesheets and their files first, running nothing.

- **The samplesheets** ([usage](https://js2264.github.io/plexembler/usage/)):
  each Hi-C library's `enzymes` (`DpnII,HinfI` for Arima, `none` for Micro-C
  or Omni-C); each species' `chemistry`, `busco_lineage`, `genetic_code` (12
  for the CUG-Ser clade) and `ploidy`, where known.
- **Genes:** AUGUSTUS's *S. cerevisiae* model for every species, unless
  `--augustus_species` names a closer one; `--orthodb_proteins` (OrthoDB's
  `Fungi.fa.gz`) adds the proteins of related species as evidence.
- **The compute nodes download** the images, BUSCO's lineages, sourmash's
  database and NCBI's genomes, through Maestro's proxy, which the pipeline
  passes into each step's container ([the network](https://js2264.github.io/plexembler/usage/#the-network)).
- **A step over a day**, BRAKER3's or RepeatModeler's on a genome of several
  hundred Mb, goes to the long QoS by a block of your own, which overrides
  its class (`-c long.config`): `process { withName: 'BRAKER3' { queue =
  'long'; clusterOptions = '--qos long'; time = 365.d; cpus = 3 } }`, 3 of the
  5 CPUs the long QoS gives a user, the head job holding 2. The work folder
  takes some hundreds of GB for a few dozen species
  ([compute](https://js2264.github.io/plexembler/guides/compute/#on-institut-pasteurs-maestro)).

## Documentation

<https://js2264.github.io/plexembler/>: [concepts](https://js2264.github.io/plexembler/concepts/),
[usage](https://js2264.github.io/plexembler/usage/),
[outputs](https://js2264.github.io/plexembler/output/),
[the implementation plan](https://js2264.github.io/plexembler/plan/) and
[how to cite plexembler](https://js2264.github.io/plexembler/citation/).
