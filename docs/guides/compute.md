# On a workstation or a cluster

The same pipeline runs on a workstation and on a SLURM cluster: only the
profile and a small config file change. Yeast-sized genomes are small, so most
steps fit anywhere; the few that do not are named below.

## On a workstation

Docker (or Apptainer) and the local executor. Tell Nextflow how much of the
machine it may take, in a config file of your own:

```groovy title="workstation.config"
process {
    resourceLimits = [ cpus: 32, memory: 128.GB, time: 72.h ]
}
executor {
    cpus   = 32
    memory = 128.GB
}
```

```bash
nextflow run js2264/plexembler -profile docker -c workstation.config \
    --input species.csv --libraries libraries.csv --outdir results
```

With an NVIDIA GPU and the NVIDIA container toolkit, add `gpu` to the profile:
the steps labelled `process_gpu` (Helixer, `dorado polish`) get it (`--gpus all` for Docker, `--nv` for Apptainer).

## On a SLURM cluster

Apptainer (or Singularity), and the SLURM executor; on a cluster without
either, conda's environments instead (`-profile micromamba`,
[usage](../usage.md#without-a-container-engine)). If your institution has a
profile in [nf-core/configs](https://nf-co.re/configs/), use it: it sets the
executor, the queues and the container cache. On Institut Pasteur's Maestro,
the pipeline's own `-profile maestro` ([below](#on-institut-pasteurs-maestro)).
Otherwise, a config file of your own:

```groovy title="slurm.config"
process {
    executor       = 'slurm'
    queue          = 'common'
    resourceLimits = [ cpus: 64, memory: 512.GB, time: 7.d ]
    withLabel: 'process_gpu' {
        queue          = 'gpu'
        clusterOptions = '--gres=gpu:1'
    }
}
executor {
    queueSize       = 100
    submitRateLimit = '10/1min'
}
apptainer {
    enabled  = true
    cacheDir = '/shared/containers/apptainer'
}
```

```bash
nextflow run js2264/plexembler -profile apptainer,gpu -c slurm.config \
    --input species.csv --libraries libraries.csv --outdir results
```

Run Nextflow itself in `tmux` or `screen`, or as a SLURM job of its own: it
waits on the jobs it submits.

A config given with `-c` holds the run's resources, executor and containers;
the pipeline's parameters go on the command line or in a params file
([usage](../usage.md#parameters)).

Nextflow gives each Apptainer or Singularity container the node's `TMPDIR`
but does not mount it, and some steps write there (LRGE, among others): the
pipeline's own `runOptions` mount it, `'${TMPDIR:+-B "$TMPDIR"}'`, where it is
set. `runOptions` of your own, or of your institution's profile, replace
them: keep that mount in yours, as `-profile maestro` does, or a step whose
`TMPDIR` is outside the container's folders (`/local/scratch/tmp` on Maestro)
stops with `No such file or directory`.

### On Institut Pasteur's Maestro

`-profile maestro` runs each step as a SLURM job, in Apptainer's image, in two
classes of Maestro's
([`conf/maestro.config`](https://github.com/js2264/plexembler/blob/main/conf/maestro.config)):
its QoS, which sets its time and its partitions, and its size, which sets its
CPUs and its memory. A step killed at its time limit is retried once on the
next QoS up, and one killed for its memory with twice as much.

| QoS | Time | Partitions | Its steps |
|---|---|---|---|
| `ultrafast` | 5 min, then `fast`'s | common, dedicated | a genome indexed, joined or converted; a choice from a few tables |
| `fast` | 2 h, then `normal`'s | common, dedicated | the reads' checks and k-mers, the Hi-C pairs and maps, the scaffolds, the checks and reports |
| `normal` | 24 h | common | the assembly and its polishing, the reads' alignments, the variants, repeats, genes and their functions, the non-coding RNAs |

| Size | CPUs | Memory | Its steps |
|---|---|---|---|
| `single` | 1 | 4 GB | the tools on one thread, plexembler's commands |
| `single`'s CPU | 1 | its module's, from the genome | bwa-mem2's and bwa's indexes |
| `low` | 4 | 8 GB | the reads' checks, the Hi-C pairs and maps, depths, expression |
| `medium` | 12 | 48 GB | the assembly and its polishing, the reads' alignments, k-mer counts, repeats, genes |
| `high` | 24 | 96 GB | eggNOG-mapper |

bwa-mem2's index asks 280 MB for every 10 MB of its FASTA, four times as much
gzipped, and twice as much on a retry: 1.1 GB for a 23 Mb genome gzipped,
where it peaks at 550 MB. bwa's asks 7 bytes for each byte of its FASTA, 1 GB
at least.

```bash
nextflow run js2264/plexembler -profile maestro \
    --input species.csv --libraries libraries.csv --outdir results
```

It extends nf-core's `maestro` profile, with Apptainer in place of its
Singularity whatever `-profile`'s order. nf-core's `normal` and `long` are not
needed: their `resourceLimits` would hold every step within a day, or within
5 CPUs. Point `NXF_APPTAINER_CACHEDIR` at shared storage, or each run pulls
some 15 GB of images into its work folder;
[the README](https://github.com/js2264/plexembler#on-a-slurm-cluster) runs
the head job on the long QoS.

With `-profile maestro,gpu`, the step that can use a GPU, Dorado's polish
(`--ont_polisher dorado`), gets one: on the `gpu` partition, with
`--gres=gpu:1` and Apptainer's `--nv`. Nextflow's SLURM executor asks for no
GPU of its own.

A block of your own for a step, by its name, overrides its classes. On a
genome of several hundred Mb, a step over a day goes to the long QoS: no time
limit, on the `long` partition, 5 CPUs a user, the head job's among them.

```groovy title="long.config"
process {
    withName: 'BRAKER3|REPEATMODELER_REPEATMODELER' {
        queue          = 'long'
        clusterOptions = '--qos long'
        time           = 365.d
        cpus           = 3
    }
}
```

## What a yeast pool needs

Measured on [a pool of two yeasts](../real-runs.md) of 12 Mb, *S. pombe* and
*S. cerevisiae* (50× nanopore, 40× WGS, 2M Hi-C and 2M RNA-seq pairs a
species and library), each task within 4 CPUs and 12 GB:

- **Time**: about 5 hours on 4 CPUs, Flye the longest step (49 min).
- **Memory**: no step above 10 GB (Flye 9.9 GB, Medaka 8.0 GB, every other
  step 3.1 GB or less); 16 GB is enough.
- **Disk**: the work folder held 25 GB at most, beside 12 GB of container
  images and 1.6 GB of BUSCO's two lineages; the results, 0.65 GB.
- **Network**: BUSCO's lineages are downloaded unless `--busco_db` gives
  them, once at the start when every species' lineage is named
  (`BUSCO_DOWNLOAD`), else by each BUSCO run; sourmash's database (177 MB)
  is downloaded at the start (`SOURMASH_DOWNLOAD`), and each species'
  closest genome from NCBI; and Medaka downloads the model of an `r9` species
  from GitHub (its image holds the R10.4.1 models only): compute nodes
  without the internet need the lineages and the database given, or their
  downloads run on the login node, and stop at an `r9` species' Medaka
  ([usage](../usage.md#the-network)).

nf-core's labels size a step for far larger genomes. On a cluster a request
holds a job in the queue and counts against its share whether used or not, so
the steps below ask for less than their label (`conf/base.config`); memory
doubles on a retry. A task is retried once when it was killed (exit status
130 to 145, as for its memory or its time), and when Docker or Podman
failed to start it (125), as when the download of its image was cut off.
For genomes much larger than a yeast's, raise them in a config of your own
(`withName` blocks).

| Step | Asks for | Measured peak (4 CPUs at most) |
|---|---|---|
| Flye | 12 CPUs, 32 GB, 16 h | 9.9 GB, 3.4 CPUs, 49 min |
| Medaka | 4 CPUs, 16 GB, 8 h | 8.0 GB, 2.3 CPUs, 7 min |
| bwa-mem2, minimap2, STAR | 12 CPUs, 16 GB, 8 h | 3.1 GB at most, 3.8 CPUs |
| bwa, RepeatMasker | 12 CPUs, 8 GB, 8 h | 0.4 GB, 3.6 CPUs |
| BRAKER3 | 12 CPUs, 16 GB, 16 h | 1.2 GB, 2.9 CPUs, 9 min |
| BUSCO | 6 CPUs, 12 GB, 8 h | 2.0 GB, 3.8 CPUs, 19 min |
| RepeatModeler | 6 CPUs, 8 GB, 8 h | 0.5 GB, 2.8 CPUs, 20 min |
| chopper, pypolca | 6 CPUs, 8 GB, 4 h | 1.8 GB, 3.8 CPUs |
| meryl count, STAR's index | 4 CPUs, 16 GB, 4 h | 2.6 GB, 2.1 CPUs |
| pairtools sort and dedup, skani, featureCounts | 4 CPUs, 8 GB, 4 h | 0.4 GB, 3.0 CPUs |
| cooler, `plexembler split` | 2 CPUs, 8 GB, 8 h | 1.8 GB, 1.2 CPUs |
| Polypolish, YaHS | 1 CPU, 12 GB, 4 h | 1.0 GB, 1 CPU (Polypolish's label asked 200 GB) |

## What needs more than the rest

| Step | What it needs | When it runs |
|---|---|---|
| InterProScan | its database, about 100 GB | when `--interproscan_db` is given |
| Helixer, `dorado polish` | a GPU, for speed | optional steps |

These come with their milestones ([implementation plan](../plan.md)). Databases
are given as paths, downloaded once to shared storage; the small ones
(BUSCO's lineages, OrthoDB's proteins, Rfam) are downloaded by the pipeline
when no path is given: BUSCO's, once per run, today; into a cache folder kept
between runs, to come.

## Resuming and cleaning up

`-resume` reuses every finished step. The work directory (`-w`, by default
`./work`) holds every step's files: put it on scratch storage on a cluster,
and delete it once the results are checked.
