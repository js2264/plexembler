# Command line

Every command of plexembler, and every option. `tests/test_docs.py`
checks this page against the command line: a command or an option that is
missing here, or that the command line does not have, fails the tests.

Each command has a section headed with its name, `` ### `name` { #name } ``
(`` #### `group name` `` for a command of a group),
with a table whose first column lists its options, short form first:
`` | `-o, --outdir` | … | ``. `-h, --help` and `--version` are left out.

## Commands

### `run` { #run }

Runs the pipeline with Nextflow, at plexembler's own version: `plexembler run
ARGS…` runs `nextflow run js2264/plexembler -r v<version> ARGS…`, and every
argument but its own options goes to Nextflow as it is: Nextflow's options
(`-profile`, `-resume`, `-c`, `-r`) and the pipeline's
[parameters](parameters.md) (`--input`, `--libraries`, `--outdir`).
plexembler brings Nextflow's launcher with it, PyPI's `nextflow`, which
fetches Nextflow at its first run ([installation](installation.md#with-uv)):
with Java, plexembler is all a machine needs to run the pipeline, but a
container engine.

```bash
plexembler run -profile docker \
    --input species.csv --libraries libraries.csv --outdir results
```

- **The pipeline, and its revision.** A release of plexembler (PyPI's, as
  `uvx plexembler` takes it) runs `js2264/plexembler` at its tag,
  `v<version>`: the package's version is the pipeline's. Installed from a folder that holds the
  pipeline (a clone, by `uv sync` or `pip install -e .`), it runs that folder
  as it is; installed from the git repository by pip or uv, that repository at
  the commit installed. `-r` runs another revision of the repository,
  `--pipeline` another pipeline.
- **Nextflow** is the one beside plexembler's Python, the launcher that uv
  and pip install with it (conda, its Nextflow), else the one on `PATH`:
  26.04.0 or newer, which needs Java 17 or newer, the machine's, or jdk4py's
  with the `java` extra (`plexembler[java]`), which plexembler gives it
  (`NXF_JAVA_HOME`, unless set). plexembler hands
  its process over to it, so that Nextflow's exit status and logs are the
  run's (`.nextflow.log` where it runs, `<outdir>/pipeline_info/`), and Ctrl-C
  stops Nextflow as it would without plexembler.
- **Its own options** are read word for word, wherever they are; every
  argument after `--` goes to Nextflow, so that `plexembler run -- --help`
  lists the pipeline's parameters, which `--help` alone does not.
- **No log of its own,** and none of the options of the commands that write
  outputs (`-o`, `--force`, `-p`, `-v`, `-q`): the run's outputs and log are
  Nextflow's, and a single-dash option is Nextflow's, as `-profile` is.

`--dry-run` prints the command:

```console
$ plexembler run --dry-run -profile docker --input species.csv --outdir results
/usr/local/bin/nextflow run js2264/plexembler -r v0.5.0 -profile docker --input species.csv --outdir results
```

| Option | Default | Description |
|---|---|---|
| `NEXTFLOW_ARGS` | | Nextflow's options and the pipeline's parameters, as `nextflow run` takes them. |
| `--pipeline` | the folder or the commit plexembler was installed from, else `js2264/plexembler` | The pipeline: a folder (a clone), run as it is, or a repository, which Nextflow pulls, run at `v<version>` unless `-r` names a revision. |
| `--dry-run` | off | Print the Nextflow command, and run nothing. |

### `rename` { #rename }

Names every contig after its species, `<species>_<contig>`: the name of every
contig the pipeline makes starts with its species (see
[concepts](concepts.md#species-prefixed-contigs)). A contig whose name already
starts with `<species>_` keeps it. Sequences are written 80 bases a line.

```bash
plexembler rename contigs.fa -p Scer -o Scer.contigs.fa.gz
```

It writes the renamed FASTA, the table of names beside it (`Scer.contigs.names.tsv`:
[format](formats.md#names-table)), and its log, `Scer.plexembler_<YYYYMMDDHHMMSS>.log`.

**A circle written twice.** An assembler can write a circular genome, a
mitochondrion or a plasmid, as two or more copies of itself joined end to end:
on some runs, Flye wrote the benchmark's 20,063-bp *N. glabratus*
mitochondrion as one 40,128-bp contig, which QUAST reads as a misassembly. A
contig that is such copies is cut to its first copy, before anything else sees
it, and the log says so: its copies, the unit's length and how alike they are.
A contig is `k` copies of a unit when its 21-mers, but the last copy's, are
found again one unit on (within as many bases as the copies may differ by),
at `--min-identity` or more (the share found is about the identity to the
21st power), and when it is a whole number of units long: a circle's copies
are, the last one closing on the first, and a tandem repeat of a linear
chromosome seldom is. The unit is `--min-unit` bases or more, and a contig that
is a tandem repeat of a shorter one throughout, a satellite, stays whole. With
`--assembly-info`, Flye's table of its contigs, a contig Flye says is linear
(`circ.` N), a tandem repeat such as the rDNA's, is never cut; its circular
ones (`circ.` Y, a doubled one with a `mult.` of 2 or more) and every contig of
an assembler without such a table (hifiasm) are judged by their sequence.

```bash
plexembler rename assembly.fasta -p Cgla -o Cgla.contigs.fa -a assembly_info.txt
```

| Option | Default | Description |
|---|---|---|
| `FASTA` | (required) | The contigs, as FASTA; gzipped or not. |
| `-p, --prefix` | (required) | The species' ID, which every new name starts with: a letter, then letters, digits and hyphens. It names the log. |
| `-o, --output` | (required) | The renamed contigs, as FASTA; gzipped when the name ends in `.gz`. |
| `-n, --names` | `<output>.names.tsv` | The table of new and original names; by default beside the output, its `.fa`/`.fasta`/`.fna` and `.gz` extensions replaced. |
| `-a, --assembly-info` | | The assembler's table of its contigs, Flye's `assembly_info.txt`: a contig it says is linear (`circ.` N) is never cut. |
| `--collapse/--no-collapse` | on | Cut a contig that is two or more copies of a unit, end to end (a circle its assembler went round twice), to its first copy. |
| `--min-unit` | `1000` | The shortest unit, in bases, that a contig is looked at as copies of. |
| `--min-identity` | `0.99` | The lowest identity between a contig's copies, from their 21-mers, at which it is cut. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `select` { #select }

Keeps one candidate of a step for a species, by the candidates' checks, and
says why. The assembly step's rules, in order, each breaking the ties of the
one before: the most single-copy complete BUSCOs (complete minus duplicated;
within `--busco-tolerance` points is a tie), the highest QV (Merqury; within
`--qv-tolerance`), the longest contig N50. A number one candidate lacks leaves
its rule out for all of them; `--keep` keeps a candidate whatever its numbers,
which is what the samplesheet's `assembler` column does.

The polishing step's candidates are the draft, first, then each polishing.
Where a polishing changed the draft, its `kmers` count the k-mers that reads
held out of the polishing lack: the draft's that it removed (fixed) and its own
(introduced). The polishing kept is the one that fixed the most more than it
introduced, if one did; otherwise the draft. Only the changed k-mers count, so
that a k-mer the held-out reads miss by chance, where no polishing touched the
draft, cannot decide. Without `kmers` for every polishing, one is kept when its
QV beats the draft's by more than `--qv-tolerance`.

The scaffolding step's candidates are genomes, each as [`finalize`](#finalize)
wrote it: YaHS's scaffolds, once the joins their pairs do not support are cut,
and the contigs as they are, which a species whose contigs already are its
chromosomes keeps. Its rules, in order:

1. no unsupported join left in it (the AGP's joins, scored by
   [`junctions`](#junctions)), unless every candidate has some;
2. the most chromosomes telomere to telomere ([`telomeres`](#telomeres)), each
   of whose joins is supported. A join too thin to judge cannot vouch for a
   chromosome, and two chromosomes that each kept one telomere, joined end to
   end, would count as one: on a real *S. pombe* assembly, chrI kept its left
   telomere alone and chrII its right, and YaHS's chrII+chrI would have won;
3. the number of its scaffolds of `--min-chromosome` bases or more nearest
   `--n-chromosomes`, the samplesheet's `n_chromosomes` (a rule left out
   without it);
4. the longest scaffold N50, the organelles left out.

A tie on every rule keeps the first candidate. Its sequence is not copied: the
pipeline finishes the kept candidate again as the species' genome. The log
warns when the kept genome's scaffolds of `--min-chromosome` bases or more are
not `--n-chromosomes`.

```bash
plexembler select candidates.tsv -p Scer -o Scer/
plexembler select scaffolds.tsv -s scaffold --n-chromosomes 16 -p Scer -o Scer/
```

`candidates.tsv` has a row per candidate: its name (`candidate`), its sequence
(`fasta`), and its BUSCO summary (`busco`: BUSCO's short summary, `.txt` or
`.json`, or compleasm's `summary.txt`), its Merqury QV (`qv`) and its gfastats
summary (`stats`), and, for a polishing, the k-mers it changed (`kmers`); a
scaffolding candidate, its genome's table of names (`names`), AGP (`agp`),
telomeres (`telomeres`) and the scaffolder's joins scored (`joins`), its
sequence left out. A check may be empty or `NA`, and a relative path is read
from the table's folder ([format](formats.md#candidates-table)).

It writes the kept sequence (`Scer.assembly.fa.gz`), the table of candidates
(`Scer.assembly.selection.tsv`: [format](formats.md#selection-table)), its
MultiQC table (`Scer.assembly_selection_mqc.tsv`) and its log.

| Option | Default | Description |
|---|---|---|
| `CANDIDATES` | (required) | The table of candidates. |
| `-s, --step` | `assembly` | The step whose candidates these are, which sets the rules. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs and the log. |
| `-o, --outdir` | (required) | The folder of the kept sequence, the table of candidates and the log. |
| `-k, --keep` | | A candidate to keep whatever its numbers: the samplesheet's choice. |
| `--busco-tolerance` | `0.5` | Single-copy BUSCOs within this many points of the best are a tie. |
| `--qv-tolerance` | `1.0` | QVs within this many units of the best are a tie; a polishing without k-mer counts must beat the draft's QV by more. |
| `--n-chromosomes` | | The scaffolding step: the species' chromosomes, as the samplesheet gives them; without it, the rule they set is left out. |
| `--min-chromosome` | `100000` | The scaffolding step: the shortest scaffold that counts as a chromosome's length, in bases. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `ani` { #ani }

The identity between the species of a pool, from skani's pairs
(`skani triangle --sparse`): a genome is named by its contigs' species. A pair
above `--warn-above` is too close for the pool's short reads to be split well
between its species, and is logged as a warning; a pair from `--genus-above`
is of the same genus, whose reads are split by identity as well as by
uniqueness (see [the plan](plan.md#m2-the-pool-split-v020)). skani reports no
pair below about 80 %: such a pair is `NA`, and distinct.

```bash
plexembler ani poolA.skani.tsv -p poolA -o poolA/ -s Scer -s Spar -s Kmar
```

It writes the matrix (`poolA.ani.tsv`), each pair with its aligned fractions
and verdict (`poolA.ani_pairs.tsv`: [format](formats.md#identity-pairs)), the
pairs for MultiQC (`poolA.ani_mqc.tsv`) and its log.

| Option | Default | Description |
|---|---|---|
| `SKANI` | (required) | skani's pairs, `skani triangle --sparse`. |
| `-p, --prefix` | (required) | The pool's ID, which names the outputs and the log. |
| `-o, --outdir` | (required) | The folder of the matrix, the pairs and the log. |
| `-s, --species` | | A species of the pool, listed even when skani paired it with none; once per species. |
| `--warn-above` | `95.0` | The identity, in percent, above which a pair is too close: a warning. |
| `--genus-above` | `85.0` | The identity, in percent, from which a pair is of the same genus. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `split` { #split }

Splits a pooled library between the species of its pool, from its reads'
alignments to every species' contigs at once (bwa-mem2; `-5SP` for Hi-C), as
bwa-mem2 writes them: a pair's records together. A pair goes to a species when
both mates' primary alignments are in it, unique (`--min-mapq`) and
near-identical (`--min-identity`, one minus the edit distance over the
alignment's columns): a read of a region missing from its own species' contigs
aligns, unique, to a sister species' copy, and only its identity tells. A pair
no species gets is counted: ambiguous (between which species, from bwa-mem2's
alternative hits), divergent, between species, or unmapped.

Each library keeps `--holdout` of its pairs apart, by a hash of the read's
name: the k-mers the polishing's QV guard counts against. A Hi-C library loses
its duplicate pairs; its unique pairs between two contigs are counted, the
contig screen's Hi-C signal; and its pairs between species estimate the
random-ligation rate, epsilon: their share over 1 - the sum of the species'
squared shares.

```bash
samtools view -h poolA.wgs.bam | plexembler split - -p poolA -o split/ -l wgs -t wgs
```

It writes each species' pairs, `<species>.<library>_R1.fastq.gz` and `_R2`,
and those held out, `<species>.<library>.holdout_R1.fastq.gz` and `_R2`, the
reads as they were sequenced; for Hi-C, the contacts between contigs
(`poolA.hic.contacts.tsv`: `contig_a`, `contig_b`, `pairs`); the split's table (`poolA.wgs.split.tsv`: each species' pairs,
share, held out and duplicates), its numbers (`poolA.wgs.split.json`: with the
ambiguous pairs of each pair of species, the pairs between species, and
epsilon), its MultiQC table and its log.

An RNA-seq library (`-t rnaseq`) is aligned by STAR to the pool's genomes,
whose sequences are each species' own: each species' pairs are written as the
alignments they are, `<species>.<library>.sam.gz`, its header holding that
species' sequences alone, ready to sort and count. STAR writes no alternative
hits: a multimapper's secondary records say between which species it is
ambiguous. RNA-seq keeps its duplicates and holds no pair out.

```bash
samtools view -h poolA.rna-ypd-1.bam | plexembler split - -p poolA -o split/ -l rna-ypd-1 -t rnaseq
```

`--write` says what is written of each species' pairs: `reads`, its FASTQ
files (WGS and Hi-C's default); `alignments`, its SAM, as for RNA-seq; or
`none`, the tables alone. On the pool's final genomes, the pipeline writes
each species' WGS alignments, its depth's track with no second alignment,
and Hi-C's tables alone. Only `reads` holds pairs out.

| Option | Default | Description |
|---|---|---|
| `SAM` | (required) | The alignments, SAM, gzipped or not; `-` for stdin. |
| `-p, --prefix` | (required) | The pool's ID, which names the tables and the log. |
| `-o, --outdir` | (required) | The folder of each species' FASTQ (or SAM) files, the tables and the log. |
| `-l, --library` | (required) | The library's ID, which names each species' FASTQ (or SAM) files. |
| `-t, --type` | (required) | The library's type: wgs; hic, which drops duplicates, counts the contacts between contigs and estimates epsilon; or rnaseq, STAR's alignments, written as each species' SAM. |
| `--min-mapq` | `20` | A mate's lowest mapping quality: below, it is ambiguous. |
| `--min-identity` | `0.98` | A mate's lowest identity to its contig: below, it is divergent, a read of another species. |
| `--holdout` | `0.1` | The share of the library's pairs kept apart, for the QV guard. |
| `--dedup/--no-dedup` | on | Drop a Hi-C library's duplicate pairs. |
| `--compress-level` | `1` | The gzip level of the FASTQ files. |
| `--write` | `alignments` for rnaseq, `reads` otherwise | What is written of each species' pairs: reads (FASTQ, holding pairs out), alignments (SAM of its own sequences) or none (the tables alone). |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `digest` { #digest }

Cuts a species' Hi-C reads at their ligation junctions, into single reads to
polish its contigs with when its pool has no WGS library (see
[the plan](plan.md#m2-the-pool-split-v020)). A junction is the filled-in end of
one restriction fragment ligated to another's: for two of the library's
enzymes (an enzyme with itself included), the first's site up to the far end
of its overhang, then the second's from the near end of it (DpnII's GATCGATC,
HinfI's GANTANTC; four for Arima's kit). Each read is cut where a junction's
first end stops, as hicstuff does, so that each piece keeps its half of the
site; the pieces shorter than `--min-piece` are dropped; and every piece is
written once, as a single read named `<read>_<mate>.<piece>`.

```bash
plexembler digest Scer.hic_R1.fastq.gz Scer.hic_R2.fastq.gz -e DpnII,HinfI -p Scer -o Scer/
```

It writes the pieces (`Scer.digested.fastq.gz`), the numbers (`Scer.digest.json`:
the reads with no junction, one, and two or more, the pieces kept and dropped),
their MultiQC table and its log.

| Option | Default | Description |
|---|---|---|
| `FASTQS` | (required) | The Hi-C reads, FASTQ, gzipped or not: the first and the second reads, or one of them. |
| `-e, --enzymes` | (required) | The library's restriction enzymes, comma-separated (`DpnII,HinfI`), or `arima`. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs and the log. |
| `-o, --outdir` | (required) | The folder of the pieces, their numbers and the log. |
| `--min-piece` | `40` | The shortest piece kept, in bases. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `screen` { #screen }

Keeps, moves or drops each contig of a pool, and names its organelles. A
species' nanopore run can hold another species' reads (bleed-through), which
assemble into contigs of the wrong species; the screen weighs three signals
for each contig: each species' nanopore depth on it (against that species'
depth on its own contigs, those its reads cover the most: a whole genome of
bleed-through, assembled, can outweigh a species' own), the share of it found
in another species' contigs at 99 % identity or more (and in a longer contig of
its own species at 90 %), and its Hi-C contacts with each species' contigs.

- `organelle`: `--organelle-depth` times its species' depth and under
  `--organelle-gc` GC: kept as `<species>_chrM` (`chrM2`, … for more);
- `drop`: most of it (`--duplicate-share`) found in another species' contigs, its own
  species' reads thin on it (under `--own-depth` of their depth), or that species' reads
  `--depth-ratio` times as deep on it, each against its own species' depth: that
  species' DNA, which it holds already. Or, for a species given `--haploid`,
  `--own-duplicate-share` of it found in a longer contig of its own, 90 %
  identical or more, and its own reads under `--own-duplicate-depth` of their
  depth: a stretch of the genome its contigs hold already, which the assembler
  wrote twice (a repeat of its graph, in a contig and alone), and to which the
  reads go less, as they go to the better copy. A diploid's such contigs are
  its haplotigs, and a hybrid's its other subgenome: the screen leaves them;
- `move`: its own species' reads under `--own-depth` of their depth, another
  species' at `--other-depth` of theirs; or its own species' reads under
  `--hic-own-depth` and its Hi-C contacts with another species over
  `--hic-ratio` times its own species' (and `--min-contacts` of them): renamed
  after the species it goes to, its name kept (`Cgla_Scer_contig_5`). Hi-C alone
  moves no contig its own reads cover well: a species of one contig has no
  contacts of its own, and random ligation gives every contig some with the
  others;
- `keep`: the others.

```bash
plexembler screen poolA.fa.gz -r Scer=Scer.paf -r Kmar=Kmar.paf -i poolA.self.paf \
    -c poolA.hic.contacts.tsv -p poolA -o screen/
```

It writes each species' screened contigs (`<species>.screened.fa.gz`), the
verdicts (`poolA.screen.tsv`: each contig's length, GC, depth of each
species' reads, share found in each species' contigs (in its own species',
the share in its longer contigs), contacts with each species, verdict, new
name and reason), their MultiQC table and its log.

| Option | Default | Description |
|---|---|---|
| `CONTIGS` | (required) | Every species' contigs of the pool, named `<species>_<contig>`, FASTA. |
| `-r, --reads` | (required) | A species' nanopore reads aligned to the pool's contigs, `SPECIES=PAF`; once per species. |
| `-i, --identity` | | The pool's contigs aligned to each other (`minimap2 -x asm10 -X`), PAF. |
| `-c, --contacts` | | A Hi-C library's contacts between contigs ([`plexembler split`](#split)); once per library. |
| `-p, --prefix` | (required) | The pool's ID, which names the table and the log. |
| `-o, --outdir` | (required) | The folder of each species' screened contigs, the table and the log. |
| `--organelle-depth` | `2.0` | An organelle's depth, in times its species' contigs'. |
| `--organelle-gc` | `0.3` | An organelle's highest GC share. |
| `--duplicate-share` | `0.9` | The share of a contig found in another species' contigs that makes it theirs. |
| `--own-depth` | `0.2` | Its own species' reads' depth, in times their usual depth, under which they are thin on it. |
| `--other-depth` | `0.5` | Another species' reads' depth, in times their usual depth, at which they cover it. |
| `--hic-ratio` | `2.0` | How many times its Hi-C contacts with another species outnumber its own species'. |
| `--min-contacts` | `20` | The fewest Hi-C contacts with another species that move a contig. |
| `--hic-own-depth` | `0.5` | Its own species' depth on a contig, as a share of their depth, under which Hi-C contacts can move it. |
| `--depth-ratio` | `2.0` | Another species' depth on a duplicate, over its own species', each against their depth, from which the duplicate goes. |
| `--haploid` | | A haploid species of the pool, whose contigs another of its contigs holds already go (`--own-duplicate-share`); once per species. |
| `--own-duplicate-share` | `0.5` | The share of a contig found in a longer contig of its own species, 90 % identical or more, from which it is a duplicate of it. |
| `--own-duplicate-depth` | `0.75` | Its own species' depth on a duplicate of one of its contigs, as a share of their depth, under which it goes. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `finalize` { #finalize }

Names a species' scaffolds, as its genome is read: its chromosomes, longest
first (`<species>_chr01`, …), the `--n-chromosomes` longest scaffolds, or every
scaffold of `--min-chromosome` bases or more; its mitochondrion,
`<species>_chrM`, a scaffold made of the contig screen's `<species>_chrM`
alone (found through the AGP when the scaffolder renamed it); and the others,
longest first, `<species>_unplaced_01`, ….

```bash
plexembler finalize yahs_scaffolds_final.fa -a yahs_scaffolds_final.agp -p Scer -n 16 -o Scer/
```

It writes the genome (`Scer.fa.gz`), its sizes (`Scer.chrom.sizes`), the table
of names (`Scer.names.tsv`: `name`, `original_name`, `length_bp` and `role`,
chromosome, organelle or unplaced), the AGP with the new names (`Scer.agp`)
and its log.

With `--cut`, the table of the scaffolder's joins that
[`junctions --contigs`](#junctions) scored, it first cuts each join that table
finds `unsupported`: the scaffold's two sides become two scaffolds,
`scaffold_1.1` and `scaffold_1.2` (and so on, for more cuts in one scaffold),
the gap between them dropped, and are named as any other. The log gives each
cut, its pairs across and those expected. A `thin` join is kept.

```bash
plexembler finalize yahs_scaffolds_final.fa -a yahs_scaffolds_final.agp --cut Scer.junctions.tsv -p Scer -n 16 -o Scer/
```

| Option | Default | Description |
|---|---|---|
| `FASTA` | (required) | The scaffolds, FASTA, gzipped or not. |
| `-p, --prefix` | (required) | The species' ID, which starts every name and names the outputs. |
| `-o, --outdir` | (required) | The folder of the genome, its sizes, names, AGP and the log. |
| `-a, --agp` | | The scaffolder's AGP, written again with the new names. |
| `-n, --n-chromosomes` | | The species' number of nuclear chromosomes: its longest scaffolds, named chromosomes. |
| `--min-chromosome` | `100000` | Without `--n-chromosomes`, the shortest scaffold named a chromosome, in bases. |
| `--cut` | | The table of the scaffolder's joins from `plexembler junctions --contigs`: each it finds unsupported is cut first, its two sides two scaffolds (needs `--agp`). |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `agp` { #agp }

Writes a scaffolder's layout of a species' contigs as an AGP, and its
scaffolds, checked against the contigs. The layout is instaGRAAL's
`info_frags.txt` (its `final_info_frags.txt`), until instaGRAAL writes an AGP
of its own: a `>` line per new scaffold, then a row per restriction fragment
(its contig, its ID, its orientation, 1 or -1, and its start and end in the
contig, 0-based, the end excluded, as instaGRAAL takes them). The fragments of
one contig that follow each other along it, the same way round, are one
component of the AGP, and `--gap` bases of `N` join two components. Or the
layout is an AGP already: YaHS's, or one curated in PretextView or Juicebox.

The layout is checked against the contigs: each component's contig among
them, its part within the contig, no part of a contig in two components, and
each scaffold's lines one after the other, a component as long as its part. A
part of a contig the layout leaves out (instaGRAAL drops the fragments it
cannot place) is a sequence of its own at the end, `unplaced_<n>`, which the
log counts: no base of the contigs is lost.

```bash
plexembler agp final_info_frags.txt -c Scer.contigs.fa.gz -p Scer -o Scer/instagraal/
```

It writes `Scer.agp`, and `Scer.fa.gz`, the scaffolds it lays out, which
[`finalize`](#finalize) takes as they are, with that AGP; and its log.

| Option | Default | Description |
|---|---|---|
| `LAYOUT` | (required) | instaGRAAL's info_frags.txt, or an AGP. |
| `-c, --contigs` | (required) | The contigs the layout lays out, plain or gzipped FASTA. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the AGP, the scaffolds and the log. |
| `--gap` | `100` | instaGRAAL's layout: the gap between two components, in bases. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `junctions` { #junctions }

Scores each join of a genome's scaffolds by its Hi-C pairs: the species'
contact decay P(s), from the pairs whose mates lie in one contig, where no join
can mislead it; for each join, the pairs across it, a mate within `--window`
bases on each side, against those the decay expects there. A join is
`supported` at `--min-ratio` of them or more, `unsupported` below (a misjoin,
likely: the log warns of each), `thin` when the decay expects too few pairs to
judge it (`--min-expected`).

Both counts leave out the positions the pairs cannot be trusted on: each side
of a join is cut into bins of 1 kb, and a bin counts when its mates' coverage
is half to twice the genome's mean. A contig often ends in a repeat: where its
copies all assembled, no mate maps there uniquely, and a true join would look
unsupported; where the assembly collapsed them, or misses a copy, another
copy's reads map there, and their contacts can make a misjoin look supported,
which is how a scaffolder makes one. A join with no such bin on a side is
`thin`, unless another orientation of its contigs judges it (below).

Each of the join's two contigs at least two windows long is also tried the
other way round: its far end's window, counted as though it lay at the join.
A join is `unsupported` too when one of the other orientations (the left
contig reversed, the right, or both) fits its pairs twice as well, its own
ratio twice the join's. A contig laid the wrong way round has pairs across
the join from its far end, as far away as the contig is long. When the
repeats at its ends leave only the window's far bins to count, those pairs
can reach a fifth of the pairs expected and pass `--min-ratio`; reversed, the
contig fits its pairs as a true join does. A contig shorter than two windows
is not tried reversed.

A join too thin to judge as laid, its window at the join all repeat, is
`unsupported` all the same when another orientation was judged, each contig
it reverses five windows long or more, and fits its pairs at twice
`--min-ratio` or more: a contig that long, laid rightly, keeps its far end's
pairs to those of its place (at five windows, a fit of 0.16 in a decay as slow
as 1/s), and laid the wrong way round brings them to the join (a fit above 1).
A shorter contig's far end lies too near the join to tell, and its join stays
`thin`.

With `--telomeres`, the contigs' telomeres ([`telomeres`](#telomeres)'
table), a join between two contig ends that each hold a telomere is
`unsupported` whatever its pairs: it joins two chromosome ends. Near a
chromosome's end, its subtelomere shared with other chromosomes, the coverage
rule trusts few bins, and a join of two whole chromosomes end to end expects
next to no pairs: it is `thin`. On a real pool, YaHS joined *S. pombe*'s chrI
to its chrII so, and *S. cerevisiae*'s chrIX to its chrI, drawn by the
contacts the Rabl configuration makes between telomeres, and the genomes kept
both ([runs on real data](real-runs.md)). A telomere counts at a contig's end
the join meets: its start when it is laid reversed, and none when the AGP
takes a part of the contig that stops short of that end. A telomere on one
side alone does not decide: a contig can end at a telomeric tract inside a
chromosome, as between subtelomeric Y′ elements.

With `--centromeres`, the scaffolds' centromeres ([`centromeres`](#centromeres)'
table, on the same pairs and AGP), a scaffold that holds two centromeres is
two chromosomes joined, and the join between its two likeliest their fusion
is `unsupported`, unless one there already is. A join with a telomere on
either side, two chromosome ends joined, comes first; then the odds of its
pairs across, Poisson, for a fusion (a fifth of the pairs expected) against
within a chromosome (all of them): a judged join far short of its pairs first,
one that holds them last, and a thin join, whose few pairs tell little either
way, between them. On the real pool, YaHS's two fusions were thin, at
chromosome ends where the coverage rule trusts next to no bin; the joins
inside a chromosome arm see about as many pairs as expected. It needs no
telomere: a fusion whose ends were not assembled to their telomeres is cut
too. A join between the two already unsupported is cut whichever it is: the
centromeres then end up apart, though a fusion beside it would stay.

```bash
plexembler junctions Scer.pairs.gz -a Scer.agp -p Scer -o Scer/
```

The pairs are the species' deduplicated pairs on its genome (4DN pairs,
pairtools'), and the AGP the genome's, in the same names
([`finalize`](#finalize)'s). Or, with `--contigs`, its pairs on the contigs the
scaffolder laid out, and the scaffolder's AGP: each mate is placed on its
scaffold through the AGP (a contig broken into pieces, or reversed, included),
which scores the scaffolder's joins before the genome is written, so that
[`finalize --cut`](#finalize) can cut those the pairs do not support. A mate
on a part of a contig the AGP leaves out is dropped. It writes the table of joins
(`Scer.junctions.tsv`: `scaffold`, `position`, the last base of the join's left
contig, `left_contig`, `right_contig`, `observed`, `expected`, `ratio`,
`verdict`, `left_seen` and `right_seen`, the share of each side's window
whose pairs count, and `flip` and `flip_ratio`, the other orientation that
fits the pairs best, `left`, `right` or `both` for the contig reversed, and
its ratio, `NA` when neither contig is two windows long, `left_telomere`
and `right_telomere`, the telomere at the join on each side, in bases, 0 for
none, `NA` without `--telomeres`, and `centromeres`, `between` for a join
between a scaffold's two centromeres, `cut` for the one judged by them, `no`
otherwise, `NA` without `--centromeres`), its MultiQC table and its log.

| Option | Default | Description |
|---|---|---|
| `PAIRS` | (required) | The species' pairs on its genome, 4DN pairs, gzipped or not. |
| `-a, --agp` | (required) | The genome's AGP, in the names of the pairs' chromosomes. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the table of joins, its MultiQC table and the log. |
| `-w, --window` | `20000` | How far from a join, on each side, a pair's mates may lie, in bases. |
| `--min-ratio` | `0.2` | The pairs across a join over those expected, below which it is unsupported. |
| `--min-expected` | `10.0` | The pairs a join is expected to have, below which it is too thin to judge. |
| `--contigs` | off | The pairs are on the AGP's contigs: each mate is placed on its scaffold through the AGP (a scaffolder's joins, before the genome is written). |
| `-t, --telomeres` | | The AGP's contigs' telomeres (plexembler telomeres' table): a join between two contig ends that each hold a telomere joins two chromosome ends, and is unsupported whatever its pairs. |
| `-c, --centromeres` | | The scaffolds' centromeres (plexembler centromeres' table, on the same pairs and AGP): a scaffold holding two is two chromosomes joined, and the join between them likeliest their fusion is unsupported. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `telomeres` { #telomeres }

Finds a species' telomeric repeat in a FASTA, its contigs or its genome, and
its tracts: at each sequence's ends, and inside it.

- **The repeat** is given (`--repeat`, the samplesheet's `telomere_repeat`),
  or chosen among `tidk explore`'s candidates (`--explore`, its first 50) and
  a few known ones, TTAGGG, TTTAGGG, TTAGG, budding yeast's TGTGGG and
  fission yeast's GGTTACA: the one whose tracts sit at the most sequence
  ends, pointing outwards (below), at least 2 and three times as many as
  point inwards. A repeat of the sequences' ends that is no telomere, a
  satellite or a subtelomeric array, points both ways, and tidk often ranks
  one first: on the benchmark's references, `AATAGAT` for *S. paradoxus*, its
  telomere's `ACACCCACACCC` second; on the medium set's *S. cerevisiae*
  contigs, `AAATAAT`, then `ACACCACACCC`. And tidk counts exact runs of a
  unit, which an irregular telomere has few of: on nanopore reads' ends of
  *S. pombe*, its units ranked 180th and lower. Without `--repeat` or
  `--explore`, the known repeats alone are tried; with a
  `telomere_repeat.tsv` that chose none, none is looked for. When no
  candidate fits, the sequences have no telomeres, and the log warns.
- **A tract** is scored on the repeat's 3-mers, those of every rotation of its
  unit: each position whose 3-mer is one of them adds 1, any other takes 1.5
  away, and a tract is a stretch of the best score that holds 60 % of the
  repeat's 3-mers or more (a run of G alone is no telomere). An irregular
  repeat keeps its tracts whole: budding yeast's TG1-3, fission yeast's
  GGTTACA(C)G1-8. A count of one exact unit, as `tidk search` makes, finds a
  few units in a 300-bp telomere of *S. cerevisiae*, and as many in the tracts
  between its subtelomeric Y′ elements.
- **Its orientation.** A telomere's G-rich strand runs 5′ to 3′ to its
  chromosome's end, so that a sequence starts with the repeat's C-rich strand
  and ends with its G-rich one, whichever strand it was assembled on. A tract
  at an end the other way round is no telomere: on nanopore reads of
  *S. cerevisiae* and *S. pombe*, 447 and 156 read ends carry a tract that
  points outwards, 4 and 0 one that points inwards.
- **At each end**, the best tract that starts within `--cap` bases of it (an
  assembly's ragged end) and is `--min-length` long or more. A sequence with
  one at both ends is telomere to telomere.
- **Inside**, every other tract `--min-length` long or more: the interstitial
  telomeric sequences yeasts hold between their subtelomeric repeats, as long
  as a telomere (up to 323 bases in *S. paradoxus*' reference), which is why a
  tract counts as a telomere only at an end. A G-rich tract followed within
  1 kb by a C-rich one is two chromosome ends joined, which the log warns of.

```bash
tidk explore --minimum 5 --maximum 12 --threshold 5 Scer.fa.gz > Scer.tidk.explore.tsv
plexembler telomeres Scer.fa.gz -e Scer.tidk.explore.tsv -p Scer -o Scer/
plexembler telomeres Scer.genome.fa.gz -e Scer/Scer.telomere_repeat.tsv -p Scer -o Scer/genome/
```

It writes `Scer.telomeres.tsv`, a row per sequence (`sequence`, `length_bp`,
`left_bp` and `right_bp`, its telomeres' lengths at its start and at its end,
0 for none, `telomeres`, `both`, `left`, `right` or `none`, `internal`, its
internal tracts, and `fusions`, its pairs of ends joined), which
[`junctions --telomeres`](#junctions) reads; `Scer.telomeres.bed`, every
tract (`telomere_start`, `telomere_end`, `telomere_internal`,
`telomere_fusion`; its strand `+` where it reads as the repeat's G-rich
strand); `Scer.telomere_repeat.tsv`, the candidates, the ends where each
points outwards and inwards and the one chosen, which `--explore` reads again
to take that repeat; its MultiQC table and its log.

| Option | Default | Description |
|---|---|---|
| `FASTA` | (required) | The sequences, plain or gzipped. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the tables, the tracts' BED and the log. |
| `-r, --repeat` | | The species' telomeric repeat, its unit (TTAGGG): the samplesheet's telomere_repeat. |
| `-e, --explore` | | tidk explore's table: its candidate repeats, tried with a few known ones, the one whose tracts point outwards at the most sequence ends chosen. Or a telomere_repeat.tsv of plexembler telomeres, whose chosen repeat is taken. |
| `--min-length` | `50` | The shortest tract of the repeat, in bases. |
| `--cap` | `100` | How far from a sequence's end its telomere may start, in bases (a ragged end). |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `centromeres` { #centromeres }

Finds each chromosome's centromere from its Hi-C contacts with the other
chromosomes. In a yeast's nucleus the centromeres cluster at the spindle pole
body, the chromosome arms trailing away from it (the Rabl configuration): a
chromosome's centromere contacts the others' centromeres more than any other
part of it does, and the contacts between two chromosomes peak where their
centromeres lie (Duan et al. 2010; Marie-Nelly et al. 2014; centurion,
Varoquaux et al. 2015).

- **The contacts between chromosomes**, in bins of `--resolution` (coarser
  when the genome would need more than 1,500), each over the count the two
  bins' coverage expects (their mates, within and between chromosomes, which
  their biases set), smoothed over the 3 × 3 bins around it. A bin with fewer
  pairs than a fifth of the median bin's is left out: a repeat, a gap.
- **The search**: each chromosome's centromere first where its contacts with
  the other chromosomes peak highest, then, until none moves, where its
  contacts with the bins around the others' centromeres are the highest. The
  bins within 30 kb, or a twentieth of the chromosome, of an end are not
  searched: the telomeres cluster too, and draw the search to them (on a map
  of *S. pombe*, chrI's and chrII's ends).
- **Each centromere's support**: `agree`, the share of the other chromosomes
  whose own contacts with it peak within two bins of their centromere;
  `enrichment`, the geometric mean, over the other centromeres, of its
  contacts with each over their median along its chromosome; its interval,
  the bins around its peak at half the peak's height above the median or
  more, across 100 kb at most of bins left out, and with those left out next
  to it. A regional centromere's repeats are a hole in the map, its contacts
  on either side of it: on *S. pombe*'s map, each interval holds the hole.
- **Against the map shuffled**: the search finds a cross of peaks in noise
  too, and agrees with itself there, the more readily the fewer the
  chromosomes. So it also runs on 39 copies of the map, the rows and the
  columns of each block between two chromosomes in a random order of their
  own, which keeps each block's contacts and scatters their peaks; the
  centromeres' mean enrichment must beat every copy's by 10 %. On simulated
  maps of two to four chromosomes without a Rabl configuration, none of 60
  was found any centromere; with a weak one (2 % of the pairs between
  chromosomes near both centromeres), 53 of 60 were, each within 15 kb.
- **The resolution**: the finest of `--resolution`, twice and five times it
  at which the mean `agree` reaches 0.5 and the enrichment beats the
  shuffles'. When none does, no centromere is found and the log says why: too
  few pairs, or cells out of the Rabl configuration. A centromere that half
  of the others do not agree with is `uncertain`.
- **A second centromere**: the highest peak 100 kb or more beyond the first's
  interval, above the median, over the first's height above it
  (`second_peak`). On a map of *S. cerevisiae*'s asynchronous cells
  (Lazar-Stefanita et al. 2017), 200,000 of its pairs, each normal
  chromosome's second peak reached 0.18 of its first at most (*S. pombe*'s,
  0.42 with 300,000 pairs), and each of 12 fusions of two of its chromosomes
  end to end, 0.79 or more: a chromosome whose second peak reaches 0.6 holds
  two centromeres, two chromosomes joined (`dicentric`), which the log warns
  of, and [`junctions --centromeres`](#junctions) cuts the join between
  them likeliest their fusion.

On those maps, at 10 kb, it found all 16 of *S. cerevisiae*'s centromeres,
each within 9 kb of its reference position and inside its interval, with 2
million pairs or 200,000, in growing and in quiescent cells; and *S. pombe*'s
three, each interval holding its centromere, with 2 million or 300,000.

```bash
plexembler centromeres Scer.pairs.gz -n Scer.names.tsv -p Scer -o Scer/
plexembler centromeres Scer.contigs.pairs.gz -a Scer.yahs.agp -p Scer -o Scer/yahs/
```

The pairs are the species' deduplicated pairs on its genome (4DN pairs,
pairtools'), the chromosomes those of its table of names (`--names`,
[`finalize`](#finalize)'s), else each sequence of `--min-length` bases or
more. Or, with `--agp`, its pairs on the contigs a scaffolder laid out, each
mate placed on its scaffold through the AGP, as [`junctions
--contigs`](#junctions) places them, and the scaffolds searched. It writes
`Scer.centromeres.tsv`, a row per chromosome searched (`sequence`,
`length_bp`, `start` and `end`, its centromere's interval, 0-based and
half-open, `position`, its peak, `resolution_bp`, `agree`, `enrichment`,
`second_peak` and `second_position`, `verdict`: `centromere`, `dicentric` or
`uncertain`; or, when none was found, `none`, its other columns `NA`), which
[`junctions --centromeres`](#junctions) reads;
`Scer.centromeres.bed`, each centromere but the uncertain ones (and a
dicentric chromosome's second, `centromere_second`), a track of the
browser's; and its log.

| Option | Default | Description |
|---|---|---|
| `PAIRS` | (required) | The species' pairs, 4DN pairs, gzipped or not: on its genome, or with --agp on the AGP's contigs. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the table of centromeres, its BED and the log. |
| `-a, --agp` | | The pairs are on this AGP's contigs: each mate is placed on its scaffold through it, and the scaffolds are searched (a scaffolder's, before the genome is written). |
| `-n, --names` | | The genome's table of names (plexembler finalize's): its chromosomes are searched. |
| `--min-length` | `100000` | Without --names, the shortest sequence searched, in bases. |
| `-r, --resolution` | `10000` | The finest bins, in bases: coarser ones (2 and 5 times) are tried when its centromeres do not agree, and a large genome is binned coarser. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `ploidy` { #ploidy }

Weighs a species' ploidy, heterozygosity and aneuploidy, from its reads on its
genome, three ways:

- **Copies, from depth** (`--depth SOURCE=FILE`, a library's each): mosdepth's
  mean depth in windows of the genome (`mosdepth --by`, its
  `regions.bed.gz`). A sequence's depth is the median of its windows'; its
  copies, the species' ploidy times its depth over the median of every
  chromosome's windows. A chromosome of 5 windows or more whose copies round to
  another number than the ploidy is `gain` or `loss` when every library says
  so, `uncertain` when they disagree, `none` otherwise; a mitochondrion's copies
  are per cell, as a chromosome's.
- **The allele balance** (`--calls SOURCE=VCF`, a caller's each): each
  heterozygous site's second allele's share of its reads, from its `AD`
  (summed over the VCF's samples), on the chromosomes. A single-base site that
  passed its filters is heterozygous with 10 reads or more on its two main
  alleles, 3 or more and a tenth on its second; a site deeper than 2.5 times
  the median one's, a collapsed repeat, is left out. As nQuire weighs it (Weiß
  et al. 2018), the balance tells the ploidy: around 1/2 for a diploid, 1/3
  for a triploid, 1/4 and 1/2 for a tetraploid. The sites' reads are fitted,
  for each ploidy, 2, 3 and 4, by a mixture of binomials at its fractions,
  folded at a half, and a uniform share of noise, by EM; the ploidy of the
  smallest BIC wins. On simulated sites of 15 to 40 reads, it told each of the
  three apart; a tetraploid whose sites all sit at a half (AABB) looks
  diploid. Fewer than 50 heterozygous sites, or fewer than 0.1 per kb of the
  chromosomes, says `1`: haploid, or homozygous, which the balance cannot tell
  apart.
- **Smudgeplot** (`--smudgeplot`): its report's smudge holding the most pairs
  of k-mers one base apart, from the WGS reads: `AB` a diploid's, `AAB` a
  triploid's, `AAAB` or `AABB` a tetraploid's.

The copies are counted with `--ploidy`, the samplesheet's, or else with the
callers' most frequent ploidy, or else 1; the log warns of an estimate other
than `--ploidy`, and of each chromosome gained or lost (a homozygous species of
a ploidy of 2 or more is said, not warned of).

```bash
plexembler ploidy Scer.names.tsv -p Scer -o Scer/ \
    -d ont=Scer.ont.regions.bed.gz -d wgs=Scer.wgs.regions.bed.gz \
    -c ont=Scer.ont.vcf.gz -c wgs=Scer.wgs.vcf.gz \
    -s Scer.smudge_report.tsv --ploidy 2
```

The names are [`finalize`](#finalize)'s table: its chromosomes and organelles.
It writes `Scer.ploidy.tsv`, a row per chromosome and organelle (`sequence`,
`role`, `length_bp`; by library `depth_<source>` and `copies_<source>`; by
caller `heterozygous_<source>`, `per_kb_<source>` and `balance_<source>`, the
median balance of its heterozygous sites; `aneuploidy`);
`Scer.allele_balance.tsv`, the heterozygous sites by caller in bins of 0.02 of
their balance, from 0 to 0.5; `Scer.ploidy.json`, each verdict and its
evidence (each caller's sites, per kb, ploidy and each fit's log-likelihood,
BIC and noise; Smudgeplot's smudge and its share; the chromosomes gained or
lost; the organelles' copies), which [`report`](#report) reads;
`Scer.ploidy_mqc.tsv`, its row of MultiQC's table; and its log.

| Option | Default | Description |
|---|---|---|
| `NAMES` | (required) | The genome's table of names (plexembler finalize's): its chromosomes and organelles. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the tables, the verdicts' JSON and the log. |
| `-d, --depth` | | A library's depth in windows of the genome, SOURCE=FILE (mosdepth --by's regions.bed.gz): each sequence's copies. |
| `-c, --calls` | | A caller's variants on the genome, SOURCE=VCF, each sample's AD in it (Clair3's, bcftools'): the heterozygous sites' allele balance. |
| `-s, --smudgeplot` | | Smudgeplot's report (smudge_report.tsv): the smudge holding the most k-mer pairs. |
| `--ploidy` | | The species' ploidy, the samplesheet's: the copies are counted with it, and each estimate is checked against it. Without it, the allele balance's. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `genes` { #genes }

Names a species' gene models and writes its annotation. It reads a predictor's
models, GTF (BRAKER's) or GFF3 (AUGUSTUS's), and names the genes in the
genome's order, `<species>_000010`, `<species>_000020`, … (a step of 10, room
for genes found later), their transcripts `<species>_000010-T1`, …. The stop
codon goes in the CDS.

```bash
plexembler genes Scer.softmasked.fa.gz braker.gtf -p Scer -o Scer/ -g 1 -s BRAKER3
```

It writes the annotation as GFF3 and GTF (`Scer.gff3.gz`, `Scer.gtf.gz`: each
gene, transcript, exon and CDS), the proteins (`Scer.proteins.faa.gz`),
translated with the species' genetic code, any of NCBI's translation tables,
and the CDS (`Scer.cds.fna.gz`); a
table of the genes (`Scer.genes.tsv`: `gene`, `transcripts`, `chromosome`,
`start`, `end`, `strand`, `exons`, `protein_length` and `original_name`), its
MultiQC table and its log. A protein with a stop codon inside is warned about:
the genetic code may be wrong.

| Option | Default | Description |
|---|---|---|
| `GENOME` | (required) | The genome the models lie on, FASTA, gzipped or not. |
| `MODELS` | (required) | The gene models, GTF or GFF3. |
| `-p, --prefix` | (required) | The species' ID, which starts every gene's name and names the outputs. |
| `-o, --outdir` | (required) | The folder of the annotation and the log. |
| `-g, --genetic-code` | `1` | NCBI's translation table of the species' genes, any of them: 12 for the CUG-Ser clade, 26 for CUG-Ala. |
| `-s, --source` | `plexembler` | The GFF3 and GTF files' second column: what predicted the genes. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `code` { #code }

Names NCBI's translation table that a species' genetic code fits, as Codetta
(Shulgina and Eddy 2021) inferred it from its genome: for each table, the
codons Codetta gave an amino acid that the table translates otherwise (a stop
included); the table with the fewest, on a tie the one given if it is among
them, else the lowest number (1 before 11, whose amino acids are the same).
The pipeline runs Codetta with `--codetta_db` and translates a species' genes
with the table it names when the samplesheet's `genetic_code` is `NA`.

```bash
plexembler code Scer.codetta.genetic_code.out -p Scer -o Scer/ -g 1
```

It writes `Scer.genetic_code.tsv` ([format](formats.md#genetic-code)): the
inference, the table, its disagreements, the code given and the verdict:
`inferred` (none given), `agrees` or `differs`. When they differ, the log
warns, and the code given is kept.

| Option | Default | Description |
|---|---|---|
| `CODETTA` | (required) | Codetta's output (`--inference_output`), whose last lines are its inference. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the table and the log. |
| `-g, --genetic-code` | | The genetic code the samplesheet gives, checked against the inference. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `functions` { #functions }

Gathers each gene's functions from eggNOG-mapper's annotations (names, COG
categories, GO terms, EC numbers, KEGG orthologues, Pfam domains) and
InterProScan's matches (InterPro's entries, their GO terms, Pfam's
accessions), either or both, a row per gene: its proteins' findings together.

```bash
plexembler functions -e Scer.emapper.annotations -i Scer.tsv -p Scer -o Scer/
```

It writes `Scer.functions.tsv` ([format](formats.md#functions-table)) and its
log.

| Option | Default | Description |
|---|---|---|
| `-e, --eggnog` | | eggNOG-mapper's annotations (`.emapper.annotations`). |
| `-i, --interproscan` | | InterProScan's table (TSV). |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the table of functions and the log. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `mito` { #mito }

Writes the genes MFannot found on a species' mitochondrion, with the yeast
mitochondrial code (table 3), from its masterfile: each gene with its exons,
named after MFannot's (`cox1`, `rns`, `trnA(ugc)`) and prefixed with the
species, `Scer_mt_cox1`.

```bash
plexembler mito Scer.mfannot.new -p Scer -o Scer/
```

It writes `Scer.mito.gff3` and `Scer.mito.tsv`
([format](formats.md#mito-table)) and its log.

| Option | Default | Description |
|---|---|---|
| `MASTERFILE` | (required) | MFannot's masterfile (`-o`): the sequence, its features' ends as comments. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs and starts every gene's name. |
| `-o, --outdir` | (required) | The folder of the GFF3, the table of genes and the log. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `expression` { #expression }

Writes a species' expression tables from featureCounts' table of its read
pairs of each pooled RNA-seq library ([`split --type rnaseq`](#split) gave it
its own pairs alone): the counts, genes × libraries, after each gene's length
(its exons', without overlaps, as featureCounts measures it); and the TPM,
within the species: each gene's pairs over its length, as a share of the
library's sum, times a million.

With `--salmon`, each library's Salmon folder, its TPM is Salmon's instead.
Salmon quantifies the pooled library against its pool's transcripts, every
species' genome as decoy (the pipeline's `SALMON_QUANT`), and shares by its
EM a read that two species' genes could both explain, where the split leaves
that read out. Each gene's TPM is its gene-level TPM (`quant.genes.sf`), as a
share of its species' genes', times a million. And each gene's share of the
reads it could explain that another species' transcripts could explain too is
written, from Salmon's equivalence classes (`aux_info/eq_classes.txt`, gzipped
or not, from `--dumpEq`): a gene of the pair of a genus, its ortholog's reads
mixed with its own, shares more of them. A transcript's species is its name's
first word (`<species>_<gene>-T<n>`, as [`genes`](#genes) names them), and its
gene, its name before `-T<n>`. A library without a folder keeps the counts' TPM;
a folder of a library none of the species' pairs are in (no column of the
counts) is left out, with a warning.

```bash
plexembler expression Scer.featureCounts.tsv -p Scer -o Scer/ -l rna-ypd-1=YPD_1 -l rna-gal-1=GAL_1
plexembler expression Scer.featureCounts.tsv -p Scer -o Scer/ -l rna-ypd-1=YPD_1 -s rna-ypd-1=salmon/rna-ypd-1
```

It writes `Scer.counts.tsv` (`gene`, `length_bp`, a column per library) and
`Scer.tpm.tsv` (`gene`, a column per library), each library's column named by
`--label`, `<condition>_<replicate>` in the pipeline; with `--salmon`,
`Scer.ambiguous.tsv` (`gene`, a column per library, `NA` for a gene no read
was compatible with, or a library without a folder); its MultiQC table (each
library's pairs on genes and genes detected) and its log.

| Option | Default | Description |
|---|---|---|
| `COUNTS` | (required) | featureCounts' table, a column per library's BAM (`<species>.<library>.bam`). |
| `-p, --prefix` | (required) | The species' ID, which starts its alignments' names and names the outputs. |
| `-o, --outdir` | (required) | The folder of the tables and the log. |
| `-l, --label` | | A library's column name, LIBRARY=LABEL (rna-ypd-1=YPD_1); the library's ID otherwise. |
| `--min-count` | `10` | The fewest pairs that make a gene detected, in MultiQC's table. |
| `-s, --salmon` | | A library's Salmon folder, LIBRARY=FOLDER (quant.genes.sf, aux_info/eq_classes.txt): its TPM, Salmon's, and each gene's reads shared with another species. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `closest` { #closest }

Names a species' closest known genome from `sourmash gather`'s matches of its
genome in a database of genomes (sourmash's prepared databases of NCBI's
genomes: [usage](usage.md#the-closest-known-genome)), best first, each with
its lineage when `sourmash tax annotate` wrote the database's taxonomy in (its
`lineage` column). Then downloads the first match's sequence from
[NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/),
by the assembly accession its name starts with (`GCA_000146045.2 Saccharomyces
cerevisiae S288C`): the reference of the species' [`dotplot`](#dotplot).

The download is the command's only use of the network, and it never fails the
command: without network, for an accession NCBI does not know, or a match
whose name has no accession, it warns, writes the table without the sequence
and ends without an error. The species then has no dotplot.

```bash
sourmash tax annotate -g Scer.gather.csv.gz -t ncbi-eukaryotes.2025.01.lineages.csv -o .
plexembler closest Scer.gather.with-lineages.csv -p Scer -o Scer/
```

It writes the matches (`Scer.closest.tsv`: [format](formats.md#closest-genomes)),
the first one's sequence when it was downloaded (`Scer.closest.fa.gz`, NCBI's
FASTA, gzipped), MultiQC's table (`Scer.closest_mqc.tsv`) and its log. An empty
gather file (`sourmash gather --create-empty-results`) is no match: the table
has its header alone.

| Option | Default | Description |
|---|---|---|
| `GATHER` | (required) | sourmash gather's matches (CSV, gzipped or not), annotated with their lineages by `sourmash tax annotate` or not. |
| `-p, --prefix` | (required) | The species' ID, which names the outputs. |
| `-o, --outdir` | (required) | The folder of the table, the closest genome's sequence, MultiQC's table and the log. |
| `-n, --top` | `5` | How many matches the table keeps, best first. |
| `--download/--no-download` | `--download` | Download the closest genome's sequence from NCBI, for the dotplot. |
| `--timeout` | `60.0` | How long to wait for NCBI at each step of the download, in seconds. |
| `--attempts` | `3` | How many times to try NCBI when it cannot be reached or is busy. |
| `--api` | `https://api.ncbi.nlm.nih.gov/datasets/v2` | NCBI Datasets' API, which the sequence is downloaded from. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `dotplot` { #dotplot }

Draws a species' genome against another, its closest known genome
([`closest`](#closest)), from minimap2's alignments of the first (the query) to
the second (the target): the other genome's sequences along x, in their order,
named from their FASTA headers (`chrIV` for NCBI's `… chromosome IV, complete
sequence`, `chrM` for a mitochondrion); the species' along y, each beside the
sequence it aligns to most, turned round, and marked (−), when most of it
aligns to that one's other strand. The chromosomes the two genomes share make a
diagonal; an inversion, a translocation or a fusion stands out of it.
Alignments on the same strand are blue, on the other vermilion.

```bash
minimap2 -x asm20 -c Scer.closest.fa.gz Scer.fa.gz > Scer.closest.paf
plexembler dotplot Scer.closest.paf -p Scer -o Scer/ -g Scer.fa.gz -r Scer.closest.fa.gz -c Scer.closest.tsv
```

It writes the dotplot (`Scer.dotplot.svg`), the same as a plotly figure, which
the species' [report](#report) draws (`Scer.dotplot.json`), the table of every
sequence of both genomes and how it aligns to the other
(`Scer.dotplot.tsv`: [format](formats.md#dotplot-table)), and its log. The
table counts every primary alignment; the plot draws those of `--min-length`
bases or more, secondary ones included.

| Option | Default | Description |
|---|---|---|
| `PAF` | (required) | minimap2's alignments of the species' genome (query) to the other (target). |
| `-p, --prefix` | (required) | The species' ID, which names the outputs and the y axis. |
| `-o, --outdir` | (required) | The folder of the dotplot, its figure, its table and the log. |
| `-g, --genome` | | The species' genome (FASTA), the alignments' query: its sequences without an alignment are drawn too. |
| `-r, --reference` | | The other genome (FASTA), the alignments' target: its sequences' order, and names from their headers. |
| `-c, --closest` | | plexembler closest's table, whose first match names the other genome on the x axis. |
| `--min-length` | `1000` | The shortest alignment drawn, in bases; the table counts every one. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `report` { #report }

Writes a species' report from the files the pipeline wrote for it, each known
by its name: its assembly's candidates and choice
(`<species>.assembly.selection.tsv`), its polishing's
(`<species>.polish.selection.tsv`), its share of each pooled library
(`<pool>.<library>.split.tsv`), the screen's verdicts on its contigs
(`<pool>.screen.tsv`), its chromosomes (`<species>.names.tsv`), BUSCO and
Merqury on its genome (`short_summary.*.<species>.fa.txt`,
`<species>.genome.<k-mers>.qv`), its joins (`<species>.junctions.tsv`), its
genes (`<species>.genes.tsv`), BUSCO on its proteins
(`short_summary.*.<species>.proteins.faa.txt`), its pairs on genes
(`<species>.counts.tsv`), its closest known genome (`<species>.closest.tsv`)
and how it aligns to it (`<species>.dotplot.tsv`, and the dotplot,
`<species>.dotplot.json`, which the page draws), its telomeres and
centromeres (`<species>.telomeres.tsv`, `<species>.centromeres.tsv`), its
ploidy (`<species>.ploidy.json`, `.ploidy.tsv` and `.allele_balance.tsv`) and
barrnap's rRNA genes (`<species>_euk.gff`), its rDNA loci: 18S, 5.8S and 28S
genes within 20 kb of each other, the 5S genes, dispersed in some yeasts,
left out. A file it is not given leaves its numbers `NA`.

Its page is plexembler's own template on chromokit's report kit: the species'
contigs, its share of each library, its chromosomes, their scaffolding, its
genome's quality, its genes, their expression, its ploidy and its closest
known genome, each a section, and its plots, drawn by plotly.js: its
karyotype (each chromosome and organelle to scale, its telomeres, its
centromere, two on a dicentric chromosome, and its rDNA loci), its share of
each library, its chromosomes' copies and its heterozygous sites' allele
balance, and the dotplot.

```bash
plexembler report Scer.* poolA.* short_summary.* -p Scer --pool poolA -o Scer/
```

It writes chromokit's three files ([format](formats.md#the-report-of-a-species)):
`Scer.report.txt`, every number; `Scer.report_mqc.yaml`, the species' row of
MultiQC's General Statistics table (its genome's length, chromosomes, BUSCO
and QV, its genes, BUSCO on its proteins); `Scer.report.html`, its page; and
its log.

| Option | Default | Description |
|---|---|---|
| `FILES` | (required) | The species' files, and its pool's. |
| `-p, --prefix` | (required) | The species' ID, which its files' names start with and which names the report. |
| `--pool` | | The species' pool, which starts its pool's files' names. |
| `-o, --outdir` | (required) | The folder of the report and the log. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `pool-report` { #pool-report }

Writes a pool's report from the files the pipeline wrote for it and for its
species, each known by its name: each library's split on the final genomes,
and each RNA-seq library's (`<pool>.<library>.split.json`); the ANI of each two
of its species (`<pool>.ani_pairs.tsv`); the screen's verdicts
(`<pool>.screen.tsv`); its Hi-C map's checks by species and its contacts
between species (metacooler's `<pool>.genome.qc.species.tsv` and
`<pool>.genome.network.tsv`); each species' report (`<species>.report.txt`);
and each species' genes' reads shared with another species
(`<species>.ambiguous.tsv`, Salmon's).

```bash
plexembler pool-report poolA.* Scer.report.txt Spar.report.txt Scer.ambiguous.tsv -p poolA -o pools/poolA/ -t poolA-wgs=wgs -t poolA-hic=hic
```

It writes chromokit's three files ([format](formats.md#the-report-of-a-pool)):
`poolA.report.txt`; `poolA.report_mqc.yaml`, the pool's row of MultiQC's
General Statistics table (its species and libraries, the ANI of its two
closest species, its Hi-C contacts between species); and `poolA.report.html`,
its page: each species with its genome and quality, its name a link to its
own page (`<species-root>/<species>/<species>.report.html`, as the pipeline's
results lay them out); each library's pairs, a share by species and those no
species could take (ambiguous, between species, divergent, unmapped), a
stacked bar each; the ANI between the species and their Hi-C contacts with
each other, as heatmaps; the screen's verdicts by species; and the genes whose
reads another species' transcripts explain too, a quarter of them or more.

| Option | Default | Description |
|---|---|---|
| `FILES` | (required) | The pool's files, and its species'. |
| `-p, --prefix` | (required) | The pool's ID, which its files' names start with and which names the report. |
| `-o, --outdir` | (required) | The folder of the report and the log. |
| `-t, --type` | | A library's type, LIBRARY=TYPE (wgs, hic or rnaseq, as the libraries' samplesheet gives it), for its table of libraries. |
| `--species-root` | `../../species` | The species' folders, from the report's: each species' page is <root>/<species>/<species>.report.html, which its name links to. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |

### `browser` { #browser }

Writes `chromosomix.store.json`, [chromosomix](https://chromosomix.app)'s
store of the results: a row per species' genome and Hi-C map, each with its
tracks (genes, RNA-seq coverage, nanopore depth) placed, laid out as cards,
one per species, every file named by its path in the results. They then open
in chromosomix as they are: its app with the results folder connected, or
chromosomix.app with `?store=<url>` once they are on a bucket (`--base`).
Each file is known by its name: a `.mcool` is the species' map, a FASTA its
genome, a GFF3, GTF or bigWig one of its tracks.

```bash
plexembler browser -s Scer=poolA -f Scer=species/Scer/hic/Scer.mcool -f Scer=species/Scer/genome/Scer.fa.gz -o results/
```

| Option | Default | Description |
|---|---|---|
| `-s, --species` | (required) | A species and its pool, SPECIES=POOL; once per species. |
| `-f, --file` | | A species' map, genome or track, by its path in the results; once per file. |
| `-o, --outdir` | (required) | The top of the results, where the store goes, and the log's folder. |
| `-n, --name` | `plexembler` | The store's name, as chromosomix's picker shows it. |
| `--base` | | Where the results are served (https://…/results/), when they are on a bucket. |
| `--force` | off | Overwrite outputs that exist already. |
| `-v, --verbose` | off | Debug messages, in the log and on stderr. |
| `-q, --quiet` | off | Only warnings and errors on stderr; the log keeps everything. |
