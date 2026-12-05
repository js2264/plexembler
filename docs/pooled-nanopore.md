# Pooling the nanopore DNA too

plexembler pools the short-read libraries of a pool's species (Hi-C, WGS,
RNA-seq) and takes each species' nanopore reads apart
([concepts](concepts.md#a-pool-and-its-species)). Could the species' HMW DNA
be pooled before the nanopore library as well, one library and one flow cell
for the pool, then assembled together (a meta-assembly), its contigs binned
into species with the pooled Hi-C (metaTOR), and each bin scaffolded into
chromosomes? This page is the study that asked it, on simulated pools and on
the real pool of [the runs on real data](real-runs.md), and what it found.
Its scripts are in
[`benchmarks/pooled_ont/`](https://github.com/js2264/plexembler/tree/main/benchmarks/pooled_ont).

<!-- SHORT ANSWER -->

## What was run

Each pool's nanopore reads were mixed as one run of the pooled DNA would hold
them, the species' depths two to four times apart, then taken two ways:

- **The pooled route.** The pool's reads assembled together (metaFlye, and
  for comparison myloasm, metaMDBG, and Flye run on the pool as on one
  species); the pooled Hi-C mapped to the meta-assembly (hicstuff) and its
  contigs binned (metaTOR: Louvain on the contact network, then miComplete's
  validation); each bin named after the reference its contigs align to most,
  as a bin would be named after its closest known genome; each bin's contigs
  scaffolded by YaHS with the Hi-C pairs of its contigs; and each read given
  to its contig's bin, for the per-species route that follows. metaTOR keeps
  no bin under 500 kb (its `--size`), so a mitochondrion is left out of every
  bin; each contig it left out was then given to the bin its Hi-C pairs touch
  most for the bin's size, when that bin is at least twice as enriched as
  the next and the contig has 20 pairs with bins (`pooled_ont.py contacts`),
  as metaTOR's `--mges` gives a plasmid its host.
- **Each species' own reads**, the same reads, assembled apart (Flye) and
  scaffolded the same way: the route plexembler takes today, from a run per
  species or from barcoded runs.

Then plexembler itself ran on the real pool twice, at v0.6.0: once from each
bin's reads, once from each species' own reads.

The pools:

| Pool | Species | Nanopore reads | Depths | Hi-C |
|---|---|---|---|---|
| The benchmark's three sets (`benchmark-data-v5`), each mixed two ways | *S. cerevisiae*, *S. paradoxus* (its sister species: about 86 % identical where the two align), *N. glabratus*: three chromosomes and a mitochondrion each, about 1 Mb, with the repeats each set plants | Badread's, R10.4.1: easy 99.5 % identity, N50 about 25 kb; medium 98 %, 11 kb; hard 96 %, 6 kb | A: 1, 0.6 and 0.33 of the set's depth (50, 40, 30×); B: the other way round | The set's: DpnII and HinfI, 1M, 400,000 or 150,000 pairs, 1, 3 or 6 % random ligations; none on the mitochondria |
| Whole genomes, simulated | *S. cerevisiae* S288C (R64, 12.2 Mb, 16 chromosomes), *S. pombe* 972 (ASM294v3, 12.6 Mb, 3 chromosomes), each with its mitochondrion at five copies | Badread's, R10.4.1 (99 % identity, N50 about 21 kb); 1 % of the pool's reads chimeras of the two species | *S. cerevisiae* 75×, *S. pombe* 25× | DpnII, 4M pairs, 3 % random ligations, the mitochondria's pairs too |
| The real pool | *S. pombe* and *S. cerevisiae*, [their runs](real-runs.md#the-pool) | *S. pombe*'s R9.4.1 run, *S. cerevisiae*'s R10.4.1 run, after chopper's filters; 1 % chimeras of the two added | *S. pombe* 75×, *S. cerevisiae* 25× | The two species' Hi-C libraries (2M pairs each), 2 % of the pairs made pairs between the two |

The two species of the real pool were sequenced apart, so their reads hold
none of what one library of their pooled DNA would: 1 % of the pool's reads
were made chimeras of the two species (`mix_reads.py --chimeras`: two
molecules ligated together, or read one after the other as one), and 2 % of
the Hi-C pairs were made pairs between them (`mix_hic.py`: one library of
the pooled cells ligates fragments of two cells at random). Each species'
own reads keep both reads of each chimera, as a run of each species apart
would.

## The meta-assemblies

<!-- TABLE quast -->

## The bins

<!-- TABLE binning -->

## The mitochondria, and the contigs left out

<!-- TABLE contacts -->

## The reads, split by bin

<!-- TABLE split -->

## The scaffolds

<!-- TABLE scaffolds -->

## plexembler from each bin's reads

<!-- TABLE plexembler -->

## What it cost

<!-- TABLE cost -->

## In the lab

<!-- LAB -->

## What plexembler would need

<!-- DESIGN -->

## What this study leaves out

<!-- LIMITS -->

## Running it again

<!-- COMMANDS -->
