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

**In short: it works for species as far apart as *S. pombe* and
*S. cerevisiae*, with three steps added to the binning, and mostly for
sister species; but barcoding gets the same flow cell without any of it,
and is the better choice wherever each species' DNA can be extracted
apart.** On the real pool, metaFlye assembled the pooled reads into contigs
of one species each; metaTOR binned them with the pooled Hi-C, each bin
pure; each species' bins were as good as its own reads assembled apart,
its reads, split by bin, 99.8 % its own; and plexembler, run from each
bin's reads, gave each species the same genes as from its own reads, BUSCO
and the reference's genes found within 0.3 points. The three steps: the
contigs metaTOR leaves out, a mitochondrion among them, given back by their
own Hi-C pairs (`pooled_ont.py contacts`); a name for each bin, its closest
known genome or what the sample sheet says of each species; and the
chimeras of two species, which only a library of pooled DNA holds, cut
where they cross two bins: at 1 % of the reads, a rate chosen, not
measured, and given whole to one bin, they put 13 kb of *S. pombe*'s
mitochondrion in *S. cerevisiae*'s genome. On the benchmark's sets, sister
species 86 % identical in a pool of three, each species had its own bin in
22 of 24 meta-assemblies, but an assembler can lay a few kb of one species'
chromosome end past the other's, through the subtelomeric repeats they
share, which no binner takes apart; and the least deep species, at 10×,
loses a fifth of its genome to no bin until its contigs' Hi-C pairs give it
back. Pooling the DNA unbarcoded saves the barcoding kit and its bench
time, and makes the Hi-C the only way to tell the species apart: it is
worth it where the species cannot be grown apart, a community or a
symbiosis, the case metagenomic binning is made for.

## What was run

Each pool's nanopore reads were mixed as one run of the pooled DNA would hold
them, the species' depths two to four times apart, then taken two ways:

- **The pooled route.** The pool's reads assembled together (metaFlye; for
  comparison, myloasm and metaMDBG on the simulated pools, and Flye run on
  the benchmark's as on one species); the pooled Hi-C mapped to the
  meta-assembly (hicstuff) and its contigs binned (metaTOR: Louvain on the
  contact network, then miComplete's validation); each bin named after the
  reference its contigs align to most, as a bin would be named after its
  closest known genome, the bins of one name taken as one; each bin's
  contigs scaffolded by YaHS with the Hi-C pairs of its contigs; and each
  read given to its contig's bin, for the per-species route that follows.
  metaTOR keeps no bin under 500 kb (its `--size`), so a mitochondrion is
  left out of every bin; each contig it left out was then given to the
  species whose bins its Hi-C pairs touch most for their share of all
  pairs, when they touch that species' at least twice as much as the next
  species' and the contig has 20 pairs with bins (`pooled_ont.py
  contacts`), as metaTOR's `--mges` gives a plasmid its host.
- **Each species' own reads**, the same reads, assembled apart (Flye) and
  scaffolded the same way: the route plexembler takes today, from a run per
  species or from barcoded runs.

Then plexembler itself ran on the real pool twice, at v0.6.0: once from each
bin's reads, once from each species' own reads.

The pools:

| Pool | Species | Nanopore reads | Depths | Hi-C |
|---|---|---|---|---|
| The benchmark's three sets (`benchmark-data-v5`), each mixed two ways | *S. cerevisiae*, *S. paradoxus* (its sister species: about 86 % identical where the two align), *N. glabratus*: three chromosomes and a mitochondrion each, about 1 Mb, with the repeats each set plants | Badread's, R10.4.1: easy 99.5 % identity, N50 about 25 kb; medium 98 %, 11 kb; hard 96 %, 6 kb | A: *S. cerevisiae* at the set's depth (50, 40 or 30×), *S. paradoxus* at 0.6 of it, *N. glabratus* at a third; B: the other way round | The set's: DpnII and HinfI, 1M, 400,000 or 150,000 pairs, 1, 3 or 6 % random ligations; none on the mitochondria |
| The real pool | *S. pombe* and *S. cerevisiae*, [their runs](real-runs.md#the-pool) | *S. pombe*'s R9.4.1 run, *S. cerevisiae*'s R10.4.1 run, after chopper's filters; 1 % chimeras of the two added | *S. pombe* 75×, *S. cerevisiae* 25× | The two species' Hi-C libraries (2M pairs each), 2 % of the pairs made pairs between the two |

The two species of the real pool were sequenced apart, so their reads hold
none of what one library of their pooled DNA would: 1 % of the pool's reads
were made chimeras of the two species (`mix_reads.py --chimeras`: two
molecules ligated together, or read one after the other as one), and 2 % of
the Hi-C pairs were made pairs between them (`mix_hic.py`: one library of
the pooled cells ligates fragments of two cells at random). Each species'
own reads keep both reads of each chimera, as a run of each species apart
would.

## The benchmark's sets

Six mixes, the three sets each mixed two ways, each assembled by the four
assemblers; each meta-assembly binned, and each species' bin set against
the same species' own reads assembled apart.

### The bins

metaTOR gave each species a bin of its own in 22 of the 24 meta-assemblies,
and in 18 of them no bin held anything of another species. In four, a bin
held 4 to 8 kb of the sister species, from one of its chromosome ends: three
times the assembler had laid that piece past the end of the other species'
chromosome, through the Y′ elements the sets plant at chromosome ends (one
family, 8 % apart between *S. cerevisiae* and *S. paradoxus*), and the
binner, which takes each contig whole, took it with the rest; once it was a
contig of its own, which metaTOR put in the other species' bin. metaMDBG,
run on the hard set's reads (96 % identity, where it is made for 99 % and
more), broke the two sister species into many short contigs, which metaTOR
gathered into clusters under its 500 kb floor, many of them of both
species: on hard-A it kept none of them, on hard-B one, of both species.

| Mix | metaFlye | Flye on the pool | myloasm | metaMDBG |
|---|---|---|---|---|
| easy-A | one per species | one per species | one per species | one per species |
| easy-B | one per species | one per species | one per species | one per species |
| medium-A | one per species; *S. cer.*'s holds 4.1 kb of *S. par.* | one per species | one per species | one per species |
| medium-B | one per species | one per species | one per species | one per species |
| hard-A | one per species | one per species; *S. cer.*'s holds 5.2 kb of *S. par.* | one per species | *N. gla.*'s alone: *S. cer.* and *S. par.* in none |
| hard-B | one per species; *S. par.*'s holds a 4.4 kb contig of *S. cer.* | one per species | one per species; *S. par.*'s holds 7.6 kb of *S. cer.* | *N. gla.*'s, and one of *S. par.* (two thirds) and *S. cer.* (one third) |

### Each species' assembly

Each species' bin, against its own reads assembled apart (Flye), by QUAST
against the species' reference without its mitochondrion: errors
(mismatches and indels) per 100 kb of the nuclear genome, misassemblies in
brackets and, after a comma, the share of the nuclear genome the assembly
covers, where it is more than half a point under the own assembly's.

| Mix | Species | Depth | Its own reads (Flye) | metaFlye | Flye on the pool | myloasm | metaMDBG |
|---|---|---|---|---|---|---|---|
| easy-A | *S. cer.* | 50× | 2.28 | 2.16 | 2.16 | 2.04 | 2.04, 94.3 % |
| easy-A | *S. par.* | 30× | 1.98 | 1.98 | 1.98 | 2.54 | 1.91, 98.0 % |
| easy-A | *N. gla.* | 17× | 2.19 | 1.99 | 1.99 | 1.99 | 2.00 |
| easy-B | *S. cer.* | 17× | 4.55 | 4.20 | 4.20 | 3.96 | 2.04, 94.0 % |
| easy-B | *S. par.* | 30× | 1.98 | 1.98 | 1.98 | 2.54 | 1.91, 98.0 % |
| easy-B | *N. gla.* | 50× | 2.19 | 1.99 | 1.99 | 2.00 | 2.00 |
| medium-A | *S. cer.* | 40× | 5.12 | 51.88 | 5.00 | 5.35 | 5.03, 99.5 % |
| medium-A | *S. par.* | 24× | 10.65 | 10.00 | 10.65 | 5.38, 95.1 % | 6.20, 94.2 % |
| medium-A | *N. gla.* | 13× | 6.98 | 6.80 | 6.80 | 7.01, 98.3 % | 11.11 [1], 98.4 % |
| medium-B | *S. cer.* | 13× | 15.59 | 16.28 | 20.38 [2], 96.0 % | 10.82 | 97.78 [1], 95.4 % |
| medium-B | *S. par.* | 24× | 10.65 | 11.20 | 16.09 | 5.38, 95.1 % | 6.37, 95.0 % |
| medium-B | *N. gla.* | 40× | 5.19 | 5.00 | 5.00 | 5.09, 98.3 % | 7.26, 98.7 % |
| hard-A | *S. cer.* | 30× | 65.47 | 65.42 [1], 85.5 % | 100.19, 83.3 % | 38.40 | no bin |
| hard-A | *S. par.* | 18× | 47.22 [1] | 146.85 [1] | 117.38, 75.2 % | 79.75 [1] | no bin |
| hard-A | *N. gla.* | 10× | 83.00 | 126.93 [1] | 82.19, 79.7 % | 127.49 [4], 81.7 % | 291.03, 48.8 % |
| hard-B | *S. cer.* | 10× | 326.90 | 194.78, 62.1 % | 335.52, 50.6 % | 181.80 [2] | no bin |
| hard-B | *S. par.* | 18× | 61.53 | 88.34 [1] | 56.93, 47.8 % | 119.80 [1] | 1050.05, 31.6 % |
| hard-B | *N. gla.* | 30× | 29.85 | 29.85 [1] | 30.10 | 63.45 [1], 85.6 % | 83.37, 79.7 % |

On the easy and medium sets, metaFlye's bins are as good as each species'
own assembly, within 0.7 errors per 100 kb and every chromosome whole
(below), but for medium-A's *S. cerevisiae*: its 51.88 errors are its 4.1 kb
of *S. paradoxus*, which QUAST aligns to *S. cerevisiae*'s own Y′, 8 %
apart. On the hard set, at 30× the two hold as many errors (65.42 and 65.47
for hard-A's *S. cerevisiae*, 29.85 for hard-B's *N. glabratus*), the bin
one misassembly more. *S. paradoxus*, at 18×, has more errors in its bin
than in its own assembly (146.85 and 47.22 on hard-A, 88.34 and 61.53 on
hard-B), where the pool holds its sister's copies of the same repeats: on
hard-A, 1,272 of its bin's differences from its reference lie in the planted
repeats and 674 in the last 20 kb of a chromosome, against 454 and 30 in its
own assembly, and fewer elsewhere (156 against 250). At 10×, neither route
is the better throughout: *N. glabratus*' bin holds more errors than its own
assembly (126.93 and 83.00), *S. cerevisiae*'s fewer (194.78 and 326.90),
but covers less of its genome (62 % and 69 %): nine of its nuclear contigs
are in no bin (below).

None of the three other assemblers does better throughout. Flye run on the
pool as on one species misjoins or drops the less deep species: medium-B's
*S. cerevisiae*, at 13×, in two translocations and 96.0 % of its genome; on
hard-B, half of *S. cerevisiae*'s and *S. paradoxus*' genomes in their
bins. myloasm makes the fewest errors for the medium set's *S. paradoxus*
(5.38 per 100 kb, against 10.65 from its own reads) and its *S. cerevisiae*
at 13×, but leaves out 10 kb of *S. paradoxus*' chrIII; on the hard set it
is better than metaFlye for *S. cerevisiae*, worse for *N. glabratus*, with
more misassemblies (four in hard-A's *N. glabratus*). metaMDBG leaves out
chromosome ends from the easy set on (*S. cerevisiae*'s chrI's two ends,
whose reads went to *S. paradoxus*' bin), and from the hard set's reads
puts a third to four fifths of a genome in a bin, when it has one.

### The contigs left out

metaTOR keeps no bin under 500 kb (its `--size`), so the mitochondria, of 20
to 86 kb, are left out of every bin; in these sets, they have no Hi-C pair
either (the sets simulate none), and a contig without pairs cannot be given
a bin by its contacts. From metaFlye, the other contigs left out are under 8
kb, without pairs, many of them aligning to no reference (Badread's junk
reads, assembled), but for the least deep species at 10×. In hard-B's, *S.
cerevisiae* is in 22 contigs: 11 in its bin (72 % of their length), one in
*S. paradoxus*' (above), its mitochondrion and nine nuclear contigs in none.
`pooled_ont.py contacts` gave seven of the nine to *S. cerevisiae*'s bin:
contigs of 8.7 to 54 kb, with 166 to 1,657 pairs with bins, 2.2 to 2.7 times
as many with *S. cerevisiae*'s bin as its share of all pairs predicts,
against 0.4 to 0.7 for the next species'. Its bin then held 90 % of its
contigs' length; the two others have no pair. On Flye's assembly of the same
pool, it gave five contigs, each to its species, and kept out two of *S.
paradoxus* (238 and 94 kb) whose pairs touch *S. cerevisiae*'s bin too: 1.8
to 1.9 times as many with *S. paradoxus*' as its share predicts, 1.1 times
with *S. cerevisiae*'s, under the factor of two; on metaMDBG's, it gave 67,
22 of them *S. cerevisiae*'s to the bin it shares with *S. paradoxus*. It
gave no contig to a wrong species otherwise. myloasm's meta-assemblies of
the hard set leave out nine contigs of 8 to 25 kb each, most of them one
read deep, with no Hi-C pair at all.

### The reads, split by bin

Each read given the bin of the contig its primary alignment is on
(minimap2), and so the species the bin is named after: metaFlye's bins.

| Mix | Species | Reads | Given its species | Given another | On contigs of no bin | Aligned to none | Precision |
|---|---|---|---|---|---|---|---|
| easy-A | *S. cer.* | 2,587 | 66.1 % | 0.00 % | 33.9 % | 0.0 % | 100.00 % |
| easy-A | *S. par.* | 1,665 | 71.3 % | 0.00 % | 28.7 % | 0.0 % | 100.00 % |
| easy-A | *N. gla.* | 978 | 86.1 % | 0.00 % | 13.9 % | 0.0 % | 100.00 % |
| easy-B | *S. cer.* | 854 | 65.9 % | 0.00 % | 34.1 % | 0.0 % | 100.00 % |
| easy-B | *S. par.* | 1,665 | 71.3 % | 0.00 % | 28.7 % | 0.0 % | 100.00 % |
| easy-B | *N. gla.* | 2,901 | 86.0 % | 0.00 % | 14.0 % | 0.0 % | 100.00 % |
| medium-A | *S. cer.* | 4,637 | 66.2 % | 0.00 % | 31.9 % | 1.8 % | 99.81 % |
| medium-A | *S. par.* | 2,968 | 70.7 % | 0.17 % | 27.2 % | 1.9 % | 100.00 % |
| medium-A | *N. gla.* | 1,756 | 89.0 % | 0.06 % | 9.7 % | 1.3 % | 100.00 % |
| medium-B | *S. cer.* | 1,524 | 65.9 % | 0.00 % | 32.4 % | 1.7 % | 99.90 % |
| medium-B | *S. par.* | 2,968 | 70.8 % | 0.00 % | 27.3 % | 1.9 % | 100.00 % |
| medium-B | *N. gla.* | 5,190 | 89.0 % | 0.02 % | 9.5 % | 1.5 % | 100.00 % |
| hard-A | *S. cer.* | 7,630 | 72.0 % | 0.00 % | 26.3 % | 1.7 % | 99.87 % |
| hard-A | *S. par.* | 4,813 | 75.8 % | 0.15 % | 22.4 % | 1.7 % | 100.00 % |
| hard-A | *N. gla.* | 2,751 | 90.7 % | 0.00 % | 8.1 % | 1.2 % | 100.00 % |
| hard-B | *S. cer.* | 2,571 | 52.2 %, 69.2 % with its contigs attached | 1.09 % | 44.8 % | 1.9 % | 99.48 % |
| hard-B | *S. par.* | 4,813 | 75.5 % | 0.15 % | 22.6 % | 1.8 % | 99.23 % |
| hard-B | *N. gla.* | 8,202 | 90.9 % | 0.00 % | 7.6 % | 1.5 % | 100.00 % |

Of the reads a species was given, 99.2 to 100 % were its own (precision),
and a species lost at most 1.1 % of its reads to another's bin (hard-B's
*S. cerevisiae*: the reads of its contig in *S. paradoxus*' bin). What the
split loses is the reads on contigs of no bin: 8 to 34 % of a species'
reads, about what its mitochondrion's five copies per genome hold, and 45 %
of hard-B's *S. cerevisiae*'s, 28 % once its contigs are attached.

### The scaffolds

YaHS scaffolded each species' bin with the Hi-C pairs whose two ends are on
its contigs, and each species' own assembly with the pairs on it, the pooled
Hi-C mapped to the species' own assemblies together. On the easy and medium
sets, Flye's contigs are already the chromosomes: every chromosome of every
species is whole in one sequence from either route, and YaHS has nothing to
join. On the hard set (150,000 pairs, 6 % of them random ligations), it
joins few contigs from either, and no chromosome is whole but one of
*N. glabratus*' two, from its bin on hard-B. No scaffold joins two
chromosomes.

## The real pool

The real pool's 96,814 nanopore reads, *S. pombe*'s R9.4.1 run at 75× and
*S. cerevisiae*'s R10.4.1 run at 25×, 1 % of them chimeras of the two, were
assembled by metaFlye in its `--nano-raw` mode, the one R9.4.1 reads take:
58 contigs, 24.9 Mb, an N50 of 1.13 Mb. Of *S. pombe*'s 75×, its nuclear
genome has 42×: a third of its run's reads are its mitochondrion's, and a
fifth ONT's DNA control strand (below); of *S. cerevisiae*'s 25×, 21×. The
pooled Hi-C, 4M pairs, 2 % of them made between the species, gave 3.44M
pairs on the meta-assembly.

### The bins

metaTOR made two clusters, one per species. miComplete, with which metaTOR
checks a bin, counts bacterial marker genes, and called both contaminated;
metaTOR's recursive step then cut *S. cerevisiae*'s into three, each of
whole chromosomes: chrXIII alone (0.93 Mb), chrI, III, VI and VIII together
(1.30 Mb), and the eleven others with the mitochondrion (9.83 Mb).
*S. pombe*'s three chromosomes stayed in one bin of six contigs (12.53 Mb).
No bin held a base of the other species. Each bin named after the reference
it aligns to, the three of *S. cerevisiae* taken as one, the bins held
98.4 % of *S. cerevisiae*'s contigs' length and 99.2 % of *S. pombe*'s. The
Hi-C without its pairs between species, the two libraries as they were
made, gave the very same bins.

### Each species' assembly

Each species' bins, and its own reads assembled apart (Flye), by QUAST
against its reference: Flye's contigs, before any polishing.

| Species | Assembly | Sequences | Nuclear genome | NGA50 | Misassemblies | Errors per 100 kb |
|---|---|---|---|---|---|---|
| *S. cerevisiae*, R10.4.1, 21× | its own reads | 29 | 97.84 % | 553 kb | 4 | 24.79 |
| | its three bins | 32 | 98.52 % | 572 kb | 3 | 22.69 |
| *S. pombe*, R9.4.1, 42× | its own reads | 7 | 99.52 % | 2.94 Mb | 15 | 79.09 |
| | its bin | 6 | 98.88 % | 2.82 Mb | 7 | 73.69 |

The bins are as good as each species' own assembly. *S. cerevisiae*'s
cover more of its genome, with fewer errors and a misassembly fewer;
*S. pombe*'s bin covers 0.6 points less of its genome, most of it in the
contigs left out (99.28 % with them), with half the misassemblies. Its
errors are R9.4.1's, nearly all indels, which the polishing is for.

### The mitochondria, and the contigs left out

*S. cerevisiae*'s mitochondrion, 86 kb, has Hi-C pairs enough with its
nuclear contigs to be in its largest bin. *S. pombe*'s, 18.6 kb at nearly
10,000×, was left out, with 19 other contigs (306 kb in all): of
*S. pombe*, two copies of pieces of its mitochondrion, two pieces of
chrIII's end, where its rDNA is, three subtelomeres and two contigs of
about 1 kb; of *S. cerevisiae*, two small contigs and seven of 10 to 50 kb,
under 8× deep, AT-rich (70 to 80 %) and aligning in pieces to its
mitochondrion at 75 to 90 % identity, which no Hi-C read lands on: of
500,000 Hi-C reads, none aligns to them. The Hi-C libraries
were made from other cultures than the nanopore runs, and do not hold
those sequences.

`pooled_ont.py contacts` gave *S. pombe* its mitochondrion (702 pairs
within it, 232 with bins: 1.8 times as many with *S. pombe*'s bin as its
share of all pairs predicts, 0.2 times with *S. cerevisiae*'s), its rDNA end
and two of its subtelomeres; *S. cerevisiae* its two small contigs, and a
599 bp one that no read lands on. None went to the wrong species. *S.
pombe*'s bin then held 99.8 % of its contigs' length.

### The reads, split by bin

| Species | Bins | Given its species | Given another | On contigs of no bin | Aligned to none | Precision |
|---|---|---|---|---|---|---|
| *S. cerevisiae*, 31,420 reads | metaTOR's | 97.5 % | 0.04 % | 0.9 % | 1.6 % | 99.77 % |
| | with the contigs attached | 97.7 % | 0.11 % | 0.7 % | 1.6 % | 99.77 % |
| *S. pombe*, 65,394 reads | metaTOR's | 42.4 % | 0.11 % | 36.7 % | 20.8 % | 99.95 % |
| | with the contigs attached | 75.6 % | 0.11 % | 3.5 % | 20.8 % | 99.93 % |

The split loses next to nothing of *S. cerevisiae*, and of *S. pombe* only
its mitochondrion's reads until it is attached. A fifth of *S. pombe*'s
reads align to no contig: 13,570 reads of 3.6 kb, ONT's DNA control strand
(lambda's 45.1 to 48.4 kb, which ONT's ligation kits add to a library),
which metaFlye did not assemble. A run of the pooled DNA would hold it once,
in no bin.

### The scaffolds

YaHS scaffolded each species' bins, metaTOR's, and its own assembly, as on
the benchmark's sets. A chromosome is whole when one sequence holds 90 % of
it or more.

| Species | Scaffolds of | Sequences | Nuclear genome | NGA50 | Misassemblies | Chromosomes whole |
|---|---|---|---|---|---|---|
| *S. cerevisiae* | its own assembly | 24 | 97.90 % | 813 kb | 4 | 13 of 16 |
| | its three bins | 23 | 98.52 % | 730 kb | 3 | 12 of 16 |
| *S. pombe* | its own assembly | 5 | 99.60 % | 2.94 Mb | 17 | 3 of 3, chrI and chrII in one |
| | its bin | 2 | 98.83 % | 2.89 Mb | 9 | 3 of 3, chrI and chrII in one |

Neither route is ahead by more than a chromosome. *S. cerevisiae*'s chrXII
is in two pieces on both, cut at its rDNA, and chrI short of 90 % on both;
the bins leave chrIII and chrVII in two pieces each, which the scaffolds of
its own assembly hold whole, and its own assembly misses 12 % of chrV,
which the bins hold. On both routes, YaHS joins *S. pombe*'s chrI to its
chrII end to end, as it did in plexembler's runs of 28 and 30 Nov
([Runs on real data](real-runs.md)); plexembler 0.6.0 cuts that join, from
either route's reads, a scaffold that would hold two centromeres (below).

### plexembler from each bin's reads

plexembler 0.6.0 ran on the real pool twice, with the same settings and the
pool's short-read libraries halved, for the disk: once from each species'
own reads, as the [runs on real data](real-runs.md) did, once from each
bin's, the bins with the contigs left out attached (above). The bins gave
*S. cerevisiae* 30,762 reads (297 Mb, 98 % of its own reads' bases), and
*S. pombe* 49,502 (886 Mb, 94 %), ONT's DNA control strand in no bin. Each
run's genomes against the references (`benchmarks/real_pool/compare.py`),
a chromosome end to end when one sequence holds it from within 2 kb of each
of its ends:

| | *S. cerevisiae*, its own reads | its bins' reads | *S. pombe*, its own reads | its bin's reads |
|---|---|---|---|---|
| Sequences | 24 | 23 | 4 | 4 |
| Nuclear chromosomes end to end | 9 of 16 | 6 of 16 | 3 of 3 | 2 of 3 |
| The others | chrVII to chrX, chrXV and chrXVI: 95.6 to 99.1 %; chrXII 57.6 %, cut at its rDNA | chrIV, chrV, chrX and chrXIII to chrXVI: 98.6 to 99.7 %; chrVII 54.1 %, chrVIII 57.2 %, chrXII 56.6 % | | chrIII 98.5 % |
| Mitochondrion | end to end | in two pieces; and 13 kb of *S. pombe*'s | not assembled | not assembled |
| Misassemblies (pieces over 10 kb) | 5 | 5 | 13 | 15 |
| Mismatches + indels per 100 kb | 10.5 + 5.4 = 15.9 | 8.4 + 5.4 = 13.8 | 4.6 + 7.3 = 11.9 | 6.6 + 9.1 = 15.7 |
| BUSCO, genome and proteins | 99.7 %, 98.6 % | 99.6 %, 98.9 % | 51.5 %, 42.7 % | 51.5 %, 42.9 % |
| Merqury's QV, the WGS k-mers (nuclear) | 30.3 (31.2) | 31.4 (32.5) | 44.6 | 42.5 |
| The reference's nuclear CDS found | 5,285 (88.1 %) | 5,293 (88.2 %) | 3,460 (67.5 %) | 3,476 (67.8 %) |
| The scaffolds kept | YaHS's: chrVIII's two pieces joined, its join of chrIX to chrI cut | the contigs | YaHS's: chrIII's two pieces joined, its join of chrI to chrII cut | the same |
| The Hi-C and WGS pairs it was given, its own | 100 %, 99.96 % | 99.95 %, 95.12 % | 100 %, 99.98 % | 100 %, 99.98 % |

From either route's reads, plexembler gives each species the same genes:
BUSCO and the reference's genes found within 0.3 points. *S. pombe*'s BUSCO
is its lineage's, the reference itself scoring 51.5 %, and AUGUSTUS alone,
without BRAKER3 (below), finds two thirds of its genes from either route.
Both runs cut YaHS's join of *S. pombe*'s chrI to its chrII, which held two
centromeres. What differs comes from three places:

- **Flye, on other reads.** From *S. cerevisiae*'s bins' reads, Flye joined
  chrIII by its right end to the middle of chrVII (590 kb of its 1,091 kb),
  a misassembly its own reads did not make; and its chromosomes stop 3 to
  5 kb short of their ends, in their subtelomeres, where those from its own
  reads stop 8 to 22 kb short. From *S. pombe*'s bin's reads, Flye put
  chrIII's two ends, its rDNA arrays, in a contig of their own (123 kb),
  chrIII 25 kb short of its left end and 13 kb of its right: that contig
  and chrIII hold all of *S. pombe*'s extra errors, chrI and chrII the same
  from either route's reads (Merqury's error k-mers on chrIII: 2,799 from
  its own reads, 7,755 from its bin's). Flye given the same reads in
  another order assembles them otherwise (CHOPPER's note in
  `conf/base.config`), so one run of each route tells no more of their ends.
- **The scaffolds kept.** Both of Flye's assemblies break *S. cerevisiae*'s
  chrVIII at about 216 kb, and YaHS joins its two pieces on both routes.
  From the bins' reads, YaHS also joined *S. cerevisiae*'s mitochondrion to
  chrIX's end, by a join too thin to judge: its scaffolds then held one
  chromosome telomere to telomere where the contigs held two, chrI and
  chrIX, and plexembler kept the contigs, chrVIII in two pieces.
- **Chimeras of the two species.** 173 reads of *S. cerevisiae*'s bins hold
  pieces of *S. pombe*'s mitochondrion, each a chimera of the two species
  (1 % of the pool's reads, made up), given to *S. cerevisiae* by the contig
  its primary alignment is on. A third of *S. pombe*'s run is its
  mitochondrion, so a chimera holds it often: 1.33 Mb of it in those reads,
  68× of its 19.4 kb, from which Flye assembled 13 kb, 100 % identical,
  among *S. cerevisiae*'s contigs. plexembler's screen saw whose it is,
  *S. pombe*'s reads 9,376× deep on it against *S. cerevisiae*'s 73×, its 97
  Hi-C contacts all with *S. pombe*'s contigs; but *S. cerevisiae*'s reads
  on it are 3.4 times their depth, and it is 29 % GC, which makes it
  *S. cerevisiae*'s organelle before any other rule weighs it. It is
  *S. cerevisiae*'s `chrM3`, and the pool's WGS pairs on it went to
  *S. cerevisiae*: 4.9 % of those it was given, every one of them on
  *S. pombe*'s mitochondrion, against 0.04 % from its own reads.
  *S. pombe*'s genome has no mitochondrion from either route, as in the runs
  of 28 and 30 Nov.

Both runs name *S. cerevisiae*'s chrI, whole, `Scer_unplaced_01`, with
telomeres at both its ends from the bins' reads: plexembler names a
species' `n_chromosomes` longest sequences its chromosomes, and chrXII's
two pieces, cut at its rDNA, are longer, as are chrVII's and chrVIII's from
the bins' reads.

## What it cost

Pooling the nanopore DNA adds its steps before plexembler: the
meta-assembly, the pooled Hi-C mapped to its contigs, the binning, and the
reads split by bin. plexembler then runs as it does today, from each bin's
reads. On this
machine, 4 CPUs and 15 GB without swap; the wall times of the study's own
steps are ceilings (several shared the CPUs), each plexembler run had the
machine to itself:

| Step | The benchmark's mixes: three species of about 1 Mb, 70 to 90 Mb of reads | The real pool: two yeasts of 12 Mb, 1.25 Gb of reads |
|---|---|---|
| metaFlye, the pool's reads | 3 to 8 min, 1.4 GB | 1 h 42 min, 11.6 GB |
| Flye, each species' own reads, one after the other | 5 to 9 min, 0.6 GB | 31 and 63 min, 10.7 GB |
| Flye on the pool, as on one species | 3 to 7 min, 1.1 GB | |
| myloasm | 1 to 2 min, 2.1 GB | |
| metaMDBG | 3 to 20 min, 0.4 GB | |
| hicstuff, the pooled Hi-C on the meta-assembly | under 4 min, 1.4 GB | 7 min, 3.4 GB |
| metaTOR | under 25 s, 0.9 GB | 1.5 min, 1.3 GB |
| plexembler, from each species' own reads | | 4.0 h, 10.5 CPU-hours, 9.8 GB |
| plexembler, from each bin's reads | | 4.0 h, 10.7 CPU-hours, 9.9 GB |

The meta-assembly costs about what the species' own assemblies cost
together, and more memory: metaFlye's 11.6 GB on the real pool is the most
of any step here. Binning takes minutes. plexembler takes as long from each
bin's reads as from each species' own, its peak Flye's on *S. pombe*'s
reads; both runs tried the same four tasks again, bwa-mem2's indexes of the
species' genomes, killed for memory on their first try.

## In the lab

- **One library, one chemistry.** The real pool mixes *S. pombe*'s R9.4.1
  reads with *S. cerevisiae*'s R10.4.1 ones, because those are the runs at
  ENA. A library of the pooled DNA is one chemistry, today R10.4.1, which
  metaFlye assembles in its `--nano-hq` mode, as it did the simulated reads.
- **Mix the DNA for the least deep species.** A species' share of the bases
  is its share of the DNA's mass, skewed by how long its molecules are: more
  sheared DNA gives more reads, and shorter ones, which assemble worse. In
  the pools here, two to four times apart, the least deep species lost the
  most: at 10×, a fifth of its nuclear contigs' length in no bin until their
  Hi-C pairs gave most of it back (hard-B). Mix the DNA by genome size, plan
  the run so the least deep species gets what its own run would (25× or
  more for Flye), and read each bin's depth once binned: four yeasts of
  12 Mb at 40× each are 2 Gb of reads, a fraction of a MinION flow cell.
- **Barcoding does it without binning.** ONT's native barcoding kits take
  each species' DNA through end-prep and its own barcode, then pool it for
  one adapter ligation and one flow cell: the same flow cell, the reads
  apart as they come off it, and plexembler's route as it is today. Pooling
  the DNA unbarcoded saves the barcoding kit and its bench time; it costs a
  meta-assembly, the binning, what the binning loses, and the chimeras of
  two species that a run of each species apart never holds.

## What plexembler would need

A run of the pooled DNA would enter plexembler before its first step, and
leave each species as plexembler takes it today, with reads of its own:

- **The pool's nanopore reads, as a library of the pool.** The sample sheet
  gives nanopore reads to a species (`--input`); a run of the pooled DNA
  belongs to the pool, as its Hi-C does (`--libraries`).
- **A meta-assembly, its contigs binned.** metaFlye on the pool's reads, the
  safest of the four assemblers here; the pooled Hi-C mapped to its contigs,
  as `plexembler split` maps it to the species' contigs today; the contigs
  binned on their contacts, by metaTOR or by the same clustering (Louvain,
  Leiden) of the contacts the split counts already.
- **A check of each bin that knows eukaryotes.** metaTOR checks a bin with
  miComplete's bacterial marker genes, which called both yeasts' bins
  contaminated and cut *S. cerevisiae*'s into three, each of whole
  chromosomes. BUSCO, which plexembler runs on each genome, would check a
  bin against its lineage: complete and single-copy, a species; two bins
  that complete each other, one.
- **A name for each bin.** A bin is not yet a species of the sample sheet:
  its name would come from its closest known genome, which plexembler looks
  for already, or from what the sample sheet says of each species (its
  genome size, its chromosomes, its BUSCO lineage). Species with no known
  genome, of about one size, would need the user to tell them apart.
- **The organelles, and every contig left out, given a bin.** metaTOR keeps
  no bin under 500 kb, so a mitochondrion joins its species only when its
  Hi-C pairs with the nuclear contigs carry it there: *S. cerevisiae*'s
  did, *S. pombe*'s, a third of its run's reads, did not. A contig left out
  with pairs enough is given back by them, as `pooled_ont.py contacts` gave
  *S. pombe* its mitochondrion and hard-B's *S. cerevisiae* seven of its
  nine nuclear contigs; one with no pair stays out, and so do its reads.
- **Each bin's reads, then the route as it is.** Each read given to its
  contig's bin, then each species run as plexembler runs it today, from its
  own reads (the run above, which gave each species the same genes as its
  own reads did). Each bin is an assembly already, as good as the
  species' own on the real pool: it could be a candidate beside the
  assembly of the bin's reads ([concepts](concepts.md#candidates-where-the-pipeline-branches)),
  for the checks to choose.
- **Chimeras of two species, cut.** A library of pooled DNA reads two
  species' molecules ligated together, which no run of one species holds.
  Given whole to the bin of its primary alignment, such a read carries the
  other species' DNA into that bin's reads: the 173 chimeras of
  *S. cerevisiae*'s bins put 13 kb of *S. pombe*'s mitochondrion in its
  genome (above). A read whose alignments lie on two bins' contigs would be
  cut where they meet, each piece given to its bin, or left out.
- **A screen without its first signal.** plexembler's screen weighs first
  each species' own nanopore reads on each contig. With pooled reads, a read
  has a species only once binned, so that signal would weigh the bins it is
  meant to check. A meta-assembly's contig of two species, the 4 to 8 kb of
  a sister species an assembler lays past a chromosome's end, sits in one
  bin with the other's sequence in it, which no depth shows; the Hi-C
  contacts along the contig would, as `plexembler junctions` weighs a join.
  And its organelle rule would weigh the other species first: a contig
  deep in a species' reads and AT-rich is that species' organelle today
  before any other rule weighs it, so that *S. pombe*'s mitochondrion,
  9,376× deep in its own reads and with Hi-C contacts with its contigs
  alone, became *S. cerevisiae*'s (above). A deep organelle's reads bleeding
  through from one barcode to another could do the same in a run of
  barcoded species.

## What this study leaves out

- **One library of pooled DNA.** The real pool's two species were sequenced
  apart, *S. pombe* on R9.4.1 and *S. cerevisiae* on R10.4.1; their
  chimeras (1 % of the reads) and their Hi-C pairs between species (2 %)
  were made up, at rates chosen, not measured.
- **Sister species in whole genomes.** The real pool's two species are of
  two genera, too far apart to share a contig; the sister species of the
  benchmark's sets, 86 % identical, are three chromosomes of about 300 kb
  each, with the sets' planted repeats.
- **One seed.** Each mix was drawn once, and each assembler run once on it.
- **Whole genomes, simulated.** `simulate_full.py` and `run_sim.sh`
  simulate *S. cerevisiae*'s and *S. pombe*'s whole genomes (Badread's
  R10.4.1 reads, a Hi-C library with the mitochondria's pairs) and pool
  them, but the study stopped before their run.
- **metaTOR as it comes.** Its defaults, `--size` (500 kb) included, and no
  other binner.
- **plexembler's settings, for this machine.** Its short-read libraries
  halved, for the disk; AUGUSTUS alone for the genes, each yeast with its
  own model (BRAKER3's image is 13.5 GB); the ploidy step and the closest
  known genome left out; Medaka's R9.4.1 model from a file. Both routes ran
  with the same.
- **The wall times.** Several runs shared the machine's 4 CPUs, so a step's
  wall time is a ceiling; its peak memory, sampled every 2 s over the step's
  processes, holds.

## Running it again

The scripts are in
[`benchmarks/pooled_ont/`](https://github.com/js2264/plexembler/tree/main/benchmarks/pooled_ont),
each with its usage at its top; every step is skipped when its output is
there, so a run stopped can be started again. The tools come from `PATH`:
Flye 2.9.7 (metaFlye is its `--meta`), myloasm 0.7.1, metaMDBG 1.4,
minimap2 2.31, samtools 1.22.1 and YaHS 1.2.2; hicstuff 4.1.0 (bwa 0.7.19)
and metaTOR 1.4.0 (miComplete 1.1.1, cooler 0.12.1); QUAST 5.3.0.

```bash
# The benchmark's sets, each mixed two ways (A and B), each mix's four
# meta-assemblies, its own assemblies, bins, the contigs left out attached
# (pooled_ont.py contacts), evaluations and scaffolds.
gh release download benchmark-data-v5 --repo js2264/plexembler --dir data/bench --pattern '*.tar'
for set in easy medium hard; do tar -xf data/bench/$set.tar -C data/bench; done
bash benchmarks/pooled_ont/run_benchmark_sets.sh data/bench runs

# The real pool, in the folder benchmarks/real_pool/download.sh filled: its
# reads split by the bins with the contigs left out attached (split/).
bash benchmarks/pooled_ont/run_real.sh data/real runs/real

# plexembler from each species' own reads, then from each bin's, the
# short-read libraries halved for the disk.
python3 -I benchmarks/pooled_ont/cut_pool.py --pool data/real/pool --share 0.5 --out data/real/pool_half
POOL=pool_half bash benchmarks/pooled_ont/run_plexembler.sh data/real runs/real own -c site.config
POOL=pool_half bash benchmarks/pooled_ont/run_plexembler.sh data/real runs/real pooled -c site.config

# Each plexembler run against the references, and its split read by read,
# from a folder whose pool/ is the halved libraries.
mkdir -p data/real_half
ln -s ../real/refs data/real_half/refs
ln -s ../real/pool_half data/real_half/pool
for route in own pooled; do
    python3 -I benchmarks/real_pool/compare.py --data data/real_half \
        --run runs/real/plexembler_$route --out runs/real/compare_$route \
        --busco "docker run --rm -v $PWD:$PWD -w $PWD community.wave.seqera.io/library/busco:6.1.0--c502c35c2ab05540 busco" \
        --busco-db busco_downloads
done

# The tables.
python3 -I benchmarks/pooled_ont/summarize.py runs easy-A easy-B medium-A medium-B hard-A hard-B --compact
```

`site.config` holds this machine's settings, the same for both routes:
Docker through its proxy, Medaka's R9.4.1 model as a file, AUGUSTUS alone
with each yeast's model (`--gene_predictor augustus`), the ploidy step and
the closest known genome left out (`--skip_ploidy`, `--skip_closest_genome`),
and BUSCO's two lineages downloaded once (`--busco_db`).
