# js2264/plexembler pipeline parameters

Reference genomes, gene annotations, Hi-C maps and expression tables for every species of a pool, from per-species nanopore reads and pooled Hi-C, WGS and RNA-seq

## Input/output options

The species and the pooled libraries, and where the results go.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `input` | The species samplesheet: one row per nanopore run of a species. <details><summary>Help</summary><small>A CSV file with a header: species, pool, ont (FASTQ, or Dorado's unaligned BAM), and optionally chemistry, genome_size, ploidy, n_chromosomes, busco_lineage, genetic_code, telomere_repeat and assembler. A relative path in it is read from the samplesheet's folder. See the [usage page](https://js2264.github.io/plexembler/usage/#species).</small></details>| `string` |  | True |  |
| `libraries` | The pooled libraries samplesheet: one row per pair of FASTQ files of a Hi-C, WGS or RNA-seq library made from a pool of species. <details><summary>Help</summary><small>A CSV file with a header: library, pool, type (hic, wgs or rnaseq), fastq_1, fastq_2, and optionally condition and replicate (rnaseq), enzymes (hic). A relative path in it is read from the samplesheet's folder. See the [usage page](https://js2264.github.io/plexembler/usage/#pooled-libraries).</small></details>| `string` |  | True |  |
| `outdir` | The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure. | `string` |  | True |  |
| `multiqc_title` | MultiQC report title. Printed as page header, used for filename if not otherwise specified. | `string` |  |  |  |

## Contigs

Each species' nanopore reads, its assemblies as candidates, their polishing and checks, and the one kept (milestone 1).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `ont_min_length` | The shortest nanopore read kept, in bases. | `integer` | 1000 |  |  |
| `ont_min_quality` | The lowest mean quality of a nanopore read kept; by default 10 for R10 reads, 7 for R9. | `number` |  |  |  |
| `ont_max_depth` | The depth the nanopore reads are capped at, from the genome size; the longest and best reads are kept. 0 for no cap. <details><summary>Help</summary><small>Filtlong keeps `ont_max_depth` times the genome size, in bases: the samplesheet's `genome_size`, or LRGE's estimate when it is NA.</small></details>| `integer` | 100 |  |  |
| `save_ont_reads` | Save each species' nanopore reads as they were assembled: filtered and capped. | `boolean` |  |  |  |
| `assemblers` | The assemblers that run, comma-separated: each one's contigs are a candidate (flye, hifiasm). <details><summary>Help</summary><small>Every candidate is renamed, polished and checked; `plexembler select` keeps one, by BUSCO's single-copy genes, then the QV, then the contig N50, unless the samplesheet's `assembler` names one. hifiasm runs in its `--ont` mode, for R10 reads.</small></details>| `string` | flye |  |  |
| `ont_polisher` | How the candidates are polished with their species' nanopore reads: medaka, dorado (experimental: a GPU, and Dorado's BAMs), or none. (accepted: `medaka`\|`dorado`\|`none`) <details><summary>Help</summary><small>`dorado` runs `dorado polish` for the species whose `ont` is Dorado's unaligned BAM, and Medaka for the others. It is experimental until it has been tested on a GPU (docs/plan.md).</small></details>| `string` | medaka |  |  |
| `medaka_model` | Medaka's model; by default r1041_e82_400bps_sup_v5.2.0 for R10 reads, r941_min_sup_g507 for R9. | `string` |  |  |  |
| `busco_lineage` | The BUSCO lineage of a species whose samplesheet's busco_lineage is NA: auto_euk to let BUSCO choose. <details><summary>Help</summary><small>When every species' lineage is named, here or in the samplesheet, the lineages are downloaded once, at the start, and every BUSCO run reads them offline; auto_euk lets each BUSCO run choose, and download, its own (docs/usage.md, The network).</small></details>| `string` | auto_euk |  |  |
| `busco_db` | A folder of BUSCO's lineages, downloaded beforehand (`busco --download`), which every BUSCO run reads offline: for runs without network. <details><summary>Help</summary><small>Without it, the lineages are downloaded: once, at the start, when every species' lineage is named (BUSCO_DOWNLOAD, which can run on a cluster's login node); by each BUSCO run, when BUSCO is to choose them (auto_euk). With auto_euk, the folder must hold every lineage BUSCO may choose (`busco --download eukaryota`).</small></details>| `string` |  |  |  |
| `kmer_size` | The k-mers' length, for Merqury's QV and completeness and GenomeScope2. | `integer` | 21 |  |  |

## The pool, split

Each pooled library split between its pool's species, and each species polished with its own short reads (milestone 2).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `deconvolve_mapq` | A read's lowest mapping quality to be given to a species: below, it is ambiguous. | `integer` | 20 |  |  |
| `deconvolve_min_identity` | A read's lowest identity to its species' contig: below, it is a read of another species. <details><summary>Help</summary><small>A read of a region missing from its own species' contigs aligns, unique, to a sister species' copy, 85 to 95 % identical: the identity, not the mapping quality, catches it (docs/plan.md, Decisions).</small></details>| `number` | 0.98 |  |  |
| `polish_reads` | The short reads each species is polished with: auto (its WGS pairs, or its Hi-C reads cut at their junctions when its pool has no WGS library), wgs or hic. (accepted: `auto`\|`wgs`\|`hic`) | `string` | auto |  |  |
| `sr_polisher` | Short-read polishing: Polypolish, then pypolca, kept only if it raises the QV; or none. (accepted: `polypolish,pypolca`\|`none`) | `string` | polypolish,pypolca |  |  |
| `polish_holdout` | The share of each library's pairs kept apart from the polishing, whose k-mers the QV guard counts against. | `number` | 0.1 |  |  |
| `save_split_reads` | Save each species' split reads, of each pooled library. | `boolean` |  |  |  |

## Chromosomes

Each species scaffolded with its own Hi-C pairs, its scaffolds named, and its Hi-C map (milestone 3).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `min_chromosome` | A species without n_chromosomes: the shortest scaffold named a chromosome, in bases. <details><summary>Help</summary><small>When the samplesheet gives a species' n_chromosomes, its longest scaffolds, that many, are its chromosomes; the others are unplaced (docs/output.md, The genome).</small></details>| `integer` | 100000 |  |  |
| `map_resolution` | The finest bin of each species' Hi-C map, in bases; the map is zoomed out from it. | `integer` | 1000 |  |  |
| `skip_map_checks` | Leave out each species' map report, by chromosomix's command line. Left out under conda's profiles, chromosomix having no conda package. <details><summary>Help</summary><small>chromosomix runs in its image (ghcr.io/js2264/chromosomix) alone: under -profile conda, mamba or micromamba the maps' checks are left out, and --skip_map_checks false is refused at the start (docs/usage.md).</small></details>| `boolean` |  |  |  |

## Annotation

Each species' repeats, genes and non-coding RNAs, and each pooled RNA-seq library split between the species (milestone 4).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `repeats` | Each species' repeats: found de novo (RepeatModeler) and masked soft (RepeatMasker), or none. (accepted: `repeatmodeler`\|`none`) | `string` | repeatmodeler |  |  |
| `gene_predictor` | Each species' genes: BRAKER3 with its RNA-seq alignments and --orthodb_proteins as hints, AUGUSTUS ab initio for a species with neither; augustus for AUGUSTUS alone; or none. (accepted: `braker`\|`augustus`\|`none`) <details><summary>Help</summary><small>BRAKER3 predicts with AUGUSTUS's model of --augustus_species, the species' evidence as hints, without training: a yeast genome holds too few genes and introns to train on. With --braker_train, it trains GeneMark and AUGUSTUS on the species itself instead. A species with neither RNA-seq nor proteins is predicted ab initio by AUGUSTUS with --augustus_species.</small></details>| `string` | braker |  |  |
| `augustus_species` | AUGUSTUS's model the genes are predicted with: a species it was trained on (augustus --species=help), as close as can be. | `string` | saccharomyces_cerevisiae_S288C |  |  |
| `braker_train` | BRAKER3 trains its own model on each species (GeneMark-ET/EP/ETP, then AUGUSTUS), instead of predicting with --augustus_species. <details><summary>Help</summary><small>For a species far from any model AUGUSTUS knows, and with enough introns for GeneMark-ET to train on: it fails on a few dozen, as in a yeast's few chromosomes.</small></details>| `boolean` |  |  |  |
| `orthodb_proteins` | Proteins of related species for BRAKER3, such as OrthoDB's partition of the fungi (Fungi.fa.gz). | `string` |  |  |  |
| `codetta_db` | Codetta's profile HMMs: a database, pressed or not (Pfam-A_enone.hmm, from eddylab.org, with its .h3f, .h3i, .h3m and .h3p beside it). Each species' genetic code is then inferred from its genome. <details><summary>Help</summary><small>The code inferred is the one a species' genes are translated with when the samplesheet's genetic_code is NA, and a warning when it differs from the one given (docs/usage.md). Codetta runs in plexembler's image: under conda's profiles, the run refuses it. Without it, a species without genetic_code is translated with table 1.</small></details>| `string` |  |  |  |
| `omamer_db` | OMAmer's database (LUCA.h5, from omabrowser.org): each species' proteins are then checked by OMArk. | `string` |  |  |  |
| `eggnog_db` | eggNOG-mapper's data: a folder holding eggnog.db and eggnog_proteins.dmnd (download_eggnog_data.py). Each species' genes then get eggNOG's names, GO terms, KEGG orthologues and EC numbers. | `string` |  |  |  |
| `interproscan_db` | InterProScan's data: a folder holding its member databases. Each species' proteins are then searched for InterPro's entries and GO terms. | `string` |  |  |  |
| `rfam_cm` | Rfam's covariance models: a folder holding Rfam.cm, pressed (cmpress), and Rfam.clanin. Each species' genome is then searched for Rfam's non-coding RNAs (Infernal's cmscan). | `string` |  |  |  |
| `mito_annotator` | Each species' mitochondrial genes, with the yeast mitochondrial code: MFannot, or none. (accepted: `mfannot`\|`none`) <details><summary>Help</summary><small>MFannot runs in its image: conda's profiles set none, and the run refuses mfannot under them.</small></details>| `string` | mfannot |  |  |

## Expression and tracks

Each species' counts and TPM, genes by RNA-seq libraries, and its coverage tracks (milestone 5).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `rnaseq_strandedness` | The pooled RNA-seq libraries' strandedness: reverse (dUTP, Illumina's stranded kits), forward, or unstranded. (accepted: `reverse`\|`forward`\|`unstranded`) | `string` | reverse |  |  |

## Reports and the browser

Each species' report, and chromosomix's store of the results (milestone 6).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `browser_base` | Where the results will be served (https://.../results/), when they go on a bucket: the store's base, which its relative paths join. <details><summary>Help</summary><small>Without it, the store's paths are relative to it: the results open in chromosomix with their folder connected, or wherever they are served beside it.</small></details>| `string` |  |  |  |

## The closest known genome

Each species' closest genome in a sourmash database, and a dotplot of its genome against it (milestone 6): by default in sourmash's fungal reference genomes, downloaded at the start; off with --skip_closest_genome.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `sourmash_db` | A sourmash database of genomes, a URL or a file: each species' closest genome is found there. By default, sourmash's fungal reference genomes of NCBI's eukaryotes (January 2025, k=51). <details><summary>Help</summary><small>A URL is downloaded once, at the start (SOURMASH_DOWNLOAD); a file is read where it is, without network. The closest genome's sequence, for the dotplot, is then downloaded from NCBI: a species whose sequence cannot be downloaded (no network on the node) gets a warning and no dotplot, and the run goes on (docs/usage.md, The closest known genome).</small></details>| `string` | https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-euks-2025.01/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip |  |  |
| `sourmash_taxonomy` | The database's taxonomy, sourmash's lineages, as CSV (ncbi-eukaryotes.2025.01.lineages.csv) or SQLite (.sqldb), a URL or a file: each match's lineage, by sourmash tax annotate. By default, the lineages of NCBI's eukaryotes (January 2025). <details><summary>Help</summary><small>A URL is downloaded once, at the start, with the database; a file is read where it is; null, in a params file, for none.</small></details>| `string` | https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-euks-2025.01/ncbi-eukaryotes.2025.01.lineages.csv |  |  |
| `sourmash_ksize` | The k-mer size of --sourmash_db's sketches, as its file's name says: 51 for sourmash's current eukaryote databases; 21, 31 or 51 for its GenBank 2022.03 ones. (accepted: `21`\|`31`\|`51`) <details><summary>Help</summary><small>The shorter the k-mers, the further the search reaches: for a yeast's genome, k=51 finds genomes down to about 90 % identity, k=21 down to about 80 %.</small></details>| `integer` | 51 |  |  |
| `skip_closest_genome` | Leave out each species' closest known genome and its dotplot, and so the database's download and the network both need. | `boolean` |  |  |  |

## Ploidy options

Each species' ploidy, heterozygosity and aneuploidy, from its reads on its genome (milestone 6).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `clair3_model` | Clair3's model, one of those its package holds; by default r1041_e82_400bps_sup_v520 for R10 reads, r941_prom_sup_g5014 for R9. | `string` |  |  |  |
| `skip_ploidy` | Leave out each species' ploidy: its chromosomes' copies from depth, its heterozygous sites' allele balance (Clair3, bcftools) and Smudgeplot. | `boolean` |  |  |  |

## Institutional config options

Parameters used to describe centralised config profiles. These should not be edited.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `custom_config_version` | Git commit id for Institutional configs. | `string` | master |  | True |
| `custom_config_base` | Base directory for Institutional configs. <details><summary>Help</summary><small>If you're running offline, Nextflow will not be able to fetch the institutional config files from the internet. If you don't need them, then this is not a problem. If you do need them, you should download the files from the repo and tell Nextflow where to find them with this parameter.</small></details>| `string` | https://raw.githubusercontent.com/nf-core/configs/master |  | True |
| `config_profile_name` | Institutional config name. | `string` |  |  | True |
| `config_profile_description` | Institutional config description. | `string` |  |  | True |
| `config_profile_contact` | Institutional config contact information. | `string` |  |  | True |
| `config_profile_url` | Institutional config URL link. | `string` |  |  | True |

## Generic options

Less common options for the pipeline, typically set in a config file.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `version` | Display version and exit. | `boolean` |  |  | True |
| `publish_dir_mode` | Method used to save pipeline results to output directory. (accepted: `symlink`\|`rellink`\|`link`\|`copy`\|`copyNoFollow`\|`move`) <details><summary>Help</summary><small>The Nextflow `publishDir` option specifies which intermediate files should be saved to the output directory. This option tells the pipeline what method should be used to move these files. See [Nextflow docs](https://www.nextflow.io/docs/latest/process.html#publishdir) for details.</small></details>| `string` | copy |  | True |
| `max_multiqc_email_size` | File size limit when attaching MultiQC reports to summary emails. | `string` | 25.MB |  | True |
| `monochrome_logs` | Do not use coloured log outputs. | `boolean` |  |  | True |
| `multiqc_config` | Custom config file to supply to MultiQC. | `string` |  |  | True |
| `multiqc_logo` | Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file | `string` |  |  | True |
| `multiqc_methods_description` | Custom MultiQC yaml file containing HTML including a methods description. | `string` |  |  |  |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime | `boolean` | True |  | True |
| `trace_report_suffix` | Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss. | `string` |  |  | True |
| `help` | Display the help message. | `['boolean', 'string']` |  |  |  |
| `help_full` | Display the full detailed help message. | `boolean` |  |  |  |
| `show_hidden` | Display hidden parameters in the help message (only works when --help or --help_full are provided). | `boolean` |  |  |  |
