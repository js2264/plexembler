//
// sourmash's database of genomes and its taxonomy, which each species' closest
// known genome is found in (docs/plan.md, M6): each a URL, downloaded once, at
// the start (nf-core's aria2), or a file, read where it is. By default,
// sourmash's fungal reference genomes of NCBI's eukaryotes (January 2025,
// k=51) and their lineages (nextflow.config).
//
// A subworkflow of one module, for the choice its nf-test checks: nf-core's
// lint warns that it includes fewer than two.
//

include { ARIA2 as SOURMASH_DOWNLOAD } from '../../../modules/nf-core/aria2/main'

workflow SOURMASH_DATABASE {

    take:
    sourmash_db       // string: the database, a URL or a file
    sourmash_taxonomy // string: its taxonomy (sourmash's lineages), a URL or a file; null for none

    main:

    // Each one given, and those that are URLs, taken now.
    def sources = [database: sourmash_db, taxonomy: sourmash_taxonomy]
        .findAll { _name, source -> source }
    def urls = sources
        .findAll { _name, source -> source.toString().matches('(?i)(https?|ftp)://\\S+') }

    //
    // MODULE: each URL downloaded, once
    //
    SOURMASH_DOWNLOAD(channel.fromList(urls.collect { name, url -> [[id: name], url] }))
    def ch_downloaded = SOURMASH_DOWNLOAD.out.downloaded_file

    // Each one, a value channel that every species' search reads: downloaded,
    // or the file given; [] for none.
    def ch_db = channel.value([])
    if (urls.database) {
        ch_db = ch_downloaded
            .filter { meta, _file -> meta.id == 'database' }
            .map { _meta, file -> file }
            .first()
    }
    else if (sources.database) {
        ch_db = channel.value(file(sources.database, checkIfExists: true))
    }

    def ch_taxonomy = channel.value([])
    if (urls.taxonomy) {
        ch_taxonomy = ch_downloaded
            .filter { meta, _file -> meta.id == 'taxonomy' }
            .map { _meta, file -> file }
            .first()
    }
    else if (sources.taxonomy) {
        ch_taxonomy = channel.value(file(sources.taxonomy, checkIfExists: true))
    }

    emit:
    db       = ch_db       // value channel: path(file), the database; [] for none
    taxonomy = ch_taxonomy // value channel: path(file), its taxonomy; [] for none
}
