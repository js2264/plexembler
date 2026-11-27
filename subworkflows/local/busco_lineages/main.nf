//
// BUSCO's lineages, for every BUSCO run of the pipeline (docs/plan.md, M1):
// the folder --busco_db gives; else, when every species' lineage is named (its
// samplesheet's busco_lineage, or --busco_lineage), those lineages downloaded
// once, at the start (nf-core's busco/download), which every BUSCO run then
// reads offline. A lineage BUSCO chooses (auto, auto_euk, auto_prok) is not
// known beforehand: each BUSCO run then downloads what it chooses, as BUSCO
// does.
//

include { BUSCO_DOWNLOAD } from '../../../modules/nf-core/busco/download/main'

workflow BUSCO_LINEAGES {

    take:
    ch_species    // channel: [ val(meta), ... ], each species, meta.busco_lineage its lineage (null for none)
    busco_lineage // string: the lineage of a species without one
    busco_db      // path: BUSCO's lineages, downloaded beforehand; [] to download them

    main:

    // Whether a folder was given, taken now, before any process reads it.
    def given = busco_db as boolean
    def ch_db = channel.value(busco_db)
    if (!given) {
        // The lineages every species asks for, if BUSCO is to choose none.
        def ch_lineages = ch_species
            .map { meta, _files -> meta.busco_lineage ?: busco_lineage }
            .unique()
            .toSortedList()
            .filter { lineages -> lineages.every { lineage -> !(lineage in ['auto', 'auto_euk', 'auto_prok']) } }
            .map { lineages -> lineages.join(' ') }

        //
        // MODULE: those lineages, downloaded once
        //
        BUSCO_DOWNLOAD(ch_lineages)
        ch_db = BUSCO_DOWNLOAD.out.download_dir.ifEmpty([]).first()
    }

    emit:
    db = ch_db // value channel: path(folder), BUSCO's lineages; [] when each BUSCO run downloads its own
}
