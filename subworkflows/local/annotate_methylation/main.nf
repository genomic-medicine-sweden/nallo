include { ANNOTATE_METHYLATION_REGIONS } from '../../../modules/local/annotate_methylation_regions/main'

workflow ANNOTATE_METHYLATION {
    take:
    ch_methbat_profiles // channel: [optional]  [ val(meta), path(tsv) ]
    ch_modkit_dmr       // channel: [optional]  [ val(meta), path(bed) ]
    ch_regions          // channel: [mandatory] [ val(meta), path(tsv) ]
    ch_map              // channel: [mandatory] [ val(meta), path(tsv) ]

    main:
    // One table per family and caller
    ch_annotate_input = ch_methbat_profiles
        .map { meta, profile -> [[id: meta.family_id, methylation_caller: 'methbat'], meta.id, profile] }
        .mix(
            ch_modkit_dmr.map { meta, dmr -> [[id: meta.family_id, methylation_caller: 'modkit'], meta.id, dmr] }
        )
        .groupTuple()
        .combine(ch_regions)
        .combine(ch_map)
        .multiMap { meta, samples, values, meta_regions, regions, meta_map, map ->
            values: [meta, samples, values]
            regions: [meta_regions, regions]
            map: [meta_map, map]
        }

    ANNOTATE_METHYLATION_REGIONS(
        ch_annotate_input.values,
        ch_annotate_input.regions,
        ch_annotate_input.map,
    )

    emit:
    methylation_annotation = ANNOTATE_METHYLATION_REGIONS.out.tsv // channel: [ val(meta), path(tsv) ]
}
