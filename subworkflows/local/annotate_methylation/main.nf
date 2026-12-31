include { BEDTOOLS_SORT     } from '../../../modules/nf-core/bedtools/sort/main'
include { HTSLIB_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { METHALL_ANNOTATE  } from '../../../modules/nf-core/methall/annotate/main'
include { METHALL_ASM       } from '../../../modules/nf-core/methall/asm/main'
include { METHALL_REPORT    } from '../../../modules/nf-core/methall/report/main'

workflow ANNOTATE_METHYLATION {
    take:
    ch_methbat_profiles // channel: [optional]  [ val(meta), path(tsv) ]
    ch_modkit_dmr       // channel: [optional]  [ val(meta), path(bed) ]
    ch_cpg_counts       // channel: [optional]  [ val(meta), path(bed) ] CpGs per region, required with ch_modkit_dmr
    ch_map              // channel: [mandatory] [ val(meta), path(tsv) ]
    ch_par_regions      // channel: [mandatory] [ val(meta), path(bed) ]
    ch_ped              // channel: [mandatory] [ val(meta), path(ped) ] one per family, meta.id is the family id
    ch_phased_snvs      // channel: [mandatory] [ val(meta), path(vcf) ] one per family, meta.id is the family id

    main:
    // One table per family and caller
    ch_annotate_input = ch_methbat_profiles
        .map { meta, profile -> [[id: meta.family_id, methylation_caller: 'methbat'], meta.id, profile] }
        .mix(
            ch_modkit_dmr.map { meta, dmr -> [[id: meta.family_id, methylation_caller: 'modkit'], meta.id, dmr] }
        )
        .groupTuple()
        .combine(ch_map)
        .multiMap { meta, samples, values, meta_map, map ->
            values: [meta, samples, values]
            map: [meta_map, map]
        }

    METHALL_ANNOTATE(
        ch_annotate_input.values,
        ch_annotate_input.map,
    )

    // One allele-specific methylation table per sample, with phase blocks from the phased SNVs of the family
    ch_asm_input = ch_methbat_profiles
        .map { meta, profile -> [meta, profile, []] }
        .mix(
            ch_modkit_dmr.combine(ch_cpg_counts).map { meta, dmr, _meta_counts, counts -> [meta, dmr, counts] }
        )
        .map { meta, values, counts -> [meta.family_id, meta, values, counts] }
        .combine(ch_phased_snvs.map { meta, vcf -> [meta.id, vcf] }, by: 0)
        .combine(ch_map)
        .combine(ch_par_regions)
        .multiMap { _family_id, meta, values, counts, vcf, meta_map, map, meta_par, par ->
            values: [meta, meta.id, meta.sex, values, vcf]
            map: [meta_map, map]
            cpg_counts: [meta, counts]
            par_regions: [meta_par, par]
        }

    METHALL_ASM(
        ch_asm_input.values,
        ch_asm_input.map,
        ch_asm_input.cpg_counts,
        ch_asm_input.par_regions,
    )

    // One report per family, samples sorted so that the column order is always the same
    ch_report_input = METHALL_ASM.out.tsv
        .map { meta, table -> [[id: meta.family_id], [meta.id, table]] }
        .groupTuple()
        .join(ch_ped.map { meta, ped -> [[id: meta.id], ped] }, failOnDuplicate: true)
        .map { meta, sample_tables, ped ->
            def sorted_tables = sample_tables.toSorted { a, b -> a[0] <=> b[0] }
            [meta, sorted_tables.collect { sample, _table -> sample }, sorted_tables.collect { _sample, table -> table }, ped, []]
        }

    METHALL_REPORT(
        ch_report_input
    )

    // The report keeps the order of the input regions, tabix needs them sorted
    BEDTOOLS_SORT(
        METHALL_REPORT.out.bed,
        [],
        'bed',
    )

    HTSLIB_BGZIPTABIX(
        BEDTOOLS_SORT.out.sorted.map { meta, bed -> [meta, bed, [], []] },
        'compress',
        true,
        'bed',
    )

    emit:
    methylation_annotation = METHALL_ANNOTATE.out.tsv     // channel: [ val(meta), path(tsv) ]
    sample_asm             = METHALL_ASM.out.tsv          // channel: [ val(meta), path(tsv) ]
    family_regions_tsv     = METHALL_REPORT.out.tsv       // channel: [ val(meta), path(tsv) ]
    family_regions_bed     = HTSLIB_BGZIPTABIX.out.output // channel: [ val(meta), path(bed.gz) ]
    family_regions_index   = HTSLIB_BGZIPTABIX.out.index  // channel: [ val(meta), path(tbi) ]
}
