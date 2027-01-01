//
// Add allele-specific methylation (METHYL_* fields) to annotated family SNV and SV VCFs
//

include { HTSLIB_BGZIPTABIX   } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { METHALL_ANNOTATEVCF } from '../../../modules/nf-core/methall/annotatevcf/main'

workflow ANNOTATE_VARIANTS_METHYLATION {
    take:
    ch_vcf            // channel: [mandatory] [ val(meta), path(vcf) ] one or more per family, with meta.family_id
    ch_sample_asm     // channel: [mandatory] [ val(meta), path(tsv) ] one per sample, with meta.family_id
    ch_family_regions // channel: [mandatory] [ val(meta), path(tsv) ] one per family, meta.id is the family id
    ch_ped            // channel: [mandatory] [ val(meta), path(ped) ] one per family, meta.id is the family id

    main:
    // Samples sorted so that the order is always the same
    ch_family_asm = ch_sample_asm
        .map { meta, table -> [meta.family_id, [meta.id, table]] }
        .groupTuple()
        .map { family_id, sample_tables -> [family_id, sample_tables.toSorted { a, b -> a[0] <=> b[0] }] }

    // Start from the PED, which every family has. A family has no ASM tables if modkit found no phased reads
    ch_family_tables = ch_ped
        .map { meta, ped -> [meta.id, ped] }
        .join(ch_family_asm, failOnDuplicate: true, remainder: true)
        .join(ch_family_regions.map { meta, report -> [meta.id, report] }, failOnDuplicate: true, remainder: true)

    ch_vcf_tables = ch_vcf
        .map { meta, vcf -> [meta.family_id, meta, vcf] }
        .combine(ch_family_tables, by: 0)
        .branch { _family_id, meta, vcf, ped, sample_tables, report ->
            with_asm: sample_tables
            return [meta, vcf, sample_tables.collect { sample, _table -> sample }, sample_tables.collect { _sample, table -> table }, ped, report, [], []]
            no_asm: true
            return [meta, vcf]
        }

    METHALL_ANNOTATEVCF(
        ch_vcf_tables.with_asm,
        [[id: 'par_regions'], []],
    )

    // VCFs of families without ASM tables are passed on without METHYL_* fields
    HTSLIB_BGZIPTABIX(
        METHALL_ANNOTATEVCF.out.vcf.mix(ch_vcf_tables.no_asm).map { meta, vcf -> [meta, vcf, [], []] },
        'compress',
        true,
        'vcf',
    )

    emit:
    vcf = HTSLIB_BGZIPTABIX.out.output // channel: [ val(meta), path(vcf) ]
    tbi = HTSLIB_BGZIPTABIX.out.index  // channel: [ val(meta), path(tbi) ]
}
