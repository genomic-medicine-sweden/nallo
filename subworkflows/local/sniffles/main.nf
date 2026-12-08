include { SNIFFLES as RUN_SNIFFLES } from '../../../modules/nf-core/sniffles/main'
include { SNIFFLES as RUN_SNIFFLES_JOINT } from '../../../modules/nf-core/sniffles/main'

workflow SNIFFLES {
    take:
    ch_bam_bai        // channel: [mandatory] [ val(meta), path(bam), path(bai) ]
    ch_fasta          // channel: [mandatory] [ val(meta), path(fasta) ]
    ch_tandem_repeats // channel:  [optional] [ val(meta), path(bed) ]

    main:

    ch_family_counts = ch_bam_bai
            .map { meta, _bam, _bai -> [meta.family_id, meta.id] }
            .groupTuple()
            .map { family_id, sample_ids -> [family_id, sample_ids.unique().size()] }

        ch_bams = ch_bam_bai
            .map { meta, bam, bai -> [meta.family_id, meta, bam, bai] }
            .combine(ch_family_counts, by: 0)

        ch_sniffles_input = ch_bams.multiMap { _family_id, meta, bam, bai, family_size ->
            bam_bai: [meta, bam, bai, [],[]]
            vcf: family_size == 1
            snf: family_size > 1
            }

    RUN_SNIFFLES(
        ch_sniffles_input.bam_bai,
        ch_fasta,
        ch_tandem_repeats,
        ch_sniffles_input.vcf,
        ch_sniffles_input.snf,
    )

    ch_family_snfs = RUN_SNIFFLES.out.snf
        .map { meta, snf -> [[id: meta.family_id, family_id: meta.family_id], [meta.id, snf]] }
        .groupTuple()
        .map { family_meta, id_snf_pairs ->
            def sorted_pairs = id_snf_pairs.sort { left, right ->
                left[0] <=> right[0]
            }
            [
                family_meta + [sample_ids: sorted_pairs.collect { it[0] }],
                sorted_pairs.collect { _id, snf -> snf },
            ]
        }

    RUN_SNIFFLES_JOINT(
        ch_family_snfs.map { meta, snfs -> [meta, snfs, [], [], []] },
        ch_fasta,
        ch_tandem_repeats,
        true,
        false,
    )

    emit:
    vcf = RUN_SNIFFLES.out.vcf
        .map { meta, vcf -> [meta + [sv_caller: 'sniffles', needs_reheader: true, skip_vep_prep: false], vcf] } // channel: [ val(meta), path(vcf) ]
        .mix(RUN_SNIFFLES_JOINT.out.vcf.map { meta, vcf -> [meta + [sv_caller: 'sniffles', needs_reheader: false, needs_header_repair: true, skip_vep_prep: false], vcf]}) //channel: [ val(meta), path(vcf) ]
}
