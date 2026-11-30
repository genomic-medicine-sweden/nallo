include { ANNOTSV_ANNOTSV                 } from '../../../modules/nf-core/annotsv/annotsv/main'
include { SVDB_QUERY                      } from '../../../modules/nf-core/svdb/query/main'
include { ENSEMBLVEP_VEP as ENSEMBLVEP_SV } from '../../../modules/nf-core/ensemblvep/vep/main'
include { PREPARE_ANNOTSV_ANNOTATIONS     } from '../../../modules/local/prepare_annotsv_annotations/main'
include { HTSLIB_BGZIPTABIX               } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { BCFTOOLS_ANNOTATE               } from '../../../modules/nf-core/bcftools/annotate/main'

workflow ANNOTATE_SVS {
    take:
    ch_vcf // channel: [mandatory] [ val(meta), path(vcf) ]
    ch_fasta // channel: [mandatory] [ val(meta), path(fasta) ]
    ch_sv_dbs // channel: [mandatory] [ val(meta), path(csv) ]
    ch_vep_cache // channel: [mandatory] [ val(meta), path(cache) ]
    val_vep_cache_version // string: [mandatory] default: 116
    ch_vep_extra_files // channel: [mandatory] [ path(files) ]
    val_annotate_annotsv // bool: [mandatory] should AnnotSV annotate family SVs
    ch_annotsv_annotations // channel: [optional] [ val(meta), path(annotations directory) ]
    val_annotsv_info_fields // string: [optional] comma-delimited AnnotSV TSV columns to copy to INFO

    main:
    ch_svdb_in = ch_sv_dbs.multiMap { filename, in_freq_info_key, in_allele_count_info_key, out_freq_info_key, out_allele_count_info_key ->
        vcf_dbs: filename
        in_frqs: in_freq_info_key
        in_occs: in_allele_count_info_key
        out_frqs: out_freq_info_key
        out_occs: out_allele_count_info_key
    }

    // Annotate with SVDB VCF "databases"
    SVDB_QUERY(
        ch_vcf,
        ch_svdb_in.in_occs.toList(),
        ch_svdb_in.in_frqs.toList(),
        ch_svdb_in.out_occs.toList(),
        ch_svdb_in.out_frqs.toList(),
        ch_svdb_in.vcf_dbs.toList(),
        [],
    )

    ENSEMBLVEP_SV(
        SVDB_QUERY.out.vcf.map { meta, vcf -> [meta, vcf, []] },
        "GRCh38",
        "homo_sapiens",
        val_vep_cache_version,
        ch_vep_cache,
        ch_fasta,
        ch_vep_extra_files,
        [[], []],
    )

    ch_annotated_vcf = ENSEMBLVEP_SV.out.vcf
    ch_annotated_tbi = ENSEMBLVEP_SV.out.tbi
    ch_annotsv_tsv = channel.empty()

    if (val_annotsv_info_fields && !val_annotate_annotsv) {
        error("--annotsv_info_fields requires --annotsv_annotations.")
    }

    if (val_annotate_annotsv) {
        def info_fields = []
        if (val_annotsv_info_fields) {
            info_fields = val_annotsv_info_fields.split(',', -1).collect { field -> field.trim() }.unique()
            if (info_fields.any { field -> !(field ==~ /[A-Za-z_][A-Za-z0-9_.]*/) }) {
                error("--annotsv_info_fields must contain a comma-delimited list of valid INFO IDs.")
            }
        }

        ch_vep_indexed = ENSEMBLVEP_SV.out.vcf.join(ENSEMBLVEP_SV.out.tbi, failOnMismatch: true, failOnDuplicate: true)
        ANNOTSV_ANNOTSV(
            ch_vep_indexed.map { meta, vcf, tbi -> [meta, vcf, tbi, []] },
            ch_annotsv_annotations,
            [[], []],
            [[], []],
            [[], []],
        )
        ch_annotsv_tsv = ANNOTSV_ANNOTSV.out.tsv.mix(ANNOTSV_ANNOTSV.out.unannotated_tsv)

        if (info_fields) {
            PREPARE_ANNOTSV_ANNOTATIONS(
                ENSEMBLVEP_SV.out.vcf.join(ANNOTSV_ANNOTSV.out.tsv, failOnMismatch: true, failOnDuplicate: true),
                info_fields.join(','),
                file("${projectDir}/assets/annotsv/prepare_table.awk", checkIfExists: true),
            )
            HTSLIB_BGZIPTABIX(
                PREPARE_ANNOTSV_ANNOTATIONS.out.table.map { meta, table -> [meta, table, [], []] },
                'compress',
                true,
                'tab',
            )
            BCFTOOLS_ANNOTATE(
                ch_vep_indexed.join(HTSLIB_BGZIPTABIX.out.output, failOnMismatch: true, failOnDuplicate: true).join(HTSLIB_BGZIPTABIX.out.index, failOnMismatch: true, failOnDuplicate: true).join(PREPARE_ANNOTSV_ANNOTATIONS.out.definitions, failOnMismatch: true, failOnDuplicate: true).map { meta, vcf, tbi, table, index, columns, header -> [meta, vcf, tbi, table, index, columns, header, []] }
            )
            ch_annotated_vcf = BCFTOOLS_ANNOTATE.out.vcf
            ch_annotated_tbi = BCFTOOLS_ANNOTATE.out.tbi
        }
    }

    emit:
    vcf         = ch_annotated_vcf // channel: [ val(meta), path(vcf) ]
    tbi         = ch_annotated_tbi // channel: [ val(meta), path(tbi) ]
    annotsv_tsv = ch_annotsv_tsv // channel: [ val(meta), path(tsv) ]
}
