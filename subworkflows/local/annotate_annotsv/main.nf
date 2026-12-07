include { ANNOTSV_ANNOTSV                                     } from '../../../modules/nf-core/annotsv/annotsv/main'
include { CSVTK_CUT                                           } from '../../../modules/nf-core/csvtk/cut/main'
include { GAWK as GAWK_SELECT_ANNOTSV_FIELDS                  } from '../../../modules/nf-core/gawk/main'
include { CSVTK_SORT                                          } from '../../../modules/nf-core/csvtk/sort/main'
include { HTSLIB_BGZIPTABIX                                   } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { BCFTOOLS_ANNOTATE as BCFTOOLS_IMPORT_ANNOTSV_FIELDS } from '../../../modules/nf-core/bcftools/annotate/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_ANNOTSV_HEADER       } from '../../../modules/nf-core/bcftools/view/main'

workflow ANNOTATE_ANNOTSV {
    take:
    ch_vcf                  // channel: [mandatory] [ val(meta), path(vcf) ]
    ch_annotsv_annotations  // channel: [mandatory] [ val(meta), path(annotations directory) ]
    val_annotsv_info_fields // list: validated AnnotSV TSV column names to copy to INFO

    main:
    ANNOTSV_ANNOTSV(
        ch_vcf.map { meta, vcf -> [meta, vcf, [], []] },
        ch_annotsv_annotations,
        [[], []],
        [[], []],
        [[], []],
    )

    // Write one INFO header row per selected annotsv field for bcftools annotate.
    // TODO: Use AnnotSV's VCF INFO definitions for the selected fields once its
    //       VCF export works reliably.
    def header_lines = val_annotsv_info_fields.collect { field ->
        "##INFO=<ID=${field},Number=1,Type=String,Description=\"Annotation sourced from AnnotSV TSV\">"
    }
    ch_annotsv_header = channel.value(header_lines.join('\n'))
        .collectFile(name: 'header.txt', newLine: true)
        .first()

    // Repeat the report's start column for the tabix lookup and the exact POS match.
    def column_names = ['CHROM', 'POS', '~STR', '~INT'] + val_annotsv_info_fields.collect { field -> "+INFO/${field}" }
    ch_annotsv_columns = channel.value(column_names.join('\n'))
        .collectFile(name: 'columns.txt', newLine: true)
        .first()

    CSVTK_CUT(
        ANNOTSV_ANNOTSV.out.tsv,
        'tsv',
        'tsv',
        (['SV_chrom', 'SV_start', 'ID', 'SV_start'] + val_annotsv_info_fields).join(','),
    )

    // Pass only the VCF header to GAWK to avoid decompressing variant records.
    BCFTOOLS_VIEW_ANNOTSV_HEADER(
        ch_vcf.map { meta, vcf -> [meta, vcf, []] },
        [],
        [],
        [],
    )
    ch_gawk_select_annotsv_fields_in = BCFTOOLS_VIEW_ANNOTSV_HEADER.out.vcf
        .join(CSVTK_CUT.out.table, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, vcf_header, tsv -> [meta, [vcf_header, tsv], 'tsv'] }
    GAWK_SELECT_ANNOTSV_FIELDS(
        ch_gawk_select_annotsv_fields_in,
        file("${projectDir}/assets/select_annotsv_fields.awk", checkIfExists: true),
        false,
    )
    CSVTK_SORT(
        GAWK_SELECT_ANNOTSV_FIELDS.out.output,
        'tsv',
        'tsv',
    )
    HTSLIB_BGZIPTABIX(
        CSVTK_SORT.out.sorted.map { meta, tsv -> [meta, tsv, [], []] },
        'compress',
        true,
        'tsv',
    )

    ch_import_annotsv_fields_in = ch_vcf
        .join(HTSLIB_BGZIPTABIX.out.output, failOnMismatch: true, failOnDuplicate: true)
        .join(HTSLIB_BGZIPTABIX.out.index, failOnMismatch: true, failOnDuplicate: true)
        .combine(ch_annotsv_columns)
        .combine(ch_annotsv_header)
        .map { meta, vcf, table, index, columns, header -> [meta, vcf, [], table, index, columns, header, []] }

    BCFTOOLS_IMPORT_ANNOTSV_FIELDS(ch_import_annotsv_fields_in)

    emit:
    vcf = BCFTOOLS_IMPORT_ANNOTSV_FIELDS.out.vcf   // channel: [ val(meta), path(vcf) ]
    tbi = BCFTOOLS_IMPORT_ANNOTSV_FIELDS.out.index // channel: [ val(meta), path(tbi) ]
}
