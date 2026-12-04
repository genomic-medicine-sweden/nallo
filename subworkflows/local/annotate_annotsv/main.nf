include { ANNOTSV_ANNOTSV                                     } from '../../../modules/nf-core/annotsv/annotsv/main'
include { VCFEXPRESS as VCFEXPRESS_ADD_ANNOTSV_KEY            } from '../../../modules/nf-core/vcfexpress/main'
include { GAWK as GAWK_SELECT_ANNOTSV_FIELDS                  } from '../../../modules/nf-core/gawk/main'
include { CSVTK_SORT                                          } from '../../../modules/nf-core/csvtk/sort/main'
include { HTSLIB_BGZIPTABIX                                   } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { BCFTOOLS_ANNOTATE as BCFTOOLS_IMPORT_ANNOTSV_FIELDS } from '../../../modules/nf-core/bcftools/annotate/main'
include { BCFTOOLS_ANNOTATE as BCFTOOLS_STRIP_ANNOTSV_KEY     } from '../../../modules/nf-core/bcftools/annotate/main'

workflow ANNOTATE_ANNOTSV {
    take:
    ch_vcf                  // channel: [mandatory] [ val(meta), path(vcf) ]
    ch_annotsv_annotations  // channel: [mandatory] [ val(meta), path(annotations directory) ]
    val_annotsv_info_fields // list: validated AnnotSV TSV column names to copy to INFO

    main:
    VCFEXPRESS_ADD_ANNOTSV_KEY(
        ch_vcf,
        file("${projectDir}/assets/vcfexpress_annotsv_key_prelude.lua", checkIfExists: true),
        'vcf.gz',
    )
    ch_annotsv_input = VCFEXPRESS_ADD_ANNOTSV_KEY.out.vcf.map { meta, vcf -> [meta, vcf, [], []] }
    ANNOTSV_ANNOTSV(
        ch_annotsv_input,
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

    // Define the columns to match on and INFO fields to import with bcftools annotate.
    def column_names = ['CHROM', 'POS', '~STR'] + val_annotsv_info_fields.collect { field -> "+INFO/${field}" }
    ch_annotsv_columns = channel.value(column_names.join('\n'))
        .collectFile(name: 'columns.txt', newLine: true)
        .first()

    // Pair each family VCF carrying temporary record keys with its AnnotSV report.
    // Pass the selected INFO fields in metadata so GAWK can build the import TSV.
    def selected_fields = val_annotsv_info_fields.join(',')
    ch_gawk_select_annotsv_fields_in = VCFEXPRESS_ADD_ANNOTSV_KEY.out.vcf
        .join(ANNOTSV_ANNOTSV.out.tsv, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, vcf, tsv -> [meta + [annotsv_info_fields: selected_fields], [vcf, tsv], 'tsv'] }

    GAWK_SELECT_ANNOTSV_FIELDS(
        ch_gawk_select_annotsv_fields_in,
        file("${projectDir}/assets/select_annotsv_fields.awk", checkIfExists: true),
        false,
    )
    CSVTK_SORT(
        GAWK_SELECT_ANNOTSV_FIELDS.out.output.map { meta, tsv -> [meta - meta.subMap(['annotsv_info_fields']), tsv] },
        'tsv',
        'tsv',
    )
    HTSLIB_BGZIPTABIX(
        CSVTK_SORT.out.sorted.map { meta, tsv -> [meta, tsv, [], []] },
        'compress',
        true,
        'tsv',
    )

    ch_import_annotsv_fields_in = VCFEXPRESS_ADD_ANNOTSV_KEY.out.vcf
        .join(HTSLIB_BGZIPTABIX.out.output, failOnMismatch: true, failOnDuplicate: true)
        .join(HTSLIB_BGZIPTABIX.out.index, failOnMismatch: true, failOnDuplicate: true)
        .combine(ch_annotsv_columns)
        .combine(ch_annotsv_header)
        .map { meta, vcf, table, index, columns, header -> [meta, vcf, [], table, index, columns, header, []] }

    BCFTOOLS_IMPORT_ANNOTSV_FIELDS(ch_import_annotsv_fields_in)

    ch_strip_annotsv_key_in = BCFTOOLS_IMPORT_ANNOTSV_FIELDS.out.vcf
        .join(BCFTOOLS_IMPORT_ANNOTSV_FIELDS.out.index, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, vcf, tbi -> [meta, vcf, tbi, [], [], [], [], []] }

    BCFTOOLS_STRIP_ANNOTSV_KEY(
        ch_strip_annotsv_key_in
    )

    emit:
    vcf = BCFTOOLS_STRIP_ANNOTSV_KEY.out.vcf   // channel: [ val(meta), path(vcf) ]
    tbi = BCFTOOLS_STRIP_ANNOTSV_KEY.out.index // channel: [ val(meta), path(tbi) ]
}
