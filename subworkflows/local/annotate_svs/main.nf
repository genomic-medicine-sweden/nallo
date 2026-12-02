include { ANNOTSV_ANNOTSV                                     } from '../../../modules/nf-core/annotsv/annotsv/main'
include { SVDB_QUERY                                          } from '../../../modules/nf-core/svdb/query/main'
include { ENSEMBLVEP_VEP as ENSEMBLVEP_SV                     } from '../../../modules/nf-core/ensemblvep/vep/main'
include { VCFEXPRESS as VCFEXPRESS_ADD_ANNOTSV_KEY            } from '../../../modules/nf-core/vcfexpress/main'
include { GAWK as GAWK_SELECT_ANNOTSV_FIELDS                  } from '../../../modules/nf-core/gawk/main'
include { CSVTK_SORT                                          } from '../../../modules/nf-core/csvtk/sort/main'
include { HTSLIB_BGZIPTABIX                                   } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { BCFTOOLS_ANNOTATE as BCFTOOLS_IMPORT_ANNOTSV_FIELDS } from '../../../modules/nf-core/bcftools/annotate/main'
include { BCFTOOLS_ANNOTATE as BCFTOOLS_STRIP_ANNOTSV_KEY     } from '../../../modules/nf-core/bcftools/annotate/main'

workflow ANNOTATE_SVS {
    take:
    ch_vcf                  // channel: [mandatory] [ val(meta), path(vcf) ]
    ch_fasta                // channel: [mandatory] [ val(meta), path(fasta) ]
    ch_sv_dbs               // channel: [mandatory] [ val(meta), path(csv) ]
    ch_vep_cache            // channel: [mandatory] [ val(meta), path(cache) ]
    val_vep_cache_version   // string: [mandatory] default: 116
    ch_vep_extra_files      // channel: [mandatory] [ path(files) ]
    val_annotate_annotsv    // bool: [mandatory] should AnnotSV annotate family SVs
    ch_annotsv_annotations  // channel: [optional] [ val(meta), path(annotations directory) ]
    val_annotsv_info_fields // string: validated comma-delimited AnnotSV TSV column names to copy to INFO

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

    if (val_annotate_annotsv) {
        if (val_annotsv_info_fields) {
            VCFEXPRESS_ADD_ANNOTSV_KEY(
                ENSEMBLVEP_SV.out.vcf,
                file("${projectDir}/assets/vcf_express_annotsv_key_prelude.lua", checkIfExists: true),
                'vcf.gz',
            )
            ch_annotsv_input = VCFEXPRESS_ADD_ANNOTSV_KEY.out.vcf.map { meta, vcf -> [meta, vcf, [], []] }
        }
        else {
            ch_annotsv_input = ENSEMBLVEP_SV.out.vcf
                .join(ENSEMBLVEP_SV.out.tbi, failOnMismatch: true, failOnDuplicate: true)
                .map { meta, vcf, tbi -> [meta, vcf, tbi, []] }
        }
        ANNOTSV_ANNOTSV(
            ch_annotsv_input,
            ch_annotsv_annotations,
            [[], []],
            [[], []],
            [[], []],
        )

        if (val_annotsv_info_fields) {
            // Write one INFO header row per selected annotsv field for bcftools annotate.
            // TODO: Use AnnotSV's VCF INFO definitions for the selected fields once its
            //       VCF export works reliably.
            def info_fields = val_annotsv_info_fields.split(',').collect { field -> field.trim() }.unique()
            def header_lines = info_fields.collect { field ->
                "##INFO=<ID=${field},Number=1,Type=String,Description=\"Annotation sourced from AnnotSV TSV\">"
            }
            ch_annotsv_header = channel.value(header_lines.join('\n'))
                .collectFile(name: 'header.txt', newLine: true)
                .first()

            // Define the columns to match on and INFO fields to import with bcftools annotate.
            def column_names = ['CHROM', 'POS', '~STR'] + info_fields.collect { field -> "+INFO/${field}" }
            ch_annotsv_columns = channel.value(column_names.join('\n'))
                .collectFile(name: 'columns.txt', newLine: true)
                .first()

            // Check that each non-empty AnnotSV report has the match and selected annotation columns.
            // Pass empty reports through so the import can produce a table with just a header.
            def required_columns = ['Annotation_mode', 'INFO'] + info_fields
            ch_annotsv_for_import = ANNOTSV_ANNOTSV.out.tsv.map { meta, tsv ->
                def header = tsv.withReader { reader -> reader.readLine() }
                if (header) {
                    def missing = required_columns - header.split('\t', -1).toList()
                    if (missing) {
                        error("AnnotSV TSV for ${meta.id} is missing columns: ${missing.join(', ')}")
                    }
                }
                [meta, tsv]
            }

            // Pair each family VCF carrying temporary record keys with its AnnotSV report.
            // Pass the selected INFO fields in metadata so GAWK can build the import TSV.
            def selected_fields = info_fields.join(',')
            ch_gawk_select_annotsv_fields_in = VCFEXPRESS_ADD_ANNOTSV_KEY.out.vcf
                .join(ch_annotsv_for_import, failOnMismatch: true, failOnDuplicate: true)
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

            ch_annotated_vcf = BCFTOOLS_STRIP_ANNOTSV_KEY.out.vcf
            ch_annotated_tbi = BCFTOOLS_STRIP_ANNOTSV_KEY.out.index
        }
    }

    emit:
    vcf = ch_annotated_vcf // channel: [ val(meta), path(vcf) ]
    tbi = ch_annotated_tbi // channel: [ val(meta), path(tbi) ]
}
