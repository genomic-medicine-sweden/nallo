include { ANNOTSV_ANNOTSV                   } from '../../../modules/nf-core/annotsv/annotsv/main'
include { SVDB_QUERY                        } from '../../../modules/nf-core/svdb/query/main'
include { ENSEMBLVEP_VEP as ENSEMBLVEP_SV   } from '../../../modules/nf-core/ensemblvep/vep/main'
include { GAWK as GAWK_EXTRACT_ANNOTSV_FULL } from '../../../modules/nf-core/gawk/main'
include { CSVTK_SORT                        } from '../../../modules/nf-core/csvtk/sort/main'
include { HTSLIB_BGZIPTABIX                 } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { BCFTOOLS_ANNOTATE                 } from '../../../modules/nf-core/bcftools/annotate/main'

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
    ch_annotsv_tsv = channel.empty()

    if (val_annotate_annotsv) {
        ch_vep_indexed = ENSEMBLVEP_SV.out.vcf.join(ENSEMBLVEP_SV.out.tbi, failOnMismatch: true, failOnDuplicate: true)
        ANNOTSV_ANNOTSV(
            ch_vep_indexed.map { meta, vcf, tbi -> [meta, vcf, tbi, []] },
            ch_annotsv_annotations,
            [[], []],
            [[], []],
            [[], []],
        )
        ch_annotsv_tsv = ANNOTSV_ANNOTSV.out.tsv.mix(ANNOTSV_ANNOTSV.out.unannotated_tsv)

        if (val_annotsv_info_fields) {
            def info_fields = val_annotsv_info_fields.split(',').collect { field -> field.trim() }.unique()
            def header_lines = info_fields.collect { field ->
                "##INFO=<ID=${field},Number=1,Type=String,Description=\"Annotation sourced from AnnotSV TSV\">"
            }
            ch_annotsv_header = channel.value(header_lines.join('\n'))
                .collectFile(name: 'header.txt', newLine: true)
                .first()

            GAWK_EXTRACT_ANNOTSV_FULL(
                ANNOTSV_ANNOTSV.out.tsv.map { meta, tsv -> [meta, tsv, 'tsv'] },
                [],
                false,
            )

            def match_columns = [SV_chrom: 'CHROM', SV_start: 'POS', REF: 'REF', ALT: 'ALT', ID: '~ID']
            ch_annotsv_columns = GAWK_EXTRACT_ANNOTSV_FULL.out.output
                .collectFile(newLine: true) { meta, tsv ->
                    def header = tsv.withReader { reader -> reader.readLine() }
                    def tsv_columns = header ? header.split('\t', -1).toList() : match_columns.keySet().toList() + info_fields
                    def missing = (match_columns.keySet().toList() + info_fields) - tsv_columns
                    if (missing) {
                        error("AnnotSV TSV for ${meta.id} is missing columns: ${missing.join(', ')}")
                    }
                    def column_names = tsv_columns.collect { col ->
                        match_columns.get(col) ?: (col in info_fields ? "+INFO/${col}" : '-')
                    }
                    ["${meta.id}.columns.txt", column_names.join('\n')]
                }
                .map { columns -> [columns.name.replaceFirst(/\.columns\.txt$/, ''), columns] }

            CSVTK_SORT(GAWK_EXTRACT_ANNOTSV_FULL.out.output, 'tsv', 'tsv')
            HTSLIB_BGZIPTABIX(
                CSVTK_SORT.out.sorted.map { meta, tsv -> [meta, tsv, [], []] },
                'compress',
                true,
                'tsv',
            )
            BCFTOOLS_ANNOTATE(
                ch_vep_indexed.join(HTSLIB_BGZIPTABIX.out.output, failOnMismatch: true, failOnDuplicate: true).join(HTSLIB_BGZIPTABIX.out.index, failOnMismatch: true, failOnDuplicate: true).map { meta, vcf, tbi, table, index -> [meta.id, meta, vcf, tbi, table, index] }.join(ch_annotsv_columns, failOnMismatch: true, failOnDuplicate: true).combine(ch_annotsv_header).map { _id, meta, vcf, tbi, table, index, columns, header -> [meta, vcf, tbi, table, index, columns, header, []] }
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
