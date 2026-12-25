include { ANNOTATE_ANNOTSV                } from '../annotate_annotsv/main'
include { SVDB_QUERY                      } from '../../../modules/nf-core/svdb/query/main'
include { ENSEMBLVEP_VEP as ENSEMBLVEP_SV } from '../../../modules/nf-core/ensemblvep/vep/main'

workflow ANNOTATE_SVS {
    take:
    ch_vcf                  // channel: [mandatory] [ val(meta), path(vcf) ]
    ch_fasta                // channel: [mandatory] [ val(meta), path(fasta) ]
    ch_sv_dbs               // channel: [mandatory] [ val(meta), path(csv) ]
    ch_vep_cache            // channel: [mandatory] [ val(meta), path(cache) ]
    val_vep_cache_version   // string: [mandatory] default: 116
    ch_vep_extra_files      // channel: [mandatory] [ path(files) ]
    ch_vep_options_sv       // channel: [mandatory] val(options) VEP options from the --vep_files samplesheet for SVs
    val_annotate_annotsv    // bool: [mandatory] should AnnotSV annotate family SVs
    ch_annotsv_annotations  // channel: [optional] [ val(meta), path(annotations directory) ]
    val_annotsv_info_fields // list: validated AnnotSV TSV column names to copy to INFO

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
        // VEP options are passed through meta to ext.args, and removed from meta after annotation
        SVDB_QUERY.out.vcf.combine(ch_vep_options_sv).map { meta, vcf, options -> [meta + [vep_options: options], vcf, []] },
        "GRCh38",
        "homo_sapiens",
        val_vep_cache_version,
        ch_vep_cache,
        ch_fasta,
        ch_vep_extra_files,
        [[], []],
    )

    ch_annotated_vcf = ENSEMBLVEP_SV.out.vcf.map { meta, vcf -> [meta - meta.subMap('vep_options'), vcf] }
    ch_annotated_tbi = ENSEMBLVEP_SV.out.tbi.map { meta, tbi -> [meta - meta.subMap('vep_options'), tbi] }

    if (val_annotate_annotsv) {
        ANNOTATE_ANNOTSV(
            ch_annotated_vcf,
            ch_annotsv_annotations,
            val_annotsv_info_fields,
        )
        ch_annotated_vcf = ANNOTATE_ANNOTSV.out.vcf
        ch_annotated_tbi = ANNOTATE_ANNOTSV.out.tbi
    }

    emit:
    vcf = ch_annotated_vcf // channel: [ val(meta), path(vcf) ]
    tbi = ch_annotated_tbi // channel: [ val(meta), path(tbi) ]
}
