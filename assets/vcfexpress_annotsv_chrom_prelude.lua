header:add_info({ID="NALLO_ANNOTSV_CHROM", Number="1", Type="String", Description="\"Original contig name for AnnotSV import\""})
header:add_info({ID="NALLO_ANNOTSV_POS", Number="1", Type="Integer", Description="\"Original VCF position for AnnotSV import\""})
header:add_info({ID="NALLO_ANNOTSV_RECORD", Number="1", Type="Integer", Description="\"Unique record number within the input VCF for AnnotSV import\""})

local record_number = 0

function next_annotsv_record_number()
    record_number = record_number + 1
    return record_number
end
