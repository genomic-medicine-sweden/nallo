local key = "NALLO_ANNOTSV_CHROM"
if pcall(function() return header:info_get(key) end) then
    error("Input VCF already declares the reserved INFO tag " .. key)
end
header:add_info({ID=key, Number="1", Type="String", Description="\"Original contig name for AnnotSV import\""})
