# Format projected AnnotSV TSV columns for bcftools annotate.
BEGIN {
	OFS = FS
}

FNR == 1 { next }

{
	if (! match($1, /(^|;)NALLO_ANNOTSV_CHROM=([^;]+)(;|$)/, entry)) {
		print "AnnotSV import: missing source contig on line " FNR > "/dev/stderr"
		exit 1
	}

	chrom = entry[2]
	# Restore the VCF spelling only for rows on the same contig.
	if ($2 != chrom && $2 != "chr" chrom && "chr" $2 != chrom) {
		next
	}

	row = chrom OFS $3 OFS $4 OFS $5
	for (i = 6; i <= NF; i++) {
		value = $i
		if (value == "" || value == "NA") {
			value = "."
		}
		# Encode commas so each TSV cell stays one VCF INFO value.
		gsub(/,/, "%2C", value)
		row = row OFS value
	}
	print row
}
