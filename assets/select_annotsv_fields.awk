# Format projected AnnotSV TSV columns for bcftools annotate.
BEGIN {
	OFS = FS
}

# Skip TSV header:
FNR == 1 {
	next
}

{
	# AnnotSV strips chr-prefix from e.g. standard hg38 contig names in its
	# own contig names. Here we replace the AnnotSV contig name with the
	# contig/CHROM from the original SV VCF:
	if (! match($1, /(^|;)NALLO_ANNOTSV_CHROM=([^;]+)(;|$)/, entry)) {
		print("AnnotSV import: missing source contig on line " FNR) > "/dev/stderr"
		exit 1
	}
	chrom = entry[2]
	# AnnotSV can reconstruct a missing mate for an interchromosomal BND.
	# That row uses the mate's contig and position but copies the source INFO,
	# including NALLO_ANNOTSV_CHROM. Skip it to avoid assigning the mate's
	# position to the source contig when restoring the original VCF spelling.
	if ($2 != chrom && $2 != "chr" chrom && "chr" $2 != chrom) {
		next
	}
	# Build and clean up TSV rows:
	row = chrom OFS $3 OFS $4 OFS $5
	for (i = 6; i <= NF; i++) {
		value = $i
		# Encode missing values as "."
		if (value == "" || value == "NA") {
			value = "."
		}
		# Encode commas so each TSV cell stays one VCF INFO value.
		gsub(/,/, "%2C", value)
		row = row OFS value
	}
	print row
}
