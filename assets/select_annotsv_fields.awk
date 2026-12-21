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
	# That row uses the mate's contig and position but copies the source
	# INFO, including NALLO_ANNOTSV_CHROM. Here we skip these records:
	if ($2 != chrom && $2 != "chr" chrom && "chr" $2 != chrom) {
		next
	}
	# Use the original position even when AnnotSV rescues a mate on the same contig.
	if (! match($1, /(^|;)NALLO_ANNOTSV_POS=([1-9][0-9]*)(;|$)/, entry)) {
		print("AnnotSV import: missing or invalid source position on line " FNR) > "/dev/stderr"
		exit 1
	}
	pos = entry[2]
	if (! match($1, /(^|;)NALLO_ANNOTSV_RECORD=([1-9][0-9]*)(;|$)/, entry)) {
		print("AnnotSV import: missing or invalid source record number on line " FNR) > "/dev/stderr"
		exit 1
	}
	record_number = entry[2]
	# Build and clean up TSV rows:
	row = chrom OFS pos OFS record_number
	for (i = 3; i <= NF; i++) {
		value = $i
		# Encode missing values as "."
		if (value == "" || value == "NA") {
			value = "."
		}
		# Escape literal punctuation before inserting VCF list separators.
		# Escape '%' first so literal text cannot mimic an escape.
		gsub(/%/, "%25", value)
		gsub(/ /, "%20", value)
		gsub(/:/, "%3A", value)
		gsub(/=/, "%3D", value)
		gsub(/,/, "%2C", value)
		gsub(/;/, ",", value)
		row = row OFS value
	}
	print row
}
