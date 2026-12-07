# Prepare selected AnnotSV columns for bcftools annotate.
BEGIN {
	OFS = FS
	count = split("SV_chrom,SV_start,ID,SV_start," fields, selected, ",")
	print "CHROM", "POS", "ID", "MATCH_POS", "INFO/" gensub(/,/, OFS "INFO/", "g", fields)
}

# Read only the VCF header to resolve chromosome names.
ARGIND == 1 {
	if (match($0, /^##contig=<ID=([^,>]+)/, entry)) {
		contigs[entry[1]] = 1
	}
	if (/^#CHROM/) {
		nextfile
	}
	next
}

FNR == 1 {
	for (i = 1; i <= NF; i++) {
		if (! ($i in column)) {
			column[$i] = i
		}
	}
	for (i = 1; i <= count; i++) {
		if (! (selected[i] in column)) {
			print "AnnotSV import: missing TSV column " selected[i] > "/dev/stderr"
			exit 1
		}
	}
	next
}

{
	chrom = $(column["SV_chrom"])
	alias = chrom ~ /^chr/ ? substr(chrom, 4) : "chr" chrom
	if (! (chrom in contigs) && alias in contigs) {
		chrom = alias
	}

	row = chrom
	for (i = 2; i <= count; i++) {
		value = $(column[selected[i]])
		if (i > 4) {
			if (value == "" || value == "NA") {
				value = "."
			}
			# Encode commas so each TSV cell stays one VCF INFO value.
			gsub(/,/, "%2C", value)
		}
		row = row OFS value
	}
	print row
}
