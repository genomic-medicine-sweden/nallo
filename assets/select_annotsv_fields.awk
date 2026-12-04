# Match whole-variant AnnotSV TSV rows to the SV VCF by CHROM, POS, and ID.
BEGIN {
	OFS = FS
	count = split(fields, selected, ",")
	print "CHROM", "POS", "ID", "MATCH_POS", "INFO/" (gensub(/,/, OFS "INFO/", "g", fields))
}

# VCF CHROM and POS are matched with the AnnotSV TSV SV_chrom and SV_start.
# AnnotSV can omit the chr prefix. Keep the original VCF CHROM name for tabix.
xA {
	print
}

ARGIND == 1 {
	if (/^#/) {
		next
	}
	# Index VCF records by CHROM, POS, and ID to verify that each TSV row matches one record.
	# We're assuming here that all VCF records can uniquely be identified by combining these three.
	key = match_key($1, $2, $3)
	vcf_count[key]++
	vcf_chrom[key] = $1
	next
}

# Map TSV header names to column numbers and check the requested annotation columns.
! header {
	for (i = 1; i <= NF; i++) {
		if (! ($i in column)) {
			column[$i] = i
		}
	}
	# Check match cols are present in TSV:
	if (! ("SV_chrom" in column && "SV_start" in column && "ID" in column)) {
		fail("Missing one or more matching columns: SV_chrom, SV_start, ID")
	}
	# Check if user-selected annotations exist in TSV:
	for (i = 1; i <= count; i++) {
		if (! (selected[i] in column)) {
			fail("Missing selected annotation column: " selected[i])
		}
	}
	header = 1
	next
}

{
	pos = $(column["SV_start"])
	id = $(column["ID"])
	key = match_key($(column["SV_chrom"]), pos, id)
	chrom = vcf_chrom[key]
	# Count TSV rows without a unique VCF match by CHROM, POS, and ID.
	if (vcf_count[key] != 1) {
		unmatched++
		next
	}
	# Check if match key has already been seen and skip all associated records:
	if (key in rows) {
		ambiguous[key] = 1
		next
	}
	row = chrom OFS pos OFS id OFS pos
	for (i = 1; i <= count; i++) {
		value = $(column[selected[i]])
		row = row OFS format_vcf_info_value(value)
	}
	rows[key] = row
}

END {
	if (! failed) {
		for (key in rows) {
			if (key in ambiguous) {
				skipped++
			} else {
				print rows[key]
			}
		}
		if (skipped) {
			print("Warning: skipping " skipped " AnnotSV record keys with multiple full rows") > "/dev/stderr"
		}
		if (unmatched) {
			print("Warning: skipping " unmatched " AnnotSV rows without a unique VCF match") > "/dev/stderr"
		}
	}
}


function fail(message)
{
	print("AnnotSV import: " message " (" FILENAME ")") > "/dev/stderr"
	failed = 1
	exit 1
}

function format_vcf_info_value(value)
{
	# Format AnnotSV TSV cell to a valid VCF INFO value.
	# 1. Use . for missing values.
	# 2. Replace every comma with %2C to avoid literal commas
	#    being processed as list separators by e.g. bcftools
	if (value == "" || value == "NA") {
		return "."
	}
	gsub(/,/, "%2C", value)
	return value
}

# Create match key to link VCF records to AnnotSV TSV records
function match_key(chrom, pos, id)
{
	sub(/^chr/, "", chrom)
	return (chrom SUBSEP pos SUBSEP id)
}
