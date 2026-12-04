# Build a tab-separated annotation table for bcftools annotate from two input files.
#
# 1. Read SV VCF first. Map each record's original CHROM and POS to its NALLO_ANNOTSV_KEY.
#    These coordinates let bcftools annotate find the record even when AnnotSV
#    reports a different position.
#
# 2. Read the AnnotSV TSV report next. For each eligible full row, use the copied NALLO_ANNOTSV_KEY
#    in INFO to look up the original VCF coordinates and append the selected annotations.
#    E.g. If NALLO_ANNOTSV_KEY=42 maps to chr1:100 and has ACMG_class=3, write chr1, 100, 42, and 3.
BEGIN {
	OFS = FS
	count = split(fields, selected, ",")
	print "CHROM", "POS", "KEY", "INFO/" (gensub(/,/, OFS "INFO/", "g", fields))
}

# Read the SV VCF first and map each unique temp INFO/NALLO_ANNOTSV_KEY to its original VCF CHROM and POS.
ARGIND == 1 {
	if (/^#/ || ! NF) {
		next
	}
	key = extract_annotsv_key_from_info($8)
	if (key == "" || key in coordinates) {
		fail("Missing or repeated key in VCF record " FNR)
	}
	# Carry over original VCF coordinates to the final annotation table
	# so bcftools annotate can find rows through the tabix index.
	coordinates[key] = $1 OFS $2
	next
}

# Map AnnotSV TSV header colnames to column numbers, then advance to the first data row.
! header {
	for (i = 1; i <= NF; i++) {
		column[$i] = i
	}
	header = 1
	next
}

("Annotation_mode" in column) && $(column["Annotation_mode"]) == "full" {
	info = ("INFO" in column) ? $(column["INFO"]) : ""
	# AnnotSV can duplicate the original VCF record's NALLO_ANNOTSV_KEY to an inferred
	# partner breakpoint. Here we skip these extra rows marked BNDrescue.
	if (info ~ /(^|;)BNDrescue(;|$)/) {
		next
	}
	# Fail the import if the TSV row has no key or its key has no matching VCF record.
	key = extract_annotsv_key_from_info(info)
	if (! (key in coordinates)) {
		fail("Missing or unknown key in AnnotSV TSV line " FNR)
	}
	# If match key has already been seen in TSV then the rows with the duplicated key will be
	# skipped from the output annotation table.
	if (key in rows) {
		ambiguous[key] = 1
		next
	}
	# Fetch the coordinates matching current key, append the match key to the row
	# followed by the user-selected annotations.
	row = coordinates[key] OFS key
	for (i = 1; i <= count; i++) {
		value = (selected[i] in column) ? $(column[selected[i]]) : ""
		if (selected[i] == "INFO") {
			sub(/(^|;)NALLO_ANNOTSV_KEY=[^;]*/, "", value)
			sub(/^;/, "", value)
		}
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
	}
}


function extract_annotsv_key_from_info(info, entry)
{
	return (match(info, /(^|;)NALLO_ANNOTSV_KEY=([1-9][0-9]*)(;|$)/, entry) ? entry[2] : "")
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
