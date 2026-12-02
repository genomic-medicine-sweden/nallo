# Build the annotation table for bcftools annotate.
# 1. Read the VCF first and store CHROM and POS by temporary INFO key.
#    For example, key 42 maps to chr1:100.
# 2. Read the AnnotSV TSV and use the key in each full row to look up those coordinates.
#    If key 42 has ACMG_class=3, write chr1, 100, 42, and 3 as tab-separated columns.
# Skip rescued partner breakpoints and keys with multiple eligible rows.
BEGIN {
    OFS = FS
    count = split(fields, selected, ",")
    print "CHROM", "POS", "KEY", "INFO/" gensub(/,/, OFS "INFO/", "g", fields)
}
ARGIND == 1 {
    if (/^#/ || !NF) next
    key = record_key($8)
    if (key == "" || key in coordinates) fail("Missing or repeated key in VCF record " FNR)
    # Tabix needs the original VCF coordinates to find candidate records.
    coordinates[key] = $1 OFS $2
    next
}
{ sub(/\r$/, "") }
!NF { next }
!header {
    for (i = 1; i <= NF; i++) {
        if ($i == "INFO" && !info_column) info_column = i
        column[$i] = i
    }
    # The copied VCF INFO column precedes any sample also named INFO.
    column["INFO"] = info_column
    header = 1
    next
}
$(column["Annotation_mode"]) == "full" {
    info = $(info_column)
    # AnnotSV can use the same key for an inferred partner breakpoint.
    if (info ~ /(^|;)BNDrescue(;|$)/) next
    key = record_key(info)
    if (!(key in coordinates)) fail("Missing or unknown key in AnnotSV TSV line " FNR)
    if (key in rows) {
        ambiguous[key] = 1
        next
    }
    row = coordinates[key] OFS key
    for (i = 1; i <= count; i++) {
        value = $(column[selected[i]])
        if (selected[i] == "INFO") {
            sub(/(^|;)NALLO_ANNOTSV_KEY=[^;]*/, "", value)
            sub(/^;/, "", value)
        }
        row = row OFS info_value(value)
    }
    rows[key] = row
}
END {
    if (!failed) {
        for (key in rows) {
            if (key in ambiguous) skipped++
            else print rows[key]
        }
        if (skipped) {
            print "Warning: skipping " skipped " AnnotSV record keys with multiple full rows" > "/dev/stderr"
        }
    }
}
function record_key(info,    entry) {
    return match(info, /(^|;)NALLO_ANNOTSV_KEY=([1-9][0-9]*)(;|$)/, entry) ? entry[2] : ""
}
function fail(message) {
    print "AnnotSV import: " message " (" FILENAME ")" > "/dev/stderr"
    failed = 1
    exit 1
}
# Convert one AnnotSV TSV cell to a single VCF INFO value.
# Use . for missing values.
# Replace every comma with %2C because VCF treats literal commas as list separators.
function info_value(value) {
    if (value == "" || value == "NA") return "."
    gsub(/,/, "%2C", value)
    return value
}
