# Format a projected TSV with CHROM, POS, ID, MATCH_POS, and selected INFO values.
BEGIN {
	OFS = FS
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

FNR == 1 { next }

{
	alias = $1 ~ /^chr/ ? substr($1, 4) : "chr" $1
	if (! ($1 in contigs) && alias in contigs) {
		$1 = alias
	}

	for (i = 5; i <= NF; i++) {
		if ($i == "" || $i == "NA") {
			$i = "."
		}
		# Encode commas so each TSV cell stays one VCF INFO value.
		gsub(/,/, "%2C", $i)
	}
	print
}
