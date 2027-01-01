# Normalise the wall-clock fields of rcd output so that output hashes compare
# across runs.  rcd has no seed option (seed = time(0) + pid), so the whole
# sampling sequence is pinned by the time() stub in faketime.c; only the
# timing instrumentation itself stays non-deterministic, and that is what this
# script erases.  Everything else passes through byte for byte.
#
#   -v kind=log      mask the numeric fields of the FAST TIMER STATISTICS block
#   -v kind=results  mask the "Time [s]" column of the per-case result rows
#   -v kind=raw      pass through (default)
#
# Both masks are fixed-width ("#"), not width-preserving.  A run-to-run change
# in the number of digits is normal here: the Time column goes 9.62 -> 10.84,
# and the skewness of the timing block changes sign.  A width-preserving mask
# turned both of those into a hash difference, which is a false alarm.

# Replace every number in `line` with a single "#".  Used for the timing
# statistics, which have no scientific content and whose sign can flip between
# runs (skewness), so a width-preserving mask would still hash differently.
function zero_numbers(line,   out) {
    out = ""
    while (match(line, /-?([0-9]+\.[0-9]*|[0-9]+|\.[0-9]+)/)) {
        out = out substr(line, 1, RSTART - 1) "#"
        line = substr(line, RSTART + RLENGTH)
    }
    # the masked columns are right-aligned, so the padding absorbs the width
    # difference between two runs; squeeze it or the hash still differs
    line = out line
    gsub(/[ \t][ \t]+/, " ", line)
    return line
}

# Replace every literal occurrence of ROOT with "<root>", without regex escaping.
# The settings dump echoes the full argv, and check.sh passes the energy tables by
# absolute path (--energy_file <root>/src/libenergy/..., -x <root>/src/libenergy/...),
# so an unmasked COMMAND-LINE line hashes differently for every checkout location --
# which breaks any `-b` run and any clone in another directory. Only the checkout
# prefix is erased; the path tail (src/libenergy/loco.score) stays hashed, so a
# refactor that points at the wrong table still shows up as a difference.
function strip_root(line,   out, p) {
    if (ROOT == "") return line
    out = ""
    while ((p = index(line, ROOT)) > 0) {
        out = out substr(line, 1, p - 1) "<root>"
        line = substr(line, p + length(ROOT))
    }
    return out line
}

# Start and end column (1-based, inclusive) of the n-th whitespace field of s.
function field_span(s, n,   len, pos, start) {
    len = length(s); pos = 1
    while (pos <= len) {
        while (pos <= len && substr(s, pos, 1) == " ") pos++
        if (pos > len) return ""
        start = pos
        while (pos <= len && substr(s, pos, 1) != " ") pos++
        if (--n == 0) return start "," (pos - 1)
    }
    return ""
}

BEGIN { FS = " " }

kind == "log" {
    if ($0 ~ /FAST TIMER STATISTICS/) intimer = 1
    if ($0 ~ /COUNTER STATISTICS/)    intimer = 0
    if (intimer && $0 ~ /^(Average|Standard deviation|Maximum|Minimum|Skewness|Kurtosis)/) {
        print zero_numbers($0)
        next
    }
    print
    next
}

kind == "stdout" {
    # Console summary carries one wall-clock line per case; every other
    # "rcd>" line (cycle counts, trial counts, energy cutoffs) is deterministic.
    if ($0 ~ /Timings avg/) { print zero_numbers($0); next }
    # The settings dump echoes argv, and argv[0] is the path the binary was
    # run from: hashing it would fail every `-b` run and any clone of the repo
    # in another directory. The arguments after it stay hashed, apart from the
    # checkout prefix (see strip_root).
    if ($0 ~ /COMMAND-LINE: /) {
        sub(/COMMAND-LINE: [^ ]+/, "COMMAND-LINE: <rcd>")
        print strip_root($0); next
    }
    # Other lines echo the same paths, e.g.
    #   rcd> reading <root>/src/libenergy/dunbrack.bin bins 72 step 5.000000
    # so the checkout prefix is erased on every stdout line, not only argv.
    print strip_root($0)
    next
}

kind == "results" {
    # Result rows are the only ones carrying the two "F/B" ratio columns
    # (Trial F/B and Success F/B); the Time column is field 12 in both the
    # per-case rows and the Average/Sigma rows below them.
    if ($14 ~ /^[0-9]+\/[0-9]+$/ && $15 ~ /^[0-9]+\/[0-9]+$/) {
        span = field_span($0, 12)
        if (span != "") {
            split(span, se, ",")
            line = substr($0, 1, se[1] - 1) "#" substr($0, se[2] + 1)
            # the column is right-aligned, so the padding absorbs the width
            # difference between 9.62 and 10.84; squeeze it or the hash differs
            gsub(/[ \t][ \t]+/, " ", line)
            print line
            next
        }
    }
    print
    next
}

{ print }
