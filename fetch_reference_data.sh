#!/usr/bin/env bash
#
# Fetch the reference data a real run needs, from the places it comes from.
#
#   ./fetch_reference_data.sh --kofam /path/to/kofam
#   ./fetch_reference_data.sh --genomes /path/to/genomes
#   ./fetch_reference_data.sh --busco prochlorococcus_odb12 /path/to/busco_downloads
#   ./fetch_reference_data.sh --add_hmms_to_kofamdb /path/to/your.hmm /path/to/kofam
#   ./fetch_reference_data.sh --restore-names /path/to/results /path/to/kofam
#
# Any combination, in one call or several. Each part checks for what it would
# download and skips it, so re-running after an interruption resumes rather than
# starts over.
#
# KOfam comes from a pinned monthly snapshot. KOFAM_RELEASE=current takes the
# newest instead; see the note above that variable for what that costs.
#
# --add_hmms_to_kofamdb adds a custom profile (or a directory of them) to an already-fetched
# KOfam directory, renamed into the same KNNNNN.hmm scheme the real profiles use --
# a reserved block (K99002 and up; K99001 is this project's own MHPP addition) so
# it can never collide with a real KEGG KO. --restore-names reverses that after a
# run: it rewrites a results directory's output files, substituting each custom
# profile's original name back in place of the KO id it was given, using the
# mapping --add_hmms_to_kofamdb recorded in the same KOfam directory.
#
# Nothing here is transferred from a person. All of it is public and versioned
# upstream, which is what makes a port reproducible: the next cluster runs the
# same command rather than waiting for someone to send a copy.

set -uo pipefail

# KOfam is published as dated monthly snapshots under archives/, alongside a
# profiles.tar.gz at the top of the tree that is whatever is newest. Pin a
# snapshot, because the rolling copy changes under you: a download on
# 2026-08-28 held 27,864 profiles where one a few weeks earlier held 27,262,
# and a KO count that differs between two clusters should say something about
# the clusters rather than about the day each of them downloaded.
#
# Set KOFAM_RELEASE=current to take the newest instead, and give up that
# guarantee. Available dates are listed at
# https://www.genome.jp/ftp/db/kofam/archives/
KOFAM_RELEASE="${KOFAM_RELEASE:-2026-07-02}"

if [ "${KOFAM_RELEASE}" = current ]; then
    KOFAM_BASE=https://www.genome.jp/ftp/db/kofam
else
    KOFAM_BASE="https://www.genome.jp/ftp/db/kofam/archives/${KOFAM_RELEASE}"
fi
KOFAM_URL="${KOFAM_BASE}/profiles.tar.gz"
KOFAM_LIST_URL="${KOFAM_BASE}/ko_list.gz"
EFETCH=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi

# The nine Prochlorococcus genomes the pipeline was developed against, as
# name:accession. All are closed single-contig RefSeq assemblies, which is why
# docs/overview.md tells you to run them with --sigma 1.0 rather than measuring
# completeness. Replace this list with your own; the format is the layout the
# pipeline expects, one genome per subdirectory.
GENOMES=(
    MED4:NC_005072.1
    MIT0801:NZ_CP007754.1
    MIT9211:NC_009976.1
    MIT9301:NC_009091.1
    MIT9303:NC_008820.1
    MIT9312:NC_007577.1
    MIT9313:NC_005071.1
    NATL2A:NC_007335.2
    SS120:NC_005042.1
)

die () { echo "error: $*" >&2; exit 1; }
say () { printf '%s\n' "$*"; }

usage () {
    sed -n '3,28p' "$0" | sed 's/^# \{0,1\}//'
    exit "${1:-0}"
}

# Custom KO ids added by --add_hmms_to_kofamdb live in this reserved block. KEGG's own
# numbering has not reached it (KOs currently run up to roughly K2xxxx-K3xxxx),
# and K99001 is already spoken for by this project's own MHPP addition
# (assets/K99001.hmm in the pipeline repo). The search for a free slot always
# starts one past that, regardless of whether K99001.hmm actually happens to be
# present in this particular copy of the KOfam directory yet, so the two can
# never collide later.
EXTRA_HMM_RESERVED_START=99002

fetch_kofam () {
    local dir="$1"
    mkdir -p "${dir}" || die "cannot create ${dir}"

    local have
    have=$(find "${dir}" -maxdepth 1 -name '*.hmm' 2>/dev/null | head -30000 | wc -l)
    if [ "${have}" -gt 20000 ]; then
        say "KOfam: ${have} profiles already in ${dir}, skipping"
        return 0
    fi

    say "KOfam: downloading profiles.tar.gz, 1.6 GB compressed and about 7.2 GB extracted"
    say "  from ${KOFAM_URL}"

    # Resume rather than restart. This is 1.6 GB from a server that hands it
    # over at about 400 kB/s, so the transfer runs for the better part of an
    # hour and is long enough to be reset partway through: on Stampede3 it died
    # at 1.32 GB with "OpenSSL SSL_read: Connection reset by peer". curl's own
    # --retry does not help, because without -C - each retry reopens the same
    # -o file at byte zero.
    #
    # The skip check at the top of this function counts .hmm files, so it does
    # not see a part-downloaded tarball either, and the header of this script
    # says an interrupted download resumes, which was not true of this part.
    # This fixes both: the size check below skips a tarball that is already
    # whole, and -C - continues one that is not.
    local want have_bytes
    want=$(curl -fsIL "${KOFAM_URL}" 2>/dev/null \
           | tr -d '\r' | awk 'BEGIN{IGNORECASE=1} /^content-length:/ {n=$2} END {print n}')
    have_bytes=$(wc -c < "${dir}/profiles.tar.gz" 2>/dev/null || echo 0)

    if [ -n "${want}" ] && [ "${have_bytes}" = "${want}" ]; then
        say "KOfam: profiles.tar.gz already complete, ${want} bytes, skipping download"
    else
        [ "${have_bytes}" -gt 0 ] && say "KOfam: resuming from ${have_bytes} of ${want:-?} bytes"
        curl -fL --retry 3 --retry-delay 5 -C - -o "${dir}/profiles.tar.gz" "${KOFAM_URL}" \
            || die "download failed part-way. ${dir}/profiles.tar.gz holds what arrived; re-run this script to resume from there rather than deleting it. If outbound HTTP is blocked here, fetch it elsewhere and copy it in"
    fi

    say "KOfam: extracting"
    tar xzf "${dir}/profiles.tar.gz" -C "${dir}" || die "extract failed"

    # The tarball unpacks into a profiles/ subdirectory. The pipeline wants a
    # directory of .hmm files, so flatten it.
    #
    # Moved with find rather than `mv profiles/*.hmm`: 27,864 paths is 2.2 MB
    # of argument list against a 2 MB ARG_MAX, so the glob form dies with
    # "Argument list too long". With its stderr discarded that failure was
    # invisible, and the count check below then reported a tarball holding no
    # profiles at all, which points at the download rather than at the move.
    if [ -d "${dir}/profiles" ]; then
        find "${dir}/profiles" -maxdepth 1 -name '*.hmm' -exec mv -t "${dir}/" {} + \
            || die "could not move profiles out of ${dir}/profiles into ${dir}"
        rmdir "${dir}/profiles" 2>/dev/null || say "  note: ${dir}/profiles still holds non-.hmm files"
    fi
    rm -f "${dir}/profiles.tar.gz"

    have=$(find "${dir}" -maxdepth 1 -name '*.hmm' | wc -l)
    [ "${have}" -gt 20000 ] || die "only ${have} profiles after extraction, expected over 20000"

    # Leave the release on disk. A directory of 27,864 anonymous .hmm files
    # otherwise cannot be told apart from a directory of 27,262 of them, and
    # that difference is the first thing to check when two sites disagree.
    printf '%s\n' "${KOFAM_RELEASE}" > "${dir}/KOFAM_RELEASE"
    say "KOfam: ${have} profiles in ${dir}, release ${KOFAM_RELEASE}"

    # ko_list is not read by this pipeline. It is small, and it is what you need
    # to look up what a KO actually is, so it comes along.
    curl -fsL -o "${dir}/ko_list.gz" "${KOFAM_LIST_URL}" && gunzip -f "${dir}/ko_list.gz" \
        && say "KOfam: ko_list alongside it, for looking up KO names"
}

fetch_genomes () {
    local dir="$1"
    mkdir -p "${dir}" || die "cannot create ${dir}"
    local n=0 skipped=0

    for entry in "${GENOMES[@]}"; do
        local name="${entry%%:*}" acc="${entry##*:}"
        local out="${dir}/${name}/${name}.fna"
        if [ -s "${out}" ]; then
            skipped=$((skipped + 1)); continue
        fi
        mkdir -p "${dir}/${name}"
        curl -fsL --retry 3 --retry-delay 3 \
            "${EFETCH}?db=nuccore&id=${acc}&rettype=fasta&retmode=text" -o "${out}" \
            || { rm -f "${out}"; die "failed to fetch ${name} (${acc})"; }
        # An efetch error comes back as a 200 with an HTML or empty body.
        head -1 "${out}" | grep -q '^>' || { rm -f "${out}"; die "${name} (${acc}) did not return FASTA"; }
        n=$((n + 1))
        say "  ${name}  ${acc}  $(grep -v '^>' "${out}" | tr -d '\n' | wc -c | awk '{printf "%.2f Mb", $1/1e6}')"
        sleep 1   # NCBI asks for no more than three requests a second without a key
    done
    say "genomes: ${n} downloaded, ${skipped} already present, in ${dir}"
    say "  pass them as --genomes '${dir}/*/*.fna', quoted so the pipeline expands the glob"
}

fetch_busco () {
    local lineage="$1" dir="$2"
    command -v busco >/dev/null || die "busco is not on PATH. Run this inside the BUSCO container, or use the pipeline's own --busco_downloads workflow"
    if [ -d "${dir}/lineages/${lineage}" ]; then
        say "BUSCO: ${lineage} already in ${dir}, skipping"
        return 0
    fi
    mkdir -p "${dir}"
    say "BUSCO: downloading ${lineage}"
    busco --download "${lineage}" --download_path "${dir}" || die "busco --download failed"
    say "  pass it as --busco_lineage ${lineage} --busco_downloads ${dir}"
    say "  and see docs/overview.md first: on a closed genome, --sigma 1.0 is the better answer"
}

# Reject anything that is not a genuine, intact hmmbuild profile before it is
# renamed and merged into the KOfam directory. Three layers, each catching
# something the others miss:
#  - NAME/'//' counts must match: a file is one or more concatenated records,
#    and hmmstat/hmmconvert both exit 0 and silently print nothing for a
#    truncated trailing record rather than erroring on it, so a plain
#    "did the parser accept it" check would miss exactly that case.
#  - required header fields (LENG, ALPH, STATS LOCAL) by name: ALPH must be
#    amino, since KOfam profiles are protein and a DNA/RNA profile cannot
#    search alongside them; STATS LOCAL is hmmbuild's own calibration output,
#    so its presence is itself evidence the file really came from hmmbuild.
#  - hmmstat actually parsing every record: this is the real HMMER parser, so
#    it catches a malformed body (wrong column count, corrupt match-state
#    rows) that looks fine by the structural checks above.
validate_hmm_file () {
    local f="$1"
    head -1 "${f}" | grep -q '^HMMER3/' \
        || die "${f} does not look like an HMMER3 profile (no HMMER3/ header on line 1)"

    local name_count term_count
    name_count=$(grep -c '^NAME' "${f}")
    term_count=$(grep -c '^//$' "${f}")
    [ "${name_count}" -gt 0 ] || die "${f}: no NAME field found -- not an HMM file"
    [ "${name_count}" -eq "${term_count}" ] \
        || die "${f}: ${name_count} profile(s) but ${term_count} '//' terminator(s) -- truncated file?"

    local leng_count alph_count stats_count bad_alph
    leng_count=$(grep -c '^LENG' "${f}")
    alph_count=$(grep -c '^ALPH' "${f}")
    stats_count=$(grep -c '^STATS LOCAL MSV' "${f}")
    [ "${leng_count}" -eq "${name_count}" ] || die "${f}: missing LENG header field on one or more profiles"
    [ "${alph_count}" -eq "${name_count}" ] || die "${f}: missing ALPH header field on one or more profiles"
    [ "${stats_count}" -eq "${name_count}" ] \
        || die "${f}: missing STATS LOCAL calibration line(s) -- not a real hmmbuild profile"

    bad_alph=$(grep '^ALPH' "${f}" | awk '{print tolower($2)}' | grep -v '^amino$' | head -1)
    [ -z "${bad_alph}" ] || die "${f}: ALPH is '${bad_alph}', not 'amino' -- KOfam profiles are protein; a DNA/RNA profile cannot search alongside them"

    local hmmstat_rows
    hmmstat_rows=$(hmmstat "${f}" 2>/dev/null | grep -vc '^#')
    [ "${hmmstat_rows}" -eq "${name_count}" ] \
        || die "${f}: hmmstat parsed ${hmmstat_rows} of ${name_count} profile(s) -- malformed or corrupt body"
}

# Add a custom HMM profile (or a directory of them) to an already-fetched KOfam
# directory. hmmsearch's domtblout reports a profile's own internal NAME line as
# the query name, not its filename, so a custom profile has to be renamed on both
# fronts -- file and internal NAME -- to look like a real KOfam entry to the rest
# of the pipeline. Rewriting NAME to a synthetic Knnnnn id in the reserved 99xxx
# block (see EXTRA_HMM_RESERVED_START above) does both: the pipeline runs exactly
# as if it were a real KO, and --restore-names below undoes it afterward.
fetch_extra_hmm () {
    local src="$1" dir="$2"
    [ -d "${dir}" ] || die "--add_hmms_to_kofamdb: ${dir} does not exist yet -- fetch KOfam into it first with --kofam"
    command -v hmmstat >/dev/null || die "--add_hmms_to_kofamdb: hmmstat not found -- install HMMER (the same suite --kofam's profiles are searched with) before adding a custom profile"

    local files=()
    if [ -d "${src}" ]; then
        while IFS= read -r -d '' f; do files+=("${f}"); done \
            < <(find "${src}" -maxdepth 1 -name '*.hmm' -print0)
        [ "${#files[@]}" -gt 0 ] || die "--add_hmms_to_kofamdb: no .hmm files found in ${src}"
    elif [ -f "${src}" ]; then
        files=("${src}")
    else
        die "--add_hmms_to_kofamdb: ${src} is neither a file nor a directory"
    fi

    # Some sources (Pfam's HMM-download API among others) serve gzip content
    # without a .gz extension -- decompress transparently rather than failing
    # on what looks like a corrupt file. content[i] is what gets read/renamed;
    # files[i] (the original, possibly-still-gzipped path) is what gets
    # recorded as the mapping's provenance, so that column stays meaningful
    # after gz_work is cleaned up at the end of this function.
    local gz_work; gz_work=$(mktemp -d)
    local content=()
    for f in "${files[@]}"; do
        if gzip -t "${f}" 2>/dev/null; then
            local decompressed="${gz_work}/$(basename "${f}").decompressed"
            gunzip -c "${f}" > "${decompressed}" || die "${f} looks gzipped but could not be decompressed"
            content+=("${decompressed}")
        else
            content+=("${f}")
        fi
    done

    # Every file is validated before any of them are renamed into the shared
    # KOfam directory, so one bad file later in the list can never leave an
    # orphan K99nnn.hmm behind from the good files processed before it.
    for cf in "${content[@]}"; do
        validate_hmm_file "${cf}"
    done

    local mapping="${dir}/EXTRA_HMMS.tsv"
    [ -f "${mapping}" ] || printf 'synthetic_id\toriginal_name\toriginal_source\tdate_added\n' > "${mapping}"

    # Next free slot: one past the highest K99nnn.hmm already in the directory,
    # or the reserved start if there are none yet (or only K99001 itself).
    local next
    next=$(find "${dir}" -maxdepth 1 -name 'K99[0-9][0-9][0-9].hmm' -exec basename {} .hmm \; \
           | sed 's/^K//' | sort -n | tail -1)
    if [ -z "${next}" ] || [ "${next}" -lt "${EXTRA_HMM_RESERVED_START}" ]; then
        next="${EXTRA_HMM_RESERVED_START}"
    else
        next=$((next + 1))
    fi

    for i in "${!files[@]}"; do
        local f="${files[$i]}" cf="${content[$i]}"
        local orig_name
        orig_name=$(grep -m1 '^NAME' "${cf}" | awk '{print $2}')
        [ -n "${orig_name}" ] || orig_name=$(basename "${f}" .hmm)

        local synthetic_id="K${next}"
        local target="${dir}/${synthetic_id}.hmm"
        [ -e "${target}" ] && die "internal error: ${target} already exists, refusing to overwrite"

        sed -E "s/^(NAME[[:space:]]+).*/\1${synthetic_id}/" "${cf}" > "${target}" \
            || die "could not write ${target}"

        printf '%s\t%s\t%s\t%s\n' "${synthetic_id}" "${orig_name}" \
            "$(cd "$(dirname "${f}")" && pwd)/$(basename "${f}")" "$(date +%F)" >> "${mapping}"
        say "add_hmms_to_kofamdb: added '${orig_name}' as ${synthetic_id} -> ${target}"
        next=$((next + 1))
    done

    rm -rf "${gz_work}"

    say "add_hmms_to_kofamdb: mapping recorded in ${mapping}"
    say "  after a run, recover the original name(s) in your results with:"
    say "    ./fetch_reference_data.sh --restore-names /path/to/results ${dir}"
}

# Reverse --add_hmms_to_kofamdb's renaming in a results directory: every synthetic Knnnnn
# id that --add_hmms_to_kofamdb recorded gets substituted back to the original name it was
# given, across every CSV/TSV/JSON/tblout/domtblout file under the directory.
# Each file is backed up once as <name>.orig before the first edit, so re-running
# this (or running it against a results directory it already touched) is safe.
restore_hmm_names () {
    local results_dir="$1" dir="$2"
    local mapping="${dir}/EXTRA_HMMS.tsv"
    [ -f "${mapping}" ] || die "--restore-names: no ${mapping} -- nothing was ever added to ${dir} with --add_hmms_to_kofamdb"
    [ -d "${results_dir}" ] || die "--restore-names: ${results_dir} does not exist"

    local targets
    targets=$(find "${results_dir}" -type f \
        \( -name '*.csv' -o -name '*.tsv' -o -name '*.json' -o -name '*.tblout' -o -name '*.domtblout' \))
    [ -n "${targets}" ] || die "--restore-names: no result files (.csv/.tsv/.json/.tblout/.domtblout) found under ${results_dir}"

    local nfiles
    nfiles=$(printf '%s\n' "${targets}" | wc -l | tr -d ' ')

    local n=0
    while IFS=$'\t' read -r synthetic_id original_name _rest; do
        [ "${synthetic_id}" = "synthetic_id" ] && continue   # header row
        [ -n "${synthetic_id}" ] || continue
        say "restore-names: ${synthetic_id} -> ${original_name}"
        while IFS= read -r f; do
            [ -f "${f}.orig" ] || cp "${f}" "${f}.orig"
            sed -i.bak "s/${synthetic_id}/${original_name}/g" "${f}" && rm -f "${f}.bak"
        done <<< "${targets}"
        n=$((n + 1))
    done < "${mapping}"

    say "restore-names: ${n} custom KO id(s) replaced across ${nfiles} file(s) under ${results_dir}"
    say "  original copies kept alongside each file as <name>.orig"
}

[ $# -eq 0 ] && usage 0
command -v curl >/dev/null || die "curl is required"

while [ $# -gt 0 ]; do
    case "$1" in
        --kofam)   [ $# -ge 2 ] || die "--kofam needs a directory";   fetch_kofam "$2";   shift 2 ;;
        --genomes) [ $# -ge 2 ] || die "--genomes needs a directory"; fetch_genomes "$2"; shift 2 ;;
        --busco)   [ $# -ge 3 ] || die "--busco needs a lineage and a directory"
                   fetch_busco "$2" "$3"; shift 3 ;;
        --add_hmms_to_kofamdb)
                   [ $# -ge 3 ] || die "--add_hmms_to_kofamdb needs a profile (or directory) and a KOfam directory"
                   fetch_extra_hmm "$2" "$3"; shift 3 ;;
        --restore-names)
                   [ $# -ge 3 ] || die "--restore-names needs a results directory and a KOfam directory"
                   restore_hmm_names "$2" "$3"; shift 3 ;;
        -h|--help) usage 0 ;;
        *)         die "unknown argument: $1" ;;
    esac
done
