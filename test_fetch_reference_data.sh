#!/usr/bin/env bash
#
# Tests for fetch_reference_data.sh's --add_hmms_to_kofamdb / --restore-names:
# a genuine hmmbuild profile must be staged and later restorable, and a
# truncated, non-HMM, or wrong-alphabet file must be rejected before it ever
# reaches the shared KOfam directory -- never partially staged, never left to
# fail silently downstream in hmmsearch.
#
# Builds its own fixtures with the real hmmbuild (skips the whole suite if it
# or hmmstat is not installed) rather than hand-writing fake .hmm text, so a
# passing valid-profile case is proof this matches real hmmbuild output.
#
#   ./test_fetch_reference_data.sh

set -uo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
script="${here}/fetch_reference_data.sh"

if ! command -v hmmbuild >/dev/null || ! command -v hmmstat >/dev/null; then
    echo "SKIP: hmmbuild/hmmstat not installed"
    exit 0
fi

fail=0
note () { printf '  %-42s %s\n' "$1" "$2"; }
bad  () { printf '  %-42s %s\n' "$1" "FAIL: $2"; fail=1; }

work=$(mktemp -d)
trap 'rm -rf "${work}"' EXIT

cat > "${work}/protein.sto" <<'EOF'
# STOCKHOLM 1.0
seq1   MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGSKF
seq2   MKTAYIAKQRQISFVKSHFSRQLEEKLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGSKF
//
EOF
cat > "${work}/dna.sto" <<'EOF'
# STOCKHOLM 1.0
seq1   ATGAAAACCGCGTATATCGCCAAACAGCGCCAGATTAGCTTTGTGAAAAGCCACTTTAGCCGCCAGCTGGAAGAACGCCTG
seq2   ATGAAAACCGCGTATATCGCCAAACAGCGCCAGATTAGCTTTGTGAAAAGCCACTTTAGCCGCCAGCTGGAAGAGCGCCTG
//
EOF

hmmbuild --amino "${work}/valid.hmm" "${work}/protein.sto" >/dev/null
hmmbuild --dna   "${work}/dna.hmm"   "${work}/dna.sto"      >/dev/null
head -c "$(( $(wc -c < "${work}/valid.hmm") / 2 ))" "${work}/valid.hmm" > "${work}/truncated.hmm"
printf 'not an hmm file\njust text\n' > "${work}/garbage.hmm"

echo "--add_hmms_to_kofamdb"

kofam="${work}/kofam"; mkdir -p "${kofam}"
out=$("${script}" --add_hmms_to_kofamdb "${work}/valid.hmm" "${kofam}" 2>&1)
if [ -f "${kofam}/K99002.hmm" ] && [ -s "${kofam}/EXTRA_HMMS.tsv" ]; then
    note "valid profile staged as K99002" "ok"
else
    bad "valid profile staged as K99002" "$out"
fi
grep -q '^K99002	' "${kofam}/EXTRA_HMMS.tsv" 2>/dev/null \
    && note "mapping row recorded" "ok" \
    || bad  "mapping row recorded" "no K99002 row in EXTRA_HMMS.tsv"

kofam2="${work}/kofam2"; mkdir -p "${kofam2}"
if "${script}" --add_hmms_to_kofamdb "${work}/truncated.hmm" "${kofam2}" >/dev/null 2>"${work}/err1"; then
    bad "truncated profile rejected" "exited 0, should have failed"
else
    grep -qi "terminator" "${work}/err1" && note "truncated profile rejected" "ok" \
                                          || bad "truncated profile rejected" "wrong error: $(cat "${work}/err1")"
fi
[ -e "${kofam2}/K99002.hmm" ] && bad "no partial write on rejection" "K99002.hmm exists despite rejection" \
                               || note "no partial write on rejection" "ok"

kofam3="${work}/kofam3"; mkdir -p "${kofam3}"
if "${script}" --add_hmms_to_kofamdb "${work}/garbage.hmm" "${kofam3}" >/dev/null 2>"${work}/err2"; then
    bad "non-HMM garbage rejected" "exited 0, should have failed"
else
    note "non-HMM garbage rejected" "ok"
fi

kofam4="${work}/kofam4"; mkdir -p "${kofam4}"
if "${script}" --add_hmms_to_kofamdb "${work}/dna.hmm" "${kofam4}" >/dev/null 2>"${work}/err3"; then
    bad "DNA-alphabet profile rejected" "exited 0, should have failed"
else
    grep -q "ALPH is 'dna'" "${work}/err3" && note "DNA-alphabet profile rejected" "ok" \
                                            || bad "DNA-alphabet profile rejected" "wrong error: $(cat "${work}/err3")"
fi

gzip -k -c "${work}/valid.hmm" > "${work}/valid.hmm.gz" 2>/dev/null \
    || gzip -c "${work}/valid.hmm" > "${work}/valid.hmm.gz"
cp "${work}/valid.hmm.gz" "${work}/gzipped_no_ext.hmm"  # same gotcha as Pfam's download API: gzip content, no .gz extension
kofam_gz="${work}/kofam_gz"; mkdir -p "${kofam_gz}"
out_gz=$("${script}" --add_hmms_to_kofamdb "${work}/gzipped_no_ext.hmm" "${kofam_gz}" 2>&1)
if [ -f "${kofam_gz}/K99002.hmm" ]; then
    note "gzipped profile decompressed transparently" "ok"
else
    bad "gzipped profile decompressed transparently" "$out_gz"
fi
if grep -q 'gzipped_no_ext.hmm' "${kofam_gz}/EXTRA_HMMS.tsv" 2>/dev/null \
   && ! grep -q 'decompressed' "${kofam_gz}/EXTRA_HMMS.tsv" 2>/dev/null; then
    note "provenance records original (gzipped) path" "ok"
else
    bad "provenance records original (gzipped) path" "$(cat "${kofam_gz}/EXTRA_HMMS.tsv" 2>&1)"
fi

echo
echo "reserved-id collision"
kofam5="${work}/kofam5"; mkdir -p "${kofam5}"
"${script}" --add_hmms_to_kofamdb "${work}/valid.hmm" "${kofam5}" >/dev/null 2>&1
"${script}" --add_hmms_to_kofamdb "${work}/valid.hmm" "${kofam5}" >/dev/null 2>&1
[ -f "${kofam5}/K99002.hmm" ] && [ -f "${kofam5}/K99003.hmm" ] \
    && note "second add gets the next free id" "ok" \
    || bad  "second add gets the next free id" "expected both K99002.hmm and K99003.hmm"

echo
echo "--restore-names"
results="${work}/results"; mkdir -p "${results}"
printf 'col1,col2,col3\nrow,K99002,data\n' > "${results}/fake.csv"
"${script}" --restore-names "${results}" "${kofam}" >/dev/null 2>"${work}/err4"
if [ -s "${results}/fake.csv" ] && ! grep -q 'K99002' "${results}/fake.csv"; then
    note "restore-names replaces synthetic id" "ok"
else
    bad "restore-names replaces synthetic id" "K99002 still present or file empty: $(cat "${results}/fake.csv" 2>&1)"
fi

echo
if [ "${fail}" -eq 0 ]; then
    echo "PASS"
else
    echo "FAIL"
fi
exit "${fail}"
