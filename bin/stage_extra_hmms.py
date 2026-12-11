#!/usr/bin/env python3
"""
stage_extra_hmms.py - Rename custom HMM profile(s) to fit alongside a KOfam
directory, without copying or modifying that directory itself.

hmmsearch's domtblout reports a profile's own internal NAME line as the query
name, not its filename, so a custom profile has to be renamed on that line --
not just given a KNNNNN.hmm filename -- to be treated identically to a real
KOfam entry by the rest of the pipeline. Renamed ids come from a reserved
block, K99002 and up (K99001 is BLIMMP_MHPP's own addition -- see
assets/K99001.hmm in that project), which real KEGG KO numbering has not
reached, so a custom profile can never collide with a real one.

Writes two files: a single merged .hmm file ready to hand to hmmsearch (so the
rest of the pipeline sees it as one more chunk), and a mapping.tsv of
synthetic_id -> original_name, which main.nf's workflow.onComplete reads
afterward to put the original name back in that run's own result files.

Usage:
    stage_extra_hmms.py --base-hmms /path/to/kofam extra.hmm
    stage_extra_hmms.py --base-hmms /path/to/kofam /path/to/extra_profiles/
"""

import argparse
import glob
import gzip
import os
import re
import sys

RESERVED_START = 99002  # see module docstring

NAME_RE = re.compile(r'^NAME\s+(\S+)', re.MULTILINE)

# Header fields a real hmmbuild profile always has. STATS LOCAL is hmmbuild's
# own calibration output (three lines: MSV, VITERBI, FORWARD) -- not something
# a hand-edited or partially-written file is likely to carry correctly, so its
# presence is as much a "this really came out of hmmbuild" signature as it is
# a required field hmmsearch needs.
REQUIRED_FIELDS = ('NAME', 'LENG', 'ALPH')
STATS_RE = re.compile(r'^STATS LOCAL (MSV|VITERBI|FORWARD)\b', re.MULTILINE)


def read_hmm_text(path):
    """Read a .hmm file as text, transparently decompressing it first if it's
    gzipped. Pfam's HMM-download API (and others) serve gzip content without
    a .gz extension, so a plain open().read() would hit the gzip magic bytes
    as an opaque UnicodeDecodeError instead of just working."""
    with open(path, 'rb') as fh:
        magic = fh.read(2)
    opener = gzip.open if magic == b'\x1f\x8b' else open
    with opener(path, 'rt') as fh:
        return fh.read()


def iter_hmm_records(text):
    """Yield each profile's raw text from a file that may hold one or many,
    concatenated the way a KOfam profiles.hmm or a multi-profile custom file
    would be. Each record runs from its own header line to its own '//'."""
    record_lines = []
    for line in text.splitlines(keepends=True):
        record_lines.append(line)
        if line.strip() == '//':
            yield ''.join(record_lines)
            record_lines = []
    if any(l.strip() for l in record_lines):
        raise ValueError("file does not end on a '//' terminator -- truncated or not an HMM file?")


def validate_record(record, source):
    """Reject anything that isn't a genuine, intact hmmbuild profile, before
    it gets renamed and merged in alongside the real KOfam profiles.

    This container has no HMMER tools to shell out to (see main.nf's
    STAGE_EXTRA_HMMS, container 'python:3.11'), so validation is pure-Python
    structural checking rather than a real hmmstat/hmmconvert parse -- but
    note those tools are themselves lenient about the failure mode that
    matters most here: both hmmstat and hmmconvert exit 0 and silently
    print nothing for a truncated trailing record rather than erroring, so
    even a "real parser" check would still need this same '//' -terminator
    verification to catch that case. fetch_reference_data.sh's
    --add_hmms_to_kofamdb path runs on the user's own host rather than in a
    container, so it additionally shells out to hmmstat as a second,
    stronger layer.
    """
    if not record.lstrip().startswith('HMMER3/'):
        raise ValueError(f"{source}: not an HMMER3 profile (missing HMMER3/ header)")
    if not record.rstrip().endswith('//'):
        raise ValueError(f"{source}: record has no '//' terminator -- truncated file?")

    header = record.split('\nHMM', 1)[0]
    for field in REQUIRED_FIELDS:
        if not re.search(rf'^{field}\s+\S', header, re.MULTILINE):
            raise ValueError(f"{source}: missing required '{field}' header field -- not a real hmmbuild profile")

    alph = re.search(r'^ALPH\s+(\S+)', header, re.MULTILINE).group(1).lower()
    if alph != 'amino':
        raise ValueError(f"{source}: ALPH is '{alph}', not 'amino' -- KOfam profiles are protein; a DNA/RNA profile cannot search alongside them")

    if not STATS_RE.search(header):
        raise ValueError(f"{source}: missing STATS LOCAL calibration line(s) -- not a real hmmbuild profile")


def existing_synthetic_ids(base_hmms):
    """Scan the base --hmms path (a directory of .hmm files, or one big
    concatenated file) for NAME lines already in the reserved block, without
    loading a multi-gigabyte KOfam file into memory at once."""
    ids = set()
    if os.path.isdir(base_hmms):
        for path in glob.glob(os.path.join(base_hmms, 'K99[0-9][0-9][0-9].hmm')):
            ids.add(os.path.splitext(os.path.basename(path))[0])
        return ids
    with open(base_hmms) as fh:
        for line in fh:
            if line.startswith('NAME'):
                m = re.match(r'^NAME\s+(K99\d{3})\b', line)
                if m:
                    ids.add(m.group(1))
    return ids


def next_free_id(used):
    n = RESERVED_START
    while f'K{n}' in used:
        n += 1
    return f'K{n}'


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument(
        '--base-hmms', required=True,
        help="the --hmms path already in use, scanned only to avoid id collisions, never copied")
    ap.add_argument('--out-hmm', default='extra_hmms_chunk.hmm')
    ap.add_argument('--out-mapping', default='extra_hmms_mapping.tsv')
    ap.add_argument('extra_hmms', help='a single .hmm file or a directory of them')
    args = ap.parse_args()

    if os.path.isdir(args.extra_hmms):
        sources = sorted(glob.glob(os.path.join(args.extra_hmms, '*.hmm')))
        if not sources:
            sys.exit(f"error: no .hmm files found in {args.extra_hmms}")
    elif os.path.isfile(args.extra_hmms):
        sources = [args.extra_hmms]
    else:
        sys.exit(f"error: {args.extra_hmms} is neither a file nor a directory")

    # Every source is validated before anything is written, so a bad file
    # later in the list can never leave a partial extra_hmms_chunk.hmm behind.
    records_by_src = {}
    for src in sources:
        try:
            text = read_hmm_text(src)
        except OSError as e:
            sys.exit(f"error: could not read {src}: {e}")
        if not text.lstrip().startswith('HMMER3/'):
            sys.exit(f"error: {src} does not look like an HMMER3 profile (no HMMER3/ header)")
        try:
            records = list(iter_hmm_records(text))
            for record in records:
                validate_record(record, src)
        except ValueError as e:
            sys.exit(f"error: {e}")
        records_by_src[src] = records

    used = existing_synthetic_ids(args.base_hmms)
    mapping = []

    with open(args.out_hmm, 'w') as out:
        for src, records in records_by_src.items():
            for record in records:
                m = NAME_RE.search(record)
                original_name = m.group(1) if m else os.path.splitext(os.path.basename(src))[0]
                synthetic_id = next_free_id(used)
                used.add(synthetic_id)
                renamed = NAME_RE.sub(f'NAME  {synthetic_id}', record, count=1)
                out.write(renamed)
                mapping.append((synthetic_id, original_name, os.path.abspath(src)))
                print(f"extra-hmm: '{original_name}' -> {synthetic_id} (from {src})", file=sys.stderr)

    with open(args.out_mapping, 'w') as f:
        f.write('synthetic_id\toriginal_name\toriginal_source\n')
        for row in mapping:
            f.write('\t'.join(row) + '\n')


if __name__ == '__main__':
    main()
