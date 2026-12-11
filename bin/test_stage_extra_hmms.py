#!/usr/bin/env python3
"""
Tests for stage_extra_hmms.py's validation of custom HMM profiles: genuine
hmmbuild output must stage successfully, and truncated, non-HMM, wrong-
alphabet, or hand-stripped-header files must all be rejected with a clear
error rather than silently merged in alongside the real KOfam profiles.

Builds its fixtures with the real `hmmbuild` (skips if not installed) rather
than hand-writing fake .hmm text, so a passing valid-profile case is proof
this matches what hmmbuild actually produces, not just what the validator
expects.

Usage: python3 bin/test_stage_extra_hmms.py
"""
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stage_extra_hmms as sh

HAVE_HMMBUILD = shutil.which('hmmbuild') is not None

# Two short, self-contained alignments -- real enough for hmmbuild to
# calibrate against, small enough to build in milliseconds.
PROTEIN_STO = """\
# STOCKHOLM 1.0
seq1   MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGSKF
seq2   MKTAYIAKQRQISFVKSHFSRQLEEKLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGSKF
//
"""

DNA_STO = """\
# STOCKHOLM 1.0
seq1   ATGAAAACCGCGTATATCGCCAAACAGCGCCAGATTAGCTTTGTGAAAAGCCACTTTAGCCGCCAGCTGGAAGAACGCCTG
seq2   ATGAAAACCGCGTATATCGCCAAACAGCGCCAGATTAGCTTTGTGAAAAGCCACTTTAGCCGCCAGCTGGAAGAGCGCCTG
//
"""


def hmmbuild(sto_text, out_path, extra_args=()):
    with tempfile.NamedTemporaryFile('w', suffix='.sto', delete=False) as f:
        f.write(sto_text)
        sto_path = f.name
    try:
        subprocess.run(
            ['hmmbuild', *extra_args, out_path, sto_path],
            check=True, capture_output=True, text=True,
        )
    finally:
        os.unlink(sto_path)


@unittest.skipUnless(HAVE_HMMBUILD, "hmmbuild not installed")
class TestValidateRecord(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix='stage_extra_hmms_test_')
        cls.valid_hmm = os.path.join(cls.tmpdir, 'valid.hmm')
        hmmbuild(PROTEIN_STO, cls.valid_hmm, extra_args=['--amino'])
        with open(cls.valid_hmm) as f:
            cls.valid_text = f.read()

        cls.dna_hmm = os.path.join(cls.tmpdir, 'dna.hmm')
        hmmbuild(DNA_STO, cls.dna_hmm, extra_args=['--dna'])
        with open(cls.dna_hmm) as f:
            cls.dna_text = f.read()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpdir, ignore_errors=True)

    def test_genuine_hmmbuild_output_is_accepted(self):
        sh.validate_record(self.valid_text, 'valid.hmm')  # must not raise

    def test_truncated_record_rejected(self):
        truncated = self.valid_text[: len(self.valid_text) // 2]
        with self.assertRaisesRegex(ValueError, "terminator"):
            sh.validate_record(truncated, 'truncated.hmm')

    def test_non_hmm_garbage_rejected(self):
        with self.assertRaisesRegex(ValueError, "HMMER3"):
            sh.validate_record("not an hmm file\njust text\n", 'garbage.hmm')

    def test_dna_alphabet_rejected(self):
        with self.assertRaisesRegex(ValueError, "ALPH is 'dna'"):
            sh.validate_record(self.dna_text, 'dna.hmm')

    def test_missing_required_field_rejected(self):
        stripped = re.sub(r'^LENG\s+\S+\n', '', self.valid_text, flags=re.MULTILINE)
        with self.assertRaisesRegex(ValueError, "LENG"):
            sh.validate_record(stripped, 'no_leng.hmm')

    def test_missing_stats_rejected(self):
        stripped = re.sub(r'^STATS LOCAL.*\n', '', self.valid_text, flags=re.MULTILINE)
        with self.assertRaisesRegex(ValueError, "STATS LOCAL"):
            sh.validate_record(stripped, 'no_stats.hmm')

    def test_iter_hmm_records_splits_concatenated_file(self):
        combined = self.valid_text + self.valid_text
        records = list(sh.iter_hmm_records(combined))
        self.assertEqual(len(records), 2)
        for r in records:
            sh.validate_record(r, 'combined.hmm')  # must not raise


@unittest.skipUnless(HAVE_HMMBUILD, "hmmbuild not installed")
class TestMainCLI(unittest.TestCase):
    """End-to-end: invoke the script exactly as STAGE_EXTRA_HMMS does."""

    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix='stage_extra_hmms_cli_test_')
        cls.valid_hmm = os.path.join(cls.tmpdir, 'valid.hmm')
        hmmbuild(PROTEIN_STO, cls.valid_hmm, extra_args=['--amino'])
        cls.base_hmms = os.path.join(cls.tmpdir, 'base_hmms')
        os.makedirs(cls.base_hmms, exist_ok=True)
        cls.script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'stage_extra_hmms.py')

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpdir, ignore_errors=True)

    def _run(self, extra_hmms_path):
        out_hmm = os.path.join(self.tmpdir, 'out.hmm')
        out_mapping = os.path.join(self.tmpdir, 'out.tsv')
        result = subprocess.run(
            [sys.executable, self.script, '--base-hmms', self.base_hmms,
             '--out-hmm', out_hmm, '--out-mapping', out_mapping, extra_hmms_path],
            capture_output=True, text=True,
        )
        return result, out_hmm, out_mapping

    def test_valid_profile_staged_with_synthetic_id(self):
        result, out_hmm, out_mapping = self._run(self.valid_hmm)
        self.assertEqual(result.returncode, 0, result.stderr)
        with open(out_mapping) as f:
            rows = f.read().splitlines()
        self.assertEqual(rows[1].split('\t')[0], 'K99002')
        with open(out_hmm) as f:
            self.assertIn('NAME  K99002', f.read())

    def test_gzipped_profile_is_decompressed_transparently(self):
        # Pfam's HMM-download API (among others) serves gzip content without
        # a .gz extension -- a real failure mode hit in practice, not a
        # hypothetical one.
        gzipped = os.path.join(self.tmpdir, 'gzipped.hmm')
        with open(self.valid_hmm, 'rb') as src, gzip.open(gzipped, 'wb') as dst:
            dst.write(src.read())
        result, out_hmm, out_mapping = self._run(gzipped)
        self.assertEqual(result.returncode, 0, result.stderr)
        with open(out_mapping) as f:
            self.assertIn('K99002', f.read())

    def test_corrupt_profile_rejected_with_nonzero_exit(self):
        corrupt = os.path.join(self.tmpdir, 'corrupt.hmm')
        with open(self.valid_hmm) as f:
            full = f.read()
        with open(corrupt, 'w') as f:
            f.write(full[: len(full) // 2])
        result, out_hmm, _ = self._run(corrupt)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('terminator', result.stderr)
        self.assertFalse(os.path.exists(out_hmm), "no chunk file should be written on rejection")


if __name__ == '__main__':
    unittest.main()
