"""Unit tests for the pure helper functions of the A-site IP pipeline (aipservice/aip.py)."""
import io
import logging
import os
import subprocess
import tempfile
from unittest import mock

from celery.exceptions import SoftTimeLimitExceeded
from django.test import SimpleTestCase

from aipservice import aip


class ReadFastaTests(SimpleTestCase):
    def test_yields_each_record_with_joined_sequence(self):
        fasta = io.StringIO(">chrI\nACGT\nTTGA\n>chrII\nGGCC\n")
        self.assertEqual(list(aip.read_fasta(fasta)), [(">chrI", "ACGTTTGA"), (">chrII", "GGCC")])

    def test_empty_input(self):
        self.assertEqual(list(aip.read_fasta(io.StringIO(""))), [])


class FindOverlappingGenesTests(SimpleTestCase):
    def setUp(self):
        self.cds = {
            "geneA": [(100, 200)],
            "geneB": [(150, 300)],  # overlaps A, same strand
            "geneC": [(180, 260)],  # overlaps A and B, but on the other strand
            "geneD": [(1000, 1100)],
        }
        self.genes = {"geneA": ("chrI", "+"), "geneB": ("chrI", "+"), "geneC": ("chrI", "-"), "geneD": ("chrI", "+")}

    def test_reports_same_strand_overlaps_only(self):
        self.assertEqual(aip.find_overlapping_genes(self.cds, self.genes), ["geneA", "geneB"])

    def test_extra_length_widens_the_window(self):
        cds = {"geneA": [(100, 200)], "geneE": [(210, 300)]}
        genes = {"geneA": ("chrI", "+"), "geneE": ("chrI", "+")}
        self.assertEqual(aip.find_overlapping_genes(cds, genes, extra_len=0), [])
        self.assertEqual(aip.find_overlapping_genes(cds, genes, extra_len=20), ["geneA", "geneE"])


class ParseOffsetValuesTests(SimpleTestCase):
    def test_integer_offsets(self):
        offsets = aip.parse_offset_values({20: ["15", "12", "18"]}, 20, 20)
        self.assertEqual(offsets, {20: {0: 15, 1: 12, 2: 18}})

    def test_ambiguous_and_missing_offsets_become_none(self):
        # Regression: these branches used to assign to logger.warn instead of logging,
        # which crashed when no job logger had been configured.
        with self.assertLogs(aip.logger, "WARNING") as logs:
            offsets = aip.parse_offset_values({20: ["15/18", "12"]}, 20, 20)
        self.assertEqual(offsets, {20: {0: None, 1: 12, 2: None}})
        self.assertEqual(len(logs.records), 2)


class OffsetFileTests(SimpleTestCase):
    def test_reads_tab_separated_offset_table(self):
        with tempfile.NamedTemporaryFile("w", suffix=".tab", delete=False) as f:
            f.write("20\t15\t12\t18\n21\t15/18\t15\t15\n")
        self.addCleanup(os.remove, f.name)
        self.assertEqual(
            aip.get_offset_dict_from_file(f.name),
            {20: {0: "15", 1: "12", 2: "18"}, 21: {0: "15/18", 1: "15", 2: "15"}},
        )


class CountStuffAllOffsetsTests(SimpleTestCase):
    def test_counts_and_percentages_above_cutoff(self):
        sums, percs = aip.count_stuff_all_offsets(5, {12: [1, 6, 9], 15: [10]}, less=False)
        self.assertEqual(sums, {12: 2, 15: 1})
        self.assertEqual(percs, {12: 66.67, 15: 33.33})

    def test_no_values_gives_na(self):
        _, percs = aip.count_stuff_all_offsets(5, {12: [1], 15: [2]}, less=False)
        self.assertEqual(percs, {12: "NA", 15: "NA"})


class SecondarySelectionTests(SimpleTestCase):
    def test_condition_met(self):
        reads = [1, 0, 0, 30, 0, 0, 20, 0, 0, 10]
        met, diff = aip.secondary_selection_conditions(reads, frame=0, threshold=5)
        self.assertTrue(met)
        self.assertEqual(diff, 19)

    def test_condition_not_met_when_first_codon_is_high(self):
        reads = [50, 0, 0, 30, 0, 0, 20, 0, 0, 10]
        met, _ = aip.secondary_selection_conditions(reads, frame=0, threshold=5)
        self.assertFalse(met)


class SetLoggerTests(SimpleTestCase):
    def test_each_job_logs_only_to_its_own_folder(self):
        with tempfile.TemporaryDirectory() as first, tempfile.TemporaryDirectory() as second:
            aip.set_logger(first)
            aip.set_logger(second)
            aip.logger.info("second job")
            file_handlers = [h for h in aip.logger.handlers if isinstance(h, logging.FileHandler)]
            self.assertEqual(len(file_handlers), 1)
            for handler in file_handlers:
                handler.close()
            with open(os.path.join(first, "aip.log")) as f:
                self.assertNotIn("second job", f.read())


class ProcessBamFileTests(SimpleTestCase):
    def test_samtools_failure_gives_a_clear_message(self):
        error = subprocess.CalledProcessError(1, ["samtools"])
        with tempfile.TemporaryDirectory() as folder, mock.patch("aipservice.aip.subprocess.run", side_effect=error):
            with self.assertLogs("aipservice.aip", "ERROR"), self.assertRaisesMessage(aip.PipelineError, "Samtools failed"):
                aip.processBamFile(folder, "in.bam")

    def test_time_limit_is_not_reported_as_a_bad_bam_file(self):
        with tempfile.TemporaryDirectory() as folder, \
                mock.patch("aipservice.aip.subprocess.run", side_effect=SoftTimeLimitExceeded()):
            with self.assertRaises(SoftTimeLimitExceeded):
                aip.processBamFile(folder, "in.bam")
