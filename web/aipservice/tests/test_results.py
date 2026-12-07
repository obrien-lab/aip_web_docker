"""Tests for parsing the offset pipeline's result tables (aipservice/results.py)."""
import io
import os
import shutil
import tempfile

from django.test import SimpleTestCase, TestCase, override_settings
from django.urls import reverse

from aipservice import results

from .test_views import make_job

# Same layout as written by aip.asite_algorithm_improved_second_offset_correction.
OFFSETS_TAB = (
    "\n\nMost probable Offsets for Fragment Size and Frame (including coverage data)\n"
    "Frag size\tFrame_0\tFrame_1\tFrame_2\n"
    "28\t15\t15\t18\n"
    "29\t15\tNA\n"
    "\n\nPerc of genes (including coverage data)\n"
    "Frag size\tFrame_0\tFrame_1\tFrame_2\n"
    "28\t80.0\t70.0\t65.0\n"
    "29\t75.0\tNA\tNA\n"
    "\n\n\tNumber of genes\nFrag/Frame\t0\t1\t2\n"
    "28\t120\t110\t100\n"
    "29\t90\tNA\t80\n"
    "\n\n\tNumber of reads\nFrag/Frame\t0\t1\t2\n"
    "28\t300\t200\t100\n"
    "29\t200\t100\t100\n"
)

PERC_TAB = (
    "Percentage of genes\nFrag/Frame\t0\t1\t2\n"
    "28\t10.0\t90.0\t\t20.0\t80.0\t\t30.0\t70.0\t\n"
    "29\t50.0\t50.0\t\t\t100.0\t0.0\t\n"  # frame 1 had no data
)


class ReadSectionsTests(SimpleTestCase):
    def test_reads_each_titled_table_and_skips_headers(self):
        sections = results.read_sections(io.StringIO(OFFSETS_TAB), (results.OFFSETS, results.NUMBER_OF_READS))
        self.assertEqual(sections[results.OFFSETS], [["28", "15", "15", "18"], ["29", "15", "NA"]])
        self.assertEqual(sections[results.NUMBER_OF_READS], [["28", "300", "200", "100"], ["29", "200", "100", "100"]])


class FragmentSizeHistogramTests(SimpleTestCase):
    def test_percentages_of_all_reads(self):
        traces = results.fragment_size_histogram([["28", "300", "200", "100"], ["29", "200", "100", "100"]])
        self.assertEqual([t["name"] for t in traces], ["Frame 0", "Frame 1", "Frame 2"])
        self.assertEqual(traces[0]["x"], ["28", "29"])
        self.assertEqual(traces[0]["y"], [30.0, 20.0])
        self.assertAlmostEqual(sum(sum(t["y"]) for t in traces), 100.0)

    def test_no_reads_does_not_divide_by_zero(self):
        traces = results.fragment_size_histogram([["28", "0", "0", "0"]])
        self.assertEqual(traces[0]["y"], [0])


class OffsetDistributionTests(SimpleTestCase):
    def test_parses_each_frame(self):
        traces = results.offset_distribution(io.StringIO(PERC_TAB))
        self.assertEqual(traces[0][0], {"x": [0, 3], "y": ["10.0", "90.0"], "type": "bar", "name": "28"})
        self.assertEqual(traces[2][0]["y"], ["30.0", "70.0"])

    def test_frame_without_data_does_not_shift_the_others(self):
        traces = results.offset_distribution(io.StringIO(PERC_TAB))
        self.assertEqual(traces[1][1]["y"], [])
        self.assertEqual(traces[2][1]["y"], ["100.0", "0.0"])

    def test_ignores_bootstrap_sections(self):
        bootstrap = "Perc of gene bootstrap results (AVERAGE)\nFrag\t0\t3\n28\t1\t2\t\t3\t4\t\t5\t6\t\n"
        traces = results.offset_distribution(io.StringIO(PERC_TAB + bootstrap))
        self.assertEqual(len(traces[0]), 2)


class OffsetResultsEndpointTests(TestCase):
    def setUp(self):
        self.media = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.media)
        override = override_settings(MEDIA_ROOT=self.media)
        override.enable()
        self.addCleanup(override.disable)
        self.job = make_job(status="SUCCESS")

    def url(self):
        return reverse("get_offset_results", args=[self.job.task_id])

    def test_missing_results_are_404(self):
        self.assertEqual(self.client.get(self.url()).status_code, 404)

    def test_returns_chart_data(self):
        folder = os.path.join(self.media, "output", str(self.job.id))
        os.makedirs(folder)
        for name, content in ((results.OFFSETS_FILE, OFFSETS_TAB), (results.PERC_FILE, PERC_TAB)):
            with open(os.path.join(folder, name), "w") as f:
                f.write(content)

        data = self.client.get(self.url()).json()
        self.assertEqual(data["offsets"], [["28", "15", "15", "18"], ["29", "15", "NA", "NA"]])
        self.assertEqual(data["genes"][1], ["29", "90", "NA", "80"])
        self.assertEqual(set(data["offset_pct"]), {"0", "1", "2"})
        self.assertEqual(len(data["frag_size_hist"]), 3)
