"""Tests for the job lifecycle in aipservice/tasks.py: status transitions, failures, races with cancel."""
import shutil
import tempfile
from unittest import mock

from celery.exceptions import SoftTimeLimitExceeded
from django.core import mail
from django.test import TestCase, override_settings

from aipservice import tasks
from aipservice.models import AsiteOffsetsJob, Job

from .test_views import make_job


class RunJobTests(TestCase):
    def setUp(self):
        media = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, media)
        override = override_settings(MEDIA_ROOT=media, EMAIL_HOST_USER="aip@example.com")
        override.enable()
        self.addCleanup(override.disable)
        self.job = make_job(status="PENDING")

    def run_job(self, pipeline):
        return tasks.run_job(AsiteOffsetsJob, self.job.id, "https://example.org", "offset_report", pipeline)

    def test_successful_run(self):
        seen = {}

        def pipeline(job, folder):
            seen["status"] = Job.objects.get(id=job.id).status

        self.assertEqual(self.run_job(pipeline), "SUCCESS")
        self.job.refresh_from_db()
        self.assertEqual(seen["status"], "RUNNING")
        self.assertEqual(self.job.status, "SUCCESS")
        self.assertIsNotNone(self.job.finish_date)
        self.assertEqual(self.job.error_message, "")
        self.assertEqual(len(mail.outbox), 1)
        self.assertIn(f"https://example.org/offset_report/{self.job.task_id}/", mail.outbox[0].body)

    def test_pipeline_error_is_recorded_for_the_user(self):
        def pipeline(job, folder):
            raise ValueError("BAM file has no reads")

        with self.assertLogs("aipservice.tasks", "ERROR"):
            self.assertEqual(self.run_job(pipeline), "ERROR")
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "ERROR")
        self.assertEqual(self.job.error_message, "ValueError: BAM file has no reads")
        self.assertIn("failed", mail.outbox[0].body)

    def test_time_limit_is_reported(self):
        def pipeline(job, folder):
            raise SoftTimeLimitExceeded()

        with self.assertLogs("aipservice.tasks", "WARNING"):
            self.run_job(pipeline)
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "ERROR")
        self.assertIn("did not finish within 5 hours", self.job.error_message)

    def test_job_canceled_before_start_never_runs(self):
        Job.objects.filter(id=self.job.id).update(status="CANCELED")
        pipeline = mock.Mock()
        self.assertIsNone(self.run_job(pipeline))
        pipeline.assert_not_called()
        self.assertEqual(mail.outbox, [])

    def test_a_job_is_only_claimed_once(self):
        """A redelivered message (e.g. after a worker restart) must not run the job a second time."""
        pipeline = mock.Mock()
        self.run_job(pipeline)
        self.run_job(pipeline)
        pipeline.assert_called_once()

    def test_cancel_during_run_is_not_overwritten(self):
        def pipeline(job, folder):
            Job.objects.filter(id=job.id).update(status="CANCELED")  # user cancels while it runs

        self.run_job(pipeline)
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "CANCELED")
        self.assertEqual(mail.outbox, [])

    @mock.patch("aipservice.tasks.send_mail", side_effect=OSError("SMTP down"))
    def test_mail_failure_does_not_fail_the_job(self, send_mail):
        with self.assertLogs("aipservice.tasks", "ERROR"):
            self.assertEqual(self.run_job(mock.Mock()), "SUCCESS")
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "SUCCESS")

    @mock.patch("aipservice.tasks.run_offset")
    def test_offset_task_reads_parameters_from_the_database(self, run_offset):
        tasks.offset_task.apply(args=[self.job.id, "https://example.org"])
        run_offset.assert_called_once()
        args = run_offset.call_args.args
        self.assertEqual(args[1:5], ("yeast", "x", "x", "x"))
        self.assertEqual(args[5:7], (20, 35))
