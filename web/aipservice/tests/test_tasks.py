"""Tests for the job lifecycle in aipservice/tasks.py: status transitions, failures, races with cancel."""
import os
import shutil
import tempfile
from datetime import timedelta
from unittest import mock

from billiard.exceptions import Terminated
from celery.exceptions import SoftTimeLimitExceeded
from django.core import mail
from django.test import TestCase, override_settings
from django.utils import timezone

from aipservice import tasks
from aipservice.aip import PipelineError
from aipservice.models import AsiteOffsetsJob, Job
from aipservice.paths import output_dir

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
        self.assertEqual(mail.outbox[0].subject, "Ribo-Seq A-site identifier job has finished")
        self.assertIn(f"https://example.org/offset_report/{self.job.task_id}/", mail.outbox[0].body)

    def test_pipeline_error_is_recorded_for_the_user(self):
        def pipeline(job, folder):
            raise PipelineError("Samtools failed. Check the input bam file.")

        with self.assertLogs("aipservice.tasks", "WARNING"):
            self.assertEqual(self.run_job(pipeline), "ERROR")
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "ERROR")
        self.assertEqual(self.job.error_message, "Samtools failed. Check the input bam file.")
        self.assertIn("failed", mail.outbox[0].body)
        self.assertEqual(mail.outbox[0].subject, "Ribo-Seq A-site identifier job has failed")

    def test_unexpected_error_details_are_not_shown_to_the_user(self):
        def pipeline(job, folder):
            raise FileNotFoundError("[Errno 2] No such file or directory: '/files/input/3/bam/patientX.bam'")

        with self.assertLogs("aipservice.tasks", "ERROR") as logs:
            self.run_job(pipeline)
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "ERROR")
        self.assertIn("failed unexpectedly (FileNotFoundError)", self.job.error_message)
        self.assertNotIn("/files/", self.job.error_message)
        self.assertIn("patientX.bam", "\n".join(logs.output))  # details stay in the worker log

    def test_time_limit_is_reported(self):
        def pipeline(job, folder):
            raise SoftTimeLimitExceeded()

        with self.assertLogs("aipservice.tasks", "WARNING"):
            self.run_job(pipeline)
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "ERROR")
        self.assertIn("did not finish within 5 hours", self.job.error_message)

    def test_outcome_is_recorded_before_scratch_cleanup(self):
        """After a soft time limit only a minute is left; slow cleanup must not stop the job being marked ERROR."""
        def pipeline(job, folder):
            os.makedirs(os.path.join(folder, "scratch"))
            raise SoftTimeLimitExceeded()

        status_during_cleanup = []

        def rmtree(path, **kwargs):
            status_during_cleanup.append(Job.objects.get(id=self.job.id).status)

        with self.assertLogs("aipservice.tasks", "WARNING"), mock.patch("aipservice.tasks.shutil.rmtree", rmtree):
            self.run_job(pipeline)
        self.assertEqual(status_during_cleanup, ["ERROR"])

    def test_scratch_folder_is_removed(self):
        scratch = os.path.join(output_dir(self.job.id), "scratch")
        self.run_job(lambda job, folder: os.makedirs(scratch))
        self.assertFalse(os.path.exists(scratch))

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

    @mock.patch("aipservice.tasks.run_offset")
    def test_offset_task_accepts_messages_queued_by_the_previous_release(self, run_offset):
        legacy_args = ["example.org", self.job.id, "yeast", "x", "x", "x", 20, 35, False, 0, 1, 70, 5, "", True,
                       "genome", False]
        tasks.offset_task.apply(args=legacy_args)
        run_offset.assert_called_once()
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, "SUCCESS")
        self.assertIn(f"https://example.org/offset_report/{self.job.task_id}/", mail.outbox[0].body)


class SenderAddressTests(TestCase):
    def test_full_address_is_used_as_is(self):
        with override_settings(EMAIL_HOST_USER="aip@example.com"):
            self.assertEqual(tasks.sender_address(), '"A-site Identifier" <aip@example.com>')

    def test_bare_gmail_username_gets_the_domain(self):
        with override_settings(EMAIL_HOST_USER="aipnotify"):
            self.assertEqual(tasks.sender_address(), '"A-site Identifier" <aipnotify@gmail.com>')


class ExpireStaleJobsTests(TestCase):
    def test_running_job_past_the_hard_limit_is_marked_error(self):
        old = timezone.now() - timedelta(seconds=tasks.HARD_TIME_LIMIT + 60)
        stale = make_job(status="RUNNING", start_date=old)
        live = make_job(status="RUNNING", start_date=timezone.now())
        pending = make_job(status="PENDING")
        AsiteOffsetsJob.objects.filter(id=pending.id).update(create_date=old)

        with self.assertLogs("aipservice.tasks", "WARNING"):
            self.assertEqual(tasks.expire_stale_jobs(), 1)
        for job in (stale, live, pending):
            job.refresh_from_db()
        self.assertEqual(stale.status, "ERROR")
        self.assertIn("stopped unexpectedly", stale.error_message)
        self.assertEqual(live.status, "RUNNING")
        self.assertEqual(pending.status, "PENDING")

    def test_jobs_claimed_before_start_date_existed_use_the_creation_date(self):
        old = timezone.now() - timedelta(seconds=tasks.HARD_TIME_LIMIT + 60)
        stale = make_job(status="RUNNING")
        recent = make_job(status="RUNNING")
        AsiteOffsetsJob.objects.filter(id=stale.id).update(create_date=old)

        with self.assertLogs("aipservice.tasks", "WARNING"):
            tasks.expire_stale_jobs()
        stale.refresh_from_db()
        recent.refresh_from_db()
        self.assertEqual(stale.status, "ERROR")
        self.assertEqual(recent.status, "RUNNING")

    def test_claiming_a_job_records_its_start(self):
        job = make_job(status="PENDING")
        self.assertIsNotNone(tasks.claim_job(AsiteOffsetsJob, job.id).start_date)


class TaskOptionsTests(TestCase):
    def test_cancellation_is_an_expected_outcome(self):
        for task in (tasks.offset_task, tasks.profile_task):
            self.assertIn(Terminated, task.throws)
