"""Tests for file access, job submission and job management views."""
import os
import shutil
import tempfile
import uuid
from unittest import mock

from allauth.socialaccount.models import SocialApp
from django.contrib.auth.models import User
from django.contrib.sites.models import Site
from django.test import TestCase, override_settings
from django.urls import reverse

from aipservice.models import AsiteOffsetsJob


def make_job(user=None, status="RUNNING", **extra):
    fields = dict(
        name="job", user=user, email="a@example.com", task_id=str(uuid.uuid4()), status=status, species="yeast",
        bam_file="x", annotation_file="x", fasta_file="x", include=True, min_frag=20, max_frag=35,
        three_prime=False, overlap=0, threshold_avg_reads=1, threshold_gene_pct=70, threshold_start_codon=5,
        alignment_type="genome", get_profile=False,
    )
    fields.update(extra)
    return AsiteOffsetsJob.objects.create(**fields)


class MediaRootTestCase(TestCase):
    """Runs each test against a temporary MEDIA_ROOT with a sample file and two users' uploads."""

    def setUp(self):
        self.media = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.media)
        override = override_settings(MEDIA_ROOT=self.media)
        override.enable()
        self.addCleanup(override.disable)

        self.alice = User.objects.create_user("alice", password="pw")
        self.bob = User.objects.create_user("bob", password="pw")
        self.sample = self.write("input/default/BAM/sample.bam", b"sample")
        self.alice_file = self.write(f"input/users/{self.alice.id}/BAM/alice.bam", b"alice")
        self.bob_file = self.write(f"input/users/{self.bob.id}/BAM/bob.bam", b"bob")
        self.secret = self.write("secret.txt", b"secret")

    def write(self, relative_path, content):
        path = os.path.join(self.media, relative_path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(content)
        return path

    def download(self, path):
        return self.client.get(reverse("download", args=[path]))


class DownloadInputTests(MediaRootTestCase):
    def test_sample_files_are_public(self):
        response = self.download(self.sample)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(b"".join(response.streaming_content), b"sample")
        self.assertIn("attachment", response["Content-Disposition"])

    def test_files_outside_the_input_folders_are_refused(self):
        self.assertEqual(self.download(self.secret).status_code, 404)
        self.assertEqual(self.download("/etc/passwd").status_code, 404)

    def test_path_traversal_is_refused(self):
        traversal = os.path.join(self.media, "input", "default", "..", "..", "secret.txt")
        self.assertEqual(self.download(traversal).status_code, 404)

    def test_users_can_only_download_their_own_uploads(self):
        self.assertEqual(self.download(self.alice_file).status_code, 404)  # anonymous
        self.client.force_login(self.alice)
        self.assertEqual(self.download(self.alice_file).status_code, 200)
        self.assertEqual(self.download(self.bob_file).status_code, 404)


class DownloadOutputTests(MediaRootTestCase):
    def setUp(self):
        super().setUp()
        self.job = make_job(status="SUCCESS")
        self.write(f"output/{self.job.id}/A-site_offsets.tab", b"offsets")

    def test_result_file_is_served_by_task_id(self):
        url = reverse("download_output", args=[self.job.task_id, "A-site_offsets.tab"])
        response = self.client.get(url)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(b"".join(response.streaming_content), b"offsets")

    def test_unknown_task_id_or_file_is_404(self):
        self.assertEqual(self.client.get(reverse("download_output", args=["nope", "A-site_offsets.tab"])).status_code, 404)
        self.assertEqual(self.client.get(reverse("download_output", args=[self.job.task_id, "missing.tab"])).status_code, 404)

    def test_report_page_links_to_results(self):
        response = self.client.get(reverse("offset_report", args=[self.job.task_id]))
        self.assertContains(response, reverse("download_output", args=[self.job.task_id, "A-site_offsets.tab"]))


class DeleteFileTests(MediaRootTestCase):
    def url(self, name):
        return reverse("delete_file", args=[name])

    def test_requires_post(self):
        self.client.force_login(self.alice)
        self.assertEqual(self.client.get(self.url("alice.bam")).status_code, 405)
        self.assertTrue(os.path.exists(self.alice_file))

    def test_requires_login(self):
        response = self.client.post(self.url("alice.bam"))
        self.assertEqual(response.status_code, 302)
        self.assertIn(reverse("account_login"), response["Location"])
        self.assertTrue(os.path.exists(self.alice_file))

    def test_deletes_own_file(self):
        self.client.force_login(self.alice)
        self.assertRedirects(self.client.post(self.url("alice.bam")), reverse("datasets"))
        self.assertFalse(os.path.exists(self.alice_file))

    def test_cannot_escape_own_folder(self):
        self.client.force_login(self.alice)
        response = self.client.post(self.url(f"../../{self.bob.id}/BAM/bob.bam"))
        self.assertEqual(response.status_code, 404)
        self.assertTrue(os.path.exists(self.bob_file))

    def test_missing_file_just_redirects(self):
        self.client.force_login(self.alice)
        self.assertRedirects(self.client.post(self.url("nothing.bam")), reverse("datasets"))


@mock.patch("aipservice.views.current_app.control.revoke")
class CancelJobTests(MediaRootTestCase):
    def test_requires_post(self, revoke):
        job = make_job(user=self.alice)
        self.client.force_login(self.alice)
        self.assertEqual(self.client.get(reverse("cancel_job", args=[job.id])).status_code, 405)
        revoke.assert_not_called()

    def test_owner_can_cancel(self, revoke):
        job = make_job(user=self.alice)
        self.client.force_login(self.alice)
        self.assertRedirects(self.client.post(reverse("cancel_job", args=[job.id])), reverse("job_list"))
        job.refresh_from_db()
        self.assertEqual(job.status, "CANCELED")
        revoke.assert_called_once_with(job.task_id, terminate=True)

    def test_finished_jobs_keep_their_outcome(self, revoke):
        job = make_job(user=self.alice, status="SUCCESS")
        self.client.force_login(self.alice)
        self.assertRedirects(self.client.post(reverse("cancel_job", args=[job.id])), reverse("job_list"))
        job.refresh_from_db()
        self.assertEqual(job.status, "SUCCESS")
        revoke.assert_not_called()

    def test_job_list_shows_cancel_as_a_post_form(self, revoke):
        job = make_job(user=self.alice)
        self.client.force_login(self.alice)
        response = self.client.get(reverse("job_list"))
        self.assertContains(response, f'<form method="post" action="{reverse("cancel_job", args=[job.id])}"')

    def test_other_users_cannot_cancel(self, revoke):
        job = make_job(user=self.alice)
        self.client.force_login(self.bob)
        self.assertEqual(self.client.post(reverse("cancel_job", args=[job.id])).status_code, 403)
        job.refresh_from_db()
        self.assertEqual(job.status, "RUNNING")
        revoke.assert_not_called()


@mock.patch("aipservice.views.offset_task.apply_async")
class SubmitOffsetJobTests(MediaRootTestCase):
    def form_data(self, **overrides):
        data = dict(
            name="test", species="yeast", bam_file=self.sample, annotation_file=self.sample, fasta_file=self.sample,
            filter_file="", include="on", min_frag=20, max_frag=35, overlap=0, threshold_avg_reads=1,
            threshold_gene_pct=70, threshold_start_codon=5, alignment_type="genome", email="a@example.com",
        )
        data.update(overrides)
        return data

    def test_valid_submission_queues_a_task_after_commit(self, apply_async):
        with self.captureOnCommitCallbacks() as callbacks:
            response = self.client.post(reverse("submit_offset"), self.form_data())
            apply_async.assert_not_called()  # nothing is queued before the job row is committed

        self.assertEqual(len(callbacks), 1)
        callbacks[0]()
        job = AsiteOffsetsJob.objects.get()
        self.assertEqual(job.status, "PENDING")
        self.assertRedirects(response, reverse("offset_report", args=[job.task_id]), fetch_redirect_response=False)
        # The task id is chosen up front, so the job row is complete before any worker sees it.
        apply_async.assert_called_once_with(args=[job.id, "http://example.com"], task_id=job.task_id)

    def test_https_request_gives_an_https_site_url(self, apply_async):
        with self.captureOnCommitCallbacks(execute=True):
            self.client.post(reverse("submit_offset"), self.form_data(), HTTP_X_FORWARDED_PROTO="https")
        job = AsiteOffsetsJob.objects.get()
        apply_async.assert_called_once_with(args=[job.id, "https://example.com"], task_id=job.task_id)

    def test_broker_outage_fails_the_job_instead_of_leaving_it_pending(self, apply_async):
        apply_async.side_effect = ConnectionError("redis is down")
        with self.assertLogs("aipservice.views", "ERROR"), self.captureOnCommitCallbacks(execute=True):
            response = self.client.post(reverse("submit_offset"), self.form_data())
        job = AsiteOffsetsJob.objects.get()
        self.assertRedirects(response, reverse("offset_report", args=[job.task_id]), fetch_redirect_response=False)
        self.assertEqual(job.status, "ERROR")
        self.assertIn("could not be queued", job.error_message)

    def test_paths_outside_the_input_folders_are_rejected(self, apply_async):
        response = self.client.post(reverse("submit_offset"), self.form_data(bam_file="/etc/passwd"))
        self.assertEqual(response.status_code, 200)
        self.assertFormError(response.context["form"], "bam_file", "Please choose one of the listed files.")
        self.assertFalse(AsiteOffsetsJob.objects.exists())
        apply_async.assert_not_called()

    def test_other_users_uploads_are_rejected(self, apply_async):
        self.client.force_login(self.alice)
        response = self.client.post(reverse("submit_offset"), self.form_data(fasta_file=self.bob_file))
        self.assertFormError(response.context["form"], "fasta_file", "Please choose one of the listed files.")
        apply_async.assert_not_called()


class PagesTests(MediaRootTestCase):
    def setUp(self):
        super().setUp()
        app = SocialApp.objects.create(provider="google", name="Google", client_id="id", secret="secret")
        app.sites.add(Site.objects.get_current())

    def test_public_pages_render(self):
        for name in ("home", "datasets", "submit_offset", "submit_profile", "account_login"):
            with self.subTest(page=name):
                self.assertEqual(self.client.get(reverse(name)).status_code, 200)

    def test_pages_load_supported_bootstrap(self):
        # Bootstrap 3 is end-of-life and flagged by vulnerability scans; the site uses Bootstrap 5.
        html = self.client.get(reverse("home")).content.decode()
        self.assertIn("npm/bootstrap@5.", html)
        self.assertNotIn("bootstrap/3.", html)
        self.assertNotIn("data-toggle=", html)  # Bootstrap 5 reads data-bs-toggle

    def test_login_page_shows_google_button_when_configured(self):
        self.assertContains(self.client.get(reverse("account_login")), "Sign in with Google")

    def test_job_list_requires_login(self):
        self.assertRedirects(self.client.get(reverse("job_list")), reverse("account_login"), fetch_redirect_response=False)


class LoginWithoutGoogleTests(TestCase):
    def test_login_page_works_before_google_is_configured(self):
        response = self.client.get(reverse("account_login"))
        self.assertEqual(response.status_code, 200)
        self.assertNotContains(response, "Sign in with Google")


class SubmitPageFileListTests(MediaRootTestCase):
    def test_anonymous_users_see_only_sample_files(self):
        from django.contrib.auth.models import AnonymousUser
        from aipservice.templatetags.file_list import file_list

        result = file_list(AnonymousUser(), "BAM")
        self.assertEqual([f["filepath"] for f in result["default_files"]], [self.sample])
        self.assertNotIn("my_files", result)

    def test_logged_in_users_also_see_their_own_uploads(self):
        self.client.force_login(self.alice)
        response = self.client.get(reverse("submit_offset"))
        self.assertContains(response, self.alice_file)
        self.assertNotContains(response, self.bob_file)

    def test_species_presets_use_media_root(self):
        for page in ("submit_offset", "submit_profile"):
            response = self.client.get(reverse(page))
            expected = os.path.join(self.media, "input", "default")
            self.assertContains(response, f'var DEFAULT_INPUT = "{expected}";')
            self.assertNotContains(response, "'/files/input")
