"""The admin templates in web/templates/admin extend Django's own; check they still render with our additions."""
from django.contrib.auth.models import User
from django.test import TestCase
from django.urls import reverse

from .test_views import make_job


class AdminTemplateTests(TestCase):
    def setUp(self):
        admin = User.objects.create_superuser("admin", "admin@example.com", "pw")
        self.client.force_login(admin)
        self.job = make_job(status="SUCCESS")

    def get(self, url):
        response = self.client.get(url)
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        # The admin loads no Bootstrap or CDN jQuery of ours (only Django's own bundled jQuery): the dashboard needs neither.
        self.assertNotIn("bootstrap", html.lower())
        self.assertNotIn("ajax.googleapis.com", html)
        # Django's own: header, theme (dark mode) support.
        self.assertIn('id="site-name"', html)
        self.assertIn("admin/css/dark_mode.css", html)
        return html

    def test_dashboard_shows_statistics_and_apps(self):
        html = self.get(reverse("admin:index"))
        self.assertIn('class="admin-stats"', html)
        self.assertIn("/ajax/get_job_statistics/", html)
        self.assertIn("model-asiteoffsetsjob", html)  # Django's app list
        self.assertNotIn("recent-actions-module", html)

    def test_change_form_renders(self):
        html = self.get(reverse("admin:aipservice_asiteoffsetsjob_change", args=[self.job.pk]))
        self.assertIn('class="deletelink"', html)

    def test_delete_confirmation_renders(self):
        html = self.get(reverse("admin:aipservice_asiteoffsetsjob_delete", args=[self.job.pk]))
        self.assertIn("cancel-link", html)
