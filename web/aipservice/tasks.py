"""Celery tasks that run the A-site pipeline for a submitted job.

A task receives only the job's id and reads its parameters from the database, which keeps the
database the single source of truth and keeps queued messages small and stable across code changes.

Status changes are conditional updates (compare-and-set), so a job can never be pushed backwards
by a race between the web app and the worker:

    PENDING --claim--> RUNNING --finish--> SUCCESS | ERROR
       \\                 \\
        `-----------------`--> CANCELED   (cancel_job view; a later finish is ignored)

A job whose worker died (hard time limit, crash, restart) cannot record its own outcome, so RUNNING
jobs older than the hard time limit are marked ERROR when a worker starts and before each job runs.
"""
import logging
import os
import shutil
from datetime import timedelta

from billiard.exceptions import Terminated
from celery import shared_task
from celery.exceptions import SoftTimeLimitExceeded
from celery.signals import worker_ready
from django.conf import settings
from django.core.mail import send_mail
from django.db import models
from django.urls import reverse
from django.utils import timezone

from .aip import PipelineError, run_offset, run_profile
from .models import AsiteOffsetsJob, AsiteProfilesJob, Job
from .paths import output_dir

logger = logging.getLogger(__name__)

Status = Job.Status

# Seconds; the hard limit gives the soft-limit handler a minute to record the failure.
SOFT_TIME_LIMIT = 5 * 60 * 60
HARD_TIME_LIMIT = SOFT_TIME_LIMIT + 60


def claim_job(model, job_id):
    """Move a job from PENDING to RUNNING. Returns the job, or None if it was canceled or already claimed."""
    claimed = model.objects.filter(id=job_id, status=Status.PENDING).update(
        status=Status.RUNNING, start_date=timezone.now()
    )
    if not claimed:
        logger.info("Job %s is no longer pending; skipping", job_id)
        return None
    return model.objects.get(id=job_id)


def finish_job(job, status, error_message=""):
    """Record the outcome, unless the job was canceled while running. Returns True if recorded."""
    updated = Job.objects.filter(id=job.id, status=Status.RUNNING).update(
        status=status, finish_date=timezone.now(), error_message=error_message[:2000]
    )
    if updated:
        job.refresh_from_db()
    return bool(updated)


def expire_stale_jobs():
    """Mark ERROR the RUNNING jobs that have outlived the hard time limit, so their worker must be gone.

    No live task can run past the hard limit, so this is safe with any number of workers. Jobs claimed
    before start_date existed have none; for them the creation date is the best available bound.
    """
    now = timezone.now()
    cutoff = now - timedelta(seconds=HARD_TIME_LIMIT)
    stale = Job.objects.filter(status=Status.RUNNING).filter(
        models.Q(start_date__lt=cutoff) | models.Q(start_date__isnull=True, create_date__lt=cutoff)
    )
    expired = stale.update(
        status=Status.ERROR, finish_date=now,
        error_message="The job stopped unexpectedly (time limit or server restart). Please submit it again.",
    )
    if expired:
        logger.warning("Marked %s stale RUNNING job(s) as ERROR", expired)
    return expired


@worker_ready.connect
def expire_stale_jobs_on_worker_start(**kwargs):
    try:
        expire_stale_jobs()
    except Exception:
        logger.exception("Could not expire stale jobs")


def sender_address():
    """EMAIL_HOST_USER may be a full address or, as older deployments set it, a bare Gmail username."""
    user = settings.EMAIL_HOST_USER
    address = user if "@" in user else f"{user}@gmail.com"
    return f'"A-site Identifier" <{address}>'


def send_notification_mail(job, site_url, report_url_name):
    if not getattr(settings, "EMAIL_HOST_USER", None) or not job.email:
        return
    url = f"{site_url}{reverse(report_url_name, args=[job.task_id])}"
    outcome = "has finished" if job.status == Status.SUCCESS else "has failed"
    try:
        send_mail(
            subject=f"Ribo-Seq A-site identifier job {outcome}",
            message=f"Your Ribo-Seq A-site identifier job \"{job.name}\" {outcome}. View it at {url}",
            from_email=sender_address(),
            recipient_list=[job.email],
        )
    except Exception:
        # A mail outage must not turn a successful job into a failed task.
        logger.exception("Could not send notification for job %s", job.id)


def run_job(model, job_id, site_url, report_url_name, pipeline):
    """Shared lifecycle for both job types: claim, run ``pipeline(job, folder)``, record the outcome, notify."""
    expire_stale_jobs()
    job = claim_job(model, job_id)
    if job is None:
        return None

    folder = output_dir(job.id)
    os.makedirs(folder, exist_ok=True)

    try:
        pipeline(job, folder)
    except SoftTimeLimitExceeded:
        logger.warning("Job %s exceeded the time limit", job.id)
        status, error = Status.ERROR, f"The job did not finish within {SOFT_TIME_LIMIT // 3600} hours."
    except PipelineError as e:
        logger.warning("Job %s failed: %s", job.id, e)
        status, error = Status.ERROR, str(e)
    except Exception as e:
        # The report page is public to anyone with the link, and exception text can contain server paths,
        # user ids and file names: show only the error type there; the traceback goes to the worker log.
        logger.exception("Job %s failed", job.id)
        status, error = Status.ERROR, (
            f"The analysis failed unexpectedly ({type(e).__name__}). "
            "Please check your input files, or contact us if the problem persists."
        )
    else:
        status, error = Status.SUCCESS, ""

    # Record the outcome before the slow part: after a soft time limit only a minute is left.
    recorded = finish_job(job, status, error)
    shutil.rmtree(os.path.join(folder, "scratch"), ignore_errors=True)
    if recorded:
        send_notification_mail(job, site_url, report_url_name)
    return status


def _offset_pipeline(job, folder):
    run_offset(
        folder, job.species, job.bam_file, job.annotation_file, job.fasta_file,
        job.min_frag, job.max_frag, job.three_prime, job.overlap,
        job.threshold_avg_reads, job.threshold_gene_pct, job.threshold_start_codon,
        job.filter_file or "", job.include, job.alignment_type, job.get_profile,
    )


def _profile_pipeline(job, folder):
    run_profile(
        folder, job.species, job.bam_file, job.annotation_file, job.fasta_file, job.offset_file,
        job.min_frag, job.max_frag, job.three_prime, job.overlap, job.alignment_type,
    )


def task_arguments(job_id, site_url, legacy_args):
    """Return (job_id, site_url), also for messages queued by the previous release.

    Those were sent as ``(domain, job_id, species, ...)``: a bare domain first, then every job
    parameter. The parameters are read from the database either way, so only the first two matter.
    TODO: remove once no message from before this release can still be in the queue.
    """
    if legacy_args:
        return site_url, f"https://{job_id}"
    return job_id, site_url


# Terminated is how cancel_job stops a running task (revoke with terminate=True). Listing it marks that as an
# expected outcome, so the worker does not log each cancel as a failure with a traceback.
@shared_task(soft_time_limit=SOFT_TIME_LIMIT, time_limit=HARD_TIME_LIMIT, throws=(Terminated,))
def offset_task(job_id, site_url, *legacy_args):
    """``site_url`` is the site's base URL with scheme, e.g. ``https://example.org``, for the email link."""
    job_id, site_url = task_arguments(job_id, site_url, legacy_args)
    return run_job(AsiteOffsetsJob, job_id, site_url, "offset_report", _offset_pipeline)


@shared_task(soft_time_limit=SOFT_TIME_LIMIT, time_limit=HARD_TIME_LIMIT, throws=(Terminated,))
def profile_task(job_id, site_url, *legacy_args):
    job_id, site_url = task_arguments(job_id, site_url, legacy_args)
    return run_job(AsiteProfilesJob, job_id, site_url, "profile_report", _profile_pipeline)
