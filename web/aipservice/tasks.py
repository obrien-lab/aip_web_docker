"""Celery tasks that run the A-site pipeline for a submitted job.

A task receives only the job's id and reads its parameters from the database, which keeps the
database the single source of truth and keeps queued messages small and stable across code changes.

Status changes are conditional updates (compare-and-set), so a job can never be pushed backwards
by a race between the web app and the worker:

    PENDING --claim--> RUNNING --finish--> SUCCESS | ERROR
       \\                 \\
        `-----------------`--> CANCELED   (cancel_job view; a later finish is ignored)
"""
import logging
import os

from celery import shared_task
from celery.exceptions import SoftTimeLimitExceeded
from django.conf import settings
from django.core.mail import send_mail
from django.urls import reverse
from django.utils import timezone

from .aip import run_offset, run_profile
from .models import AsiteOffsetsJob, AsiteProfilesJob, Job
from .paths import output_dir

logger = logging.getLogger(__name__)

Status = Job.Status

# Seconds; the hard limit gives the soft-limit handler a minute to record the failure.
SOFT_TIME_LIMIT = 5 * 60 * 60
HARD_TIME_LIMIT = SOFT_TIME_LIMIT + 60


def claim_job(model, job_id):
    """Move a job from PENDING to RUNNING. Returns the job, or None if it was canceled or already claimed."""
    claimed = model.objects.filter(id=job_id, status=Status.PENDING).update(status=Status.RUNNING)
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


def send_notification_mail(job, domain, report_url_name):
    if not getattr(settings, "EMAIL_HOST_USER", None) or not job.email:
        return
    url = f"{domain}{reverse(report_url_name, args=[job.task_id])}"
    outcome = "has finished" if job.status == Status.SUCCESS else "has failed"
    try:
        send_mail(
            subject=f"Ribo-Seq A-site identifier job {job.status.lower()}",
            message=f"Your Ribo-Seq A-site identifier job \"{job.name}\" {outcome}. View it at {url}",
            from_email=f'"A-site Identifier" <{settings.EMAIL_HOST_USER}>',
            recipient_list=[job.email],
        )
    except Exception:
        # A mail outage must not turn a successful job into a failed task.
        logger.exception("Could not send notification for job %s", job.id)


def run_job(model, job_id, domain, report_url_name, pipeline):
    """Shared lifecycle for both job types: claim, run ``pipeline(job, folder)``, record the outcome, notify."""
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
    except Exception as e:
        logger.exception("Job %s failed", job.id)
        status, error = Status.ERROR, f"{type(e).__name__}: {e}"
    else:
        status, error = Status.SUCCESS, ""

    if finish_job(job, status, error):
        send_notification_mail(job, domain, report_url_name)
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


@shared_task(soft_time_limit=SOFT_TIME_LIMIT, time_limit=HARD_TIME_LIMIT)
def offset_task(job_id, domain):
    return run_job(AsiteOffsetsJob, job_id, domain, "offset_report", _offset_pipeline)


@shared_task(soft_time_limit=SOFT_TIME_LIMIT, time_limit=HARD_TIME_LIMIT)
def profile_task(job_id, domain):
    return run_job(AsiteProfilesJob, job_id, domain, "profile_report", _profile_pipeline)
