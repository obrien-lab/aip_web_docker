import json
import logging
import os
import shutil
import uuid
from datetime import datetime

from celery import current_app
from django.conf import settings
from django.contrib.auth.decorators import login_required
from django.contrib.sites.models import Site
from django.core.exceptions import PermissionDenied
from django.db import transaction
from django.http import FileResponse, Http404, JsonResponse
from django.shortcuts import get_object_or_404, redirect, render
from django.utils import timezone
from django.views import View
from django.views.decorators.http import require_POST

from . import results
from .forms import AsiteOffsetsJobForm, AsiteProfilesJobForm, UploadFileForm, get_max_upload_size
from .models import AsiteOffsetsJob, AsiteProfilesJob, Job
from .paths import FILE_TYPES, get_filetype, input_dir, is_readable_input, is_within, output_dir, user_input_dir
from .tasks import offset_task, profile_task

logger = logging.getLogger(__name__)


def list_files_in_input_folder(subfolder):
    files = {}
    dest = input_dir(subfolder)
    for filetype in FILE_TYPES:
        dest_sub = os.path.join(dest, filetype)
        if os.path.exists(dest_sub):
            files[filetype] = [{"filename": f, "filepath": os.path.join(dest_sub, f)} for f in sorted(os.listdir(dest_sub))]
    return files


def list_files_in_output_folder(job_id):
    dest = output_dir(job_id)
    files = []
    if os.path.exists(dest):
        files = [{"filename": f, "filepath": os.path.join(dest, f)} for f in sorted(os.listdir(dest))]
        files = [f for f in files if not os.path.isdir(f["filepath"])]
    return files


class HomeView(View):
    def get(self, request):
        return render(request, 'aipservice/home.html', {'max_file_size': settings.MAX_FILE_SIZE, 'max_store_days': settings.MAX_STORE_DAYS})
    
    
class UserProfileView(View):
    def get(self, request):
        return render(request, 'aipservice/user_profile.html')    
    
class UploadDataView(View):
    def get_context(self, user_id, form):
        context = {'form': form, 
                   'default_files': list_files_in_input_folder('default'),
                   'max_upload_size': get_max_upload_size(),
                   'max_store_days': settings.MAX_STORE_DAYS
                  }
        
        if user_id:
            my_files = {}
            listfiles = list_files_in_input_folder(os.path.join("users", user_id))
            for filetype, files in listfiles.items():
                my_files[filetype] = []
                for file in files:
                    my_files[filetype].append({"name": file["filename"], 
                     "path": file["filepath"],
                     "datetime": datetime.fromtimestamp(os.stat(file["filepath"]).st_mtime),
                     'size': os.path.getsize(file["filepath"])
                    })
            context["my_files"] = my_files
        return context
    
    def get(self, request):    
        form = UploadFileForm()        
        if request.user.is_authenticated:
            user_id = str(request.user.id)
        else:
            user_id = None
        return render(request, 'aipservice/datasets.html', self.get_context(user_id, form))
                         
    def post(self, request):
        if not request.user.is_authenticated:
            raise PermissionDenied
        form = UploadFileForm(request.POST, request.FILES)
        if form.is_valid():
            file = request.FILES['file']
            filename = os.path.basename(file.name)
            dest = os.path.join(user_input_dir(request.user), get_filetype(filename))
            os.makedirs(dest, exist_ok=True)

            with open(os.path.join(dest, filename), 'wb+') as destination:
                for chunk in file.chunks():
                    destination.write(chunk)
            return redirect('datasets')
        else:
            return render(request, 'aipservice/datasets.html', self.get_context(str(request.user.id), form))
        
    
def submit_job(request, form, task, report_url_name):
    """Save the job and queue its task.

    The task id is chosen here and stored with the job before anything is queued, so the job row is
    complete when the worker first reads it. The task is queued only once the transaction commits,
    so a worker can never pick up a job that is not in the database yet.
    """
    job = form.save(commit=False)
    job.status = Job.Status.PENDING
    job.task_id = str(uuid.uuid4())
    if request.user.is_authenticated:
        job.user = request.user
    job.save()

    # Scheme from the request (honours X-Forwarded-Proto), host from the Sites framework.
    site_url = f"{request.scheme}://{Site.objects.get_current().domain}"
    transaction.on_commit(lambda: enqueue_job(job, task, site_url))
    return redirect(report_url_name, task_id=job.task_id)


def enqueue_job(job, task, site_url):
    """Queue the job's task. If the broker is unreachable, fail the job visibly instead of leaving it PENDING."""
    try:
        task.apply_async(args=[job.id, site_url], task_id=job.task_id)
    except Exception:
        logger.exception("Could not queue job %s", job.id)
        Job.objects.filter(id=job.id, status=Job.Status.PENDING).update(
            status=Job.Status.ERROR, finish_date=timezone.now(),
            error_message="The job could not be queued because the job service is unavailable. Please try again later.",
        )


class SubmitJobView(View):
    form_class = None
    task = None
    template_name = None
    report_url_name = None

    def get(self, request):
        return render(request, self.template_name, {"form": self.form_class(user=request.user)})

    def post(self, request):
        form = self.form_class(request.POST, request.FILES, user=request.user)
        if not form.is_valid():
            return render(request, self.template_name, {"form": form})
        with transaction.atomic():
            return submit_job(request, form, self.task, self.report_url_name)


class SubmitOffsetView(SubmitJobView):
    form_class = AsiteOffsetsJobForm
    task = offset_task
    template_name = "aipservice/submit_offset.html"
    report_url_name = "offset_report"


class SubmitProfileView(SubmitJobView):
    form_class = AsiteProfilesJobForm
    task = profile_task
    template_name = "aipservice/submit_profile.html"
    report_url_name = "profile_report"


class OffsetReportView(View):
    def get(self, request, task_id):
        job = get_object_or_404(AsiteOffsetsJob, task_id=task_id)
        species = job.get_species_display()
        files = list_files_in_output_folder(str(job.id))        
        
        return render(request, 'aipservice/offset_report.html', {"job": job, "species": species, "files": files})
    
class ProfileReportView(View):
    def get(self, request, task_id):    
        job = get_object_or_404(AsiteProfilesJob, task_id=task_id)
        species = job.get_species_display()
        files = list_files_in_output_folder(str(job.id))
            
        return render(request, 'aipservice/profile_report.html', {"job": job, "species": species, "files": files})
    
class JobListView(View):
    def get(self, request):
        if not request.user.is_authenticated:
            return redirect('account_login')
        
        jobs = [{"title": "A-site Offset Jobs", 
                 "job_list": AsiteOffsetsJob.objects.filter(user=request.user).order_by('-id'),
                 "link": "offset_report"},
                {"title": "A-site Profile Jobs",
                 "job_list": AsiteProfilesJob.objects.filter(user=request.user).order_by('-id'),
                 "link": "profile_report"}]
        return render(request, 'aipservice/job_list.html', {"jobs": jobs})

def get_job_statistics(request): 
    if not request.user.is_superuser:
        raise PermissionDenied
            
    job_count = Job.objects.count()
    email_count = Job.objects.values("email").distinct().count()
    github_stats = None
    if 'GITHUB_STATS_FILE' in os.environ:
        filepath = os.path.join(settings.MEDIA_ROOT, os.environ['GITHUB_STATS_FILE'])
        if os.path.exists(filepath):
            with open(filepath, 'r') as f:
                github_stats = json.load(f)

    return JsonResponse({'job_count': job_count,
                         'email_count': email_count,
                         'github_stats': github_stats
                        })

def get_offset_results(request, task_id):
    job = get_object_or_404(AsiteOffsetsJob, task_id=task_id)
    try:
        data = results.load_offset_results(output_dir(job.id))
    except FileNotFoundError:
        raise Http404
    return JsonResponse(data)


def _file_response(path):
    if not os.path.isfile(path):
        raise Http404
    return FileResponse(open(path, "rb"), as_attachment=True, filename=os.path.basename(path))


def download(request, path):
    """Download an input file: a sample dataset, or one of the requesting user's uploads."""
    path = os.path.join("/", path)
    if not is_readable_input(path, request.user):
        raise Http404
    return _file_response(path)


def download_output(request, task_id, filename):
    """Download a job result. Access is by task id, the same as the report page."""
    job = get_object_or_404(Job, task_id=task_id)
    folder = output_dir(job.id)
    path = os.path.join(folder, os.path.basename(filename))
    if not is_within(path, folder):
        raise Http404
    return _file_response(path)


@login_required
@require_POST
def delete_file(request, file):
    filename = os.path.basename(file)
    if filename != file:
        raise Http404
    path = os.path.join(user_input_dir(request.user), get_filetype(filename), filename)
    if os.path.isfile(path):
        os.remove(path)
    return redirect("datasets")


@login_required
@require_POST
def cancel_job(request, job_id):
    job = get_object_or_404(Job, id=job_id)
    if not (request.user.is_superuser or job.user == request.user):
        raise PermissionDenied

    # Conditional update: a job that has already finished keeps its real outcome.
    canceled = Job.objects.filter(id=job.id, status__in=[Job.Status.PENDING, Job.Status.RUNNING]).update(
        status=Job.Status.CANCELED, finish_date=timezone.now()
    )
    if canceled:
        try:
            current_app.control.revoke(job.task_id, terminate=True)
        except Exception:
            logger.exception("Could not revoke task %s for job %s", job.task_id, job.id)

        scratch = os.path.join(output_dir(job.id), "scratch")
        shutil.rmtree(scratch, ignore_errors=True)
    return redirect("job_list")
