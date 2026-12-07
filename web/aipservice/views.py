import json
import logging
import os
import shutil
from datetime import datetime

from celery import current_app
from django.conf import settings
from django.contrib.auth.decorators import login_required
from django.contrib.sites.models import Site
from django.core.exceptions import PermissionDenied
from django.http import FileResponse, Http404, JsonResponse
from django.shortcuts import get_object_or_404, redirect, render
from django.views import View
from django.views.decorators.http import require_POST

from .forms import AsiteOffsetsJobForm, AsiteProfilesJobForm, UploadFileForm, get_max_upload_size
from .models import AsiteOffsetsJob, AsiteProfilesJob, Job
from .paths import FILE_TYPES, get_filetype, input_dir, is_readable_input, is_within, output_dir, user_input_dir
from .tasks import offset_task, profile_task

logger = logging.getLogger(__name__)

FRAMES = 3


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
        
    
class SubmitOffsetView(View):
    def get(self, request):        
        form = AsiteOffsetsJobForm(user=request.user)
        return render(request, 'aipservice/submit_offset.html', { 'form': form })
    
    def post(self, request):
        form = AsiteOffsetsJobForm(request.POST, request.FILES, user=request.user)
        context = {}        

        if form.is_valid():
            job = form.save(commit=False)
            job.status = "PENDING"
            if request.user.is_authenticated:
                job.user = request.user
            job.save()
                
            current_site = Site.objects.get_current()
            task = offset_task.delay(current_site.domain,
                                job.id,
                                job.species,
                                job.bam_file, 
                                job.annotation_file, 
                                job.fasta_file,
                                job.min_frag, 
                                job.max_frag, 
                                job.three_prime, 
                                job.overlap, 
                                job.threshold_avg_reads,
                                job.threshold_gene_pct,
                                job.threshold_start_codon,
                                job.filter_file,
                                job.include,
                                job.alignment_type,
                                job.get_profile)
            job.task_id = task.id
            job.save()
            return redirect('offset_report', task_id = job.task_id)
        else:
            context['form'] = form
            return render(request, 'aipservice/submit_offset.html', context)
        
class SubmitProfileView(View):
    def get(self, request):        
        form = AsiteProfilesJobForm(user=request.user)
        return render(request, 'aipservice/submit_profile.html', { 'form': form })
    
    def post(self, request):
        form = AsiteProfilesJobForm(request.POST, request.FILES, user=request.user)
        context = {}        

        if form.is_valid():
            job = form.save(commit=False)
            if request.user.is_authenticated:
                job.user = request.user
            job.status = "PENDING"
            job.save()
                
            current_site = Site.objects.get_current()
            task = profile_task.delay(current_site.domain,
                                job.id,
                                job.species,
                                job.bam_file, 
                                job.annotation_file, 
                                job.fasta_file,
                                job.offset_file,
                                job.min_frag, 
                                job.max_frag, 
                                job.three_prime, 
                                job.overlap, 
                                job.alignment_type)
            job.task_id = task.id
            job.save()
            return redirect('profile_report', task_id = job.task_id)
        else:
            context['form'] = form
            return render(request, 'aipservice/submit_profile.html', context)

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
    folder = output_dir(job.id)
    if not os.path.exists(os.path.join(folder, "A-site_offsets.tab")):
        raise Http404
    filepath = os.path.join(folder, "A-site_offsets.tab")
    block = ""
    
    # offsets for each fragment size and frame 
    OFFSETS = "Most probable Offsets for Fragment Size and Frame (including coverage data)"
    probable_offsets = []
    
    # number of genes for each fragment size and frame 
    NUMBER_OF_GENES = "Number of genes"
    genes = []
    
    # distribution of mRNA fragment size
    NUMBER_OF_READS = "Number of reads"
    frag_size_hist = []    
    for frame in range(FRAMES):
        frag_size_hist.append({"x": [],
                               "y": [],
                               "type": 'bar',
                               "name": "Frame " + str(frame)
        });
        
    total_reads = 0
    
    # reading the file
    with open(filepath, 'r') as file:
        for line in file:
            line = line.strip()
            
            # offsets
            if line == OFFSETS:
                block = OFFSETS
            elif block == OFFSETS:
                if len(line) == 0:
                    block = ""
                elif line[0] != "F":
                    row = line.split('\t')
                    while len(row) < 4:
                        row.append("NA")
                    probable_offsets.append(row)
            else: 
                # genes distribution
                if line == NUMBER_OF_GENES:
                    block = NUMBER_OF_GENES
                    continue
                elif block == NUMBER_OF_GENES: 
                    if len(line) == 0:
                        block = ""
                    elif line[0] != "F":
                        genes.append(line.split('\t'))
                else: 
                    # reads distribution
                    if line == NUMBER_OF_READS:
                        block = NUMBER_OF_READS
                        continue
                    elif block == NUMBER_OF_READS:
                        if len(line) == 0:
                            block = ""
                        elif line[0] != "F":
                            fields = line.split('\t')
                            for frame in range(FRAMES):
                                frag_size_hist[frame]["x"].append(fields[0])
                                reads = int(fields[frame + 1])
                                frag_size_hist[frame]["y"].append(reads)
                                total_reads = total_reads + reads
    for frame in range(FRAMES):
        frag_size_hist[frame]["y"] = [reads/total_reads*100 for reads in frag_size_hist[frame]["y"] ]
    
    # distribution of offset value
    filepath = os.path.join(folder, "Perc_of_genes_for_all_offsets.tab")
    offset_pct = {}
    for frame in range(FRAMES):
        offset_pct[frame] = []
    with open(filepath, 'r') as file:
        for line in file:
            if line[0] == "P" or line[0] == "F":
                continue
            blocks = line.strip().split('\t\t')
            for frame in range(FRAMES):
                fields = blocks[frame].split('\t')
                
                if frame == 0:
                    frag = fields[0]
                    fields = fields[1:]
                
                offsets = [x * 3 for x in range(len(fields))]
                offset_pct[frame].append({"x": offsets,
                                          "y": fields,
                                          "type": 'bar',
                                          "name": frag
                                         })   
    return JsonResponse({'offsets': probable_offsets,
                         'frag_size_hist': frag_size_hist,
                         'offset_pct': offset_pct,
                        'genes': genes
                        })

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

    try:
        current_app.control.revoke(job.task_id, terminate=True)
    except Exception:
        logger.exception("Could not revoke task %s for job %s", job.task_id, job.id)

    # clean up the space
    scratch = os.path.join(output_dir(job.id), "scratch")
    if os.path.exists(scratch):
        shutil.rmtree(scratch)

    job.status = "CANCELED"
    job.save()
    return redirect("job_list")
