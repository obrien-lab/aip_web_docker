from django.contrib.auth.models import User
from django.db import models

SPECIES_CHOICES = (
    ('yeast', 'S. cerevisiae'),
    ('ecoli', 'E. coli'),
    ('mouse', 'Mouse'),
    ('other', 'Other'),
)


class Job(models.Model):
    class Status(models.TextChoices):
        PENDING = "PENDING"
        RUNNING = "RUNNING"
        SUCCESS = "SUCCESS"
        ERROR = "ERROR"
        CANCELED = "CANCELED"

    FINAL_STATUSES = (Status.SUCCESS, Status.ERROR, Status.CANCELED)

    name = models.CharField(max_length=256)
    user = models.ForeignKey(User, on_delete=models.CASCADE, null=True)
    email = models.EmailField()
    create_date = models.DateTimeField(auto_now_add=True)
    # Set when a worker claims the job; used to spot RUNNING jobs whose worker died.
    start_date = models.DateTimeField(null=True, blank=True)
    finish_date = models.DateTimeField(null=True)
    # Assigned before the task is queued; also the job's public id in report URLs.
    task_id = models.CharField(max_length=256, null=True, blank=True, unique=True)
    status = models.CharField(max_length=10, choices=Status.choices, default=Status.PENDING)
    error_message = models.TextField(blank=True, default="")

    def __str__(self):
        return f"{self.name} ({self.status})"

    @property
    def is_active(self):
        return self.status in (self.Status.PENDING, self.Status.RUNNING)


class AsiteOffsetsJob(Job):
    species = models.CharField(max_length=10, choices=SPECIES_CHOICES)
    bam_file = models.CharField(max_length=256)
    annotation_file = models.CharField(max_length=256)
    fasta_file = models.CharField(max_length=256)
    filter_file = models.CharField(max_length=256, null=True, blank=True)
    include = models.BooleanField()
    min_frag = models.IntegerField()
    max_frag = models.IntegerField()
    three_prime = models.BooleanField()
    overlap = models.IntegerField()
    threshold_avg_reads = models.IntegerField()
    threshold_gene_pct = models.IntegerField()
    threshold_start_codon = models.IntegerField()
    alignment_type = models.CharField(max_length=100)
    get_profile = models.BooleanField()


class AsiteProfilesJob(Job):
    species = models.CharField(max_length=10, choices=SPECIES_CHOICES)
    bam_file = models.CharField(max_length=256)
    annotation_file = models.CharField(max_length=256)
    fasta_file = models.CharField(max_length=256)
    offset_file = models.CharField(max_length=256)
    min_frag = models.IntegerField()
    max_frag = models.IntegerField()
    three_prime = models.BooleanField()
    overlap = models.IntegerField()
    alignment_type = models.CharField(max_length=100)
