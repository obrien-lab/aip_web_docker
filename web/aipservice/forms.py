from pathlib import Path

from django import forms
from django.conf import settings
from django.template.defaultfilters import filesizeformat
from django.utils.translation import gettext_lazy as _

from .models import AsiteOffsetsJob, AsiteProfilesJob
from .paths import input_dir, is_readable_input


def get_max_upload_size():
    root_directory = Path(input_dir("users"))
    current_size = sum(f.stat().st_size for f in root_directory.glob("**/*") if f.is_file())
    remaining_size = settings.MAX_FOLDER_SIZE - current_size
    return min(settings.MAX_FILE_SIZE, remaining_size)


class UploadFileForm(forms.Form):
    file = forms.FileField()

    def clean_file(self):
        file = self.cleaned_data["file"]
        max_upload_size = get_max_upload_size()

        if max_upload_size <= 0:
            raise forms.ValidationError(_("Not enough space. Please check back later."))
        elif file.size > max_upload_size:
            raise forms.ValidationError(
                _("Please keep filesize under %s. Current filesize %s.")
                % (filesizeformat(max_upload_size), filesizeformat(file.size))
            )
        return file


class InputPathsMixin:
    """Ensures every file-path field points at a sample dataset or one of the user's own uploads."""

    path_fields = ()

    def __init__(self, *args, user=None, **kwargs):
        self.user = user
        super().__init__(*args, **kwargs)

    def clean(self):
        cleaned_data = super().clean()
        for name in self.path_fields:
            path = cleaned_data.get(name)
            if path and not is_readable_input(path, self.user):
                self.add_error(name, _("Please choose one of the listed files."))
        return cleaned_data


class AsiteOffsetsJobForm(InputPathsMixin, forms.ModelForm):
    path_fields = ("bam_file", "annotation_file", "fasta_file", "filter_file")

    class Meta:
        model = AsiteOffsetsJob
        fields = (
            "name", "species", "bam_file", "annotation_file", "fasta_file", "filter_file", "include",
            "min_frag", "max_frag", "three_prime", "overlap", "threshold_avg_reads", "threshold_gene_pct",
            "threshold_start_codon", "alignment_type", "get_profile", "email",
        )


class AsiteProfilesJobForm(InputPathsMixin, forms.ModelForm):
    path_fields = ("bam_file", "annotation_file", "fasta_file", "offset_file")

    class Meta:
        model = AsiteProfilesJob
        fields = (
            "name", "species", "bam_file", "annotation_file", "fasta_file", "offset_file", "min_frag",
            "max_frag", "three_prime", "overlap", "alignment_type", "email",
        )
