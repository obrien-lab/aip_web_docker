import os

from django import template

from aipservice.paths import default_input_dir as _default_input_dir
from aipservice.paths import user_input_dir

register = template.Library()


def list_files_in_folder(folder, filetype):
    dest = os.path.join(folder, filetype)
    files = sorted(os.listdir(dest)) if os.path.exists(dest) else []
    return [{'filename': file, 'filepath': os.path.join(dest, file)} for file in files]


@register.inclusion_tag('file_list.html')
def file_list(user, filetype):
    result = {'default_files': list_files_in_folder(_default_input_dir(), filetype)}
    # AnonymousUser is truthy, so check is_authenticated (otherwise this lists input/users/None/).
    if user is not None and user.is_authenticated:
        result['my_files'] = list_files_in_folder(user_input_dir(user), filetype)
    return result


@register.simple_tag
def default_input_dir():
    """Folder holding the sample datasets (MEDIA_ROOT/input/default), for the species presets."""
    return _default_input_dir()
