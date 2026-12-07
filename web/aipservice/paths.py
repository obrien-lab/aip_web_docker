"""Filesystem layout under MEDIA_ROOT and access checks for user-supplied paths.

    MEDIA_ROOT/input/default/<type>/...      sample datasets, readable by everyone
    MEDIA_ROOT/input/users/<id>/<type>/...   files uploaded by a user, readable by that user
    MEDIA_ROOT/output/<job id>/...           job results, served by task id (see views)
"""
import os

from django.conf import settings

FILE_TYPES = ("BAM", "FASTA", "Other")


def input_dir(*parts):
    return os.path.join(settings.MEDIA_ROOT, "input", *parts)


def default_input_dir():
    return input_dir("default")


def user_input_dir(user):
    return input_dir("users", str(user.id))


def output_dir(job_id):
    return os.path.join(settings.MEDIA_ROOT, "output", str(job_id))


def get_filetype(filename):
    ext = os.path.splitext(filename)[1].lower()
    if ext in (".bam", ".sam"):
        return "BAM"
    if ext == ".fa":
        return "FASTA"
    return "Other"


def is_within(path, directory):
    """True if ``path`` resolves (following symlinks and '..') to a location inside ``directory``."""
    path = os.path.realpath(path)
    directory = os.path.realpath(directory)
    return os.path.commonpath([path, directory]) == directory


def readable_input_dirs(user):
    """Input folders the given user may read from (and use as job inputs)."""
    dirs = [default_input_dir()]
    if user is not None and user.is_authenticated:
        dirs.append(user_input_dir(user))
    return dirs


def is_readable_input(path, user):
    return any(is_within(path, d) for d in readable_input_dirs(user))
