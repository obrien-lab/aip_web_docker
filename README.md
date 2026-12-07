# RiboA: Ribo-Seq A-site Identifier

[![CI](https://github.com/obrien-lab/aip_web_docker/actions/workflows/ci.yml/badge.svg)](https://github.com/obrien-lab/aip_web_docker/actions/workflows/ci.yml)

RiboA is a web service for ribosome profiling (Ribo-Seq) analysis. It finds the A-site location on
ribosome-protected mRNA fragments using the Integer Programming method of Ahmed *et al.* (2019) [[1]](#reference),
and generates A-site read density profiles from the result.

Researchers upload sequencing alignments (BAM/SAM, up to 20 GB) or pick one of the bundled sample datasets,
then submit a job. Each job runs for minutes to hours in the background. When it finishes, the user gets an email
and can view interactive charts and download the result tables.

<!-- TODO: add a screenshot (e.g. docs/screenshot.png) and a link to the live site -->

## Features

- **A-site offsets**: computes the most probable A-site offset for every fragment size and reading frame,
  with charts of the offset and fragment-size distributions.
- **A-site density profiles**: per-nucleotide and per-codon profiles, from computed offsets or a user-supplied offset table.
- **Long-running jobs**: Celery workers run the analysis in the background, so web requests are never blocked;
  users can follow or cancel their jobs.
- **Accounts**: Google sign-in or email/password via django-allauth. Signed-in users get private file storage
  and a job history.
- **Admin dashboard**: job statistics and job management for staff.

## Architecture

```mermaid
flowchart LR
    B[Browser] -->|HTTPS| N[nginx<br/>TLS, static files,<br/>20 GB uploads]
    N --> W[Django + gunicorn<br/>web app]
    W -->|enqueue job| R[(Redis<br/>broker)]
    R --> C[Celery worker<br/>A-site IP pipeline<br/>numpy / scipy / samtools]
    W --> P[(PostgreSQL<br/>users, jobs)]
    C --> P
    W --- F[/Shared volume<br/>inputs and results/]
    C --- F
```

| Service  | Technology | Role |
|----------|------------|------|
| web      | Python 3.12, Django 5.2, gunicorn | UI, accounts, job submission, results |
| celery   | Celery 5 | Runs `run_offset` / `run_profile` from [`aip.py`](web/aipservice/aip.py) |
| redis    | Redis 7.4 | Message broker and result backend |
| postgres | PostgreSQL 17 | Users and job metadata |
| nginx    | nginx | Reverse proxy, TLS, static files |

All services run with Docker Compose, so the app works the same on Linux, macOS (including Apple Silicon) and Windows.

## Job lifecycle

A job is a database row plus a Celery task. The two must never disagree, even when the web app and a worker
act on the same job at the same moment. Three rules keep them in step:

```mermaid
stateDiagram-v2
    [*] --> PENDING: submit
    PENDING --> RUNNING: worker claims
    RUNNING --> SUCCESS
    RUNNING --> ERROR: exception / time limit / worker died
    PENDING --> ERROR: broker unavailable
    PENDING --> CANCELED: user cancels
    RUNNING --> CANCELED: user cancels
```

1. **The database is the source of truth.** A task receives only `job_id`. It reads every parameter from the row,
   so queued messages stay small and keep working when the parameters change.
2. **Enqueue after commit, with a known id.** The view picks the Celery task id, stores it on the job, and calls
   `apply_async` from `transaction.on_commit`. A worker can never start on a job that is not committed yet,
   and the web app never writes to the row after queueing, so it cannot overwrite the worker's `RUNNING`.
   If the broker cannot be reached, the job is marked `ERROR` instead of staying `PENDING`.
3. **Every status change is a compare-and-set.** Each change is a conditional `UPDATE … WHERE status = …`:
   `PENDING → RUNNING`, then `RUNNING → SUCCESS/ERROR`, and `PENDING/RUNNING → CANCELED`.
   So a canceled job is never marked finished afterwards, a finished job cannot be canceled,
   and a redelivered message cannot run a job twice.

When a job fails, the report page shows a reason (`Job.error_message`) and the full traceback goes to the worker
log. The report page is open to anyone with its link, so it shows the text of a `PipelineError` (raised for problems
the user can fix, such as a bad input file) but only the type of any other exception, never its details. A failed notification email is logged and does not fail the job.

A worker records the outcome before deleting the job's scratch folder, so a job that hits the soft time limit
is marked `ERROR` within the one-minute grace period. A job whose worker died anyway (hard time limit, crash,
restart) cannot record anything itself: when a worker starts, and before each job runs, `RUNNING` jobs that
started longer ago than the hard time limit are marked `ERROR`. No live task can run that long, so this is safe
with several workers.

## Quick start (local development)

Requires [Docker](https://docs.docker.com/get-docker/) with Compose v2.

```bash
git clone https://github.com/obrien-lab/aip_web_docker.git
cd aip_web_docker
cp .env.example .env          # local defaults are fine for development
docker compose up --build
```

Open http://localhost. A local-only superuser `admin` / `admin` is created (see `docker-compose.yml`).
Input files and job results are stored in `../aip-files`, next to the repository.

## Running the tests

```bash
docker compose run --rm web bash -c "cd /opt/app/aip && python manage.py test aipservice"
```

The suite covers the pipeline's helper functions, the result-table parser, the job lifecycle (including races
between cancel and a running job) and the web app's access rules: path-traversal protection,
per-user file isolation, POST-only destructive actions and job input validation. CI runs it on every push and pull request,
along with a Docker build check ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)).

## Deploying to production

```bash
cp .env.example .env          # then set real values, see below
docker compose -f production.yml up --build -d
```

Settings in `.env` for production:

| Variable | Purpose |
|----------|---------|
| `SECRET_KEY` | Long random value: `python3 -c "import secrets; print(secrets.token_urlsafe(50))"` |
| `ALLOWED_HOSTS` | Your domain(s), comma-separated |
| `CSRF_TRUSTED_ORIGINS` | e.g. `https://example.org` |
| `POSTGRES_*`, `REDIS_PASS` | Database and broker credentials |
| `EMAIL_HOST_USER`, `EMAIL_HOST_PASSWORD` | Optional: job-finished emails via Gmail SMTP |
| `DJANGO_SUPERUSER_*` | Optional: create the first admin account on start-up, then remove |

`DEBUG` stays off unless `DEBUG=true` is set. nginx serves HTTPS with certificates mounted at `/etc/nginx/certs`
(see `production.yml` and [`nginx/nginx.conf`](nginx/nginx.conf)).

**Google sign-in:** register an OAuth client with Google, then add it under *Social applications* in the Django admin.
See the [allauth provider docs](https://docs.allauth.org/en/latest/socialaccount/providers/google.html).

## Using the pipeline without the web app

The algorithm lives in [`web/aipservice/aip.py`](web/aipservice/aip.py). `run_offset` computes A-site offsets and
`run_profile` generates density profiles. See [`web/scripts/run_pipeline_example.py`](web/scripts/run_pipeline_example.py)
for a direct call. You need `samtools` on your `PATH`; the Docker image includes it.

## Project layout

```
.github/workflows/ci.yml     tests + Docker build on every push and pull request
docker-compose.yml           local development stack
production.yml               production stack
nginx/                       reverse proxy config
web/
  aip_project/               Django settings, URLs, Celery app
  aipservice/
    aip.py                   A-site IP algorithm (offsets and profiles)
    tasks.py                 Celery tasks and the job lifecycle (see "Job lifecycle")
    results.py               parses result tables into chart data for the report page
    views.py, forms.py       web UI, uploads, downloads, job management
    paths.py                 storage layout and file-access checks
    tests/                   unit and view tests
  templates/                 allauth and admin template overrides
```

## Reference

[1] Ahmed, N., Sormanni, P., Ciryam, P. *et al.* Identifying A- and P-site locations on ribosome-protected mRNA
fragments using Integer Programming. *Sci Rep* **9**, 6256 (2019). https://doi.org/10.1038/s41598-019-42348-x

## License

[MIT](LICENSE)
