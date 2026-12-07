#!/usr/bin/env bash
# Production server (used by production.yml)
set -e
cd /opt/app/aip

python manage.py migrate --noinput
python manage.py collectstatic --noinput -v 0

# Optional one-time bootstrap: set DJANGO_SUPERUSER_USERNAME / _EMAIL / _PASSWORD in .env to create
# an admin account, then remove them. No default credentials are ever created.
if [ -n "$DJANGO_SUPERUSER_PASSWORD" ]; then
    python manage.py createsuperuser --noinput 2>/dev/null || true
fi

exec /usr/local/bin/gunicorn aip_project.wsgi:application --timeout 300 -w 2 -b :8000
