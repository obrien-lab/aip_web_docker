#!/usr/bin/env bash
# Development server (used by docker-compose.yml)
set -e
cd /opt/app/aip

python manage.py migrate --noinput
python manage.py collectstatic --noinput -v 0

# Create a superuser from DJANGO_SUPERUSER_USERNAME / _EMAIL / _PASSWORD, if given and not present yet.
if [ -n "$DJANGO_SUPERUSER_PASSWORD" ]; then
    python manage.py createsuperuser --noinput 2>/dev/null || true
fi

exec python manage.py runserver 0.0.0.0:8000
