#!/usr/bin/env bash
# Development server (used by docker-compose.yml)
set -e
cd /opt/app/aip

python manage.py migrate --noinput
python manage.py collectstatic --noinput -v 0

# Create a superuser from DJANGO_SUPERUSER_USERNAME / _EMAIL / _PASSWORD, if given and not present yet.
bash /opt/app/aip/ensure-superuser.sh

exec python manage.py runserver 0.0.0.0:8000
