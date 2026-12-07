#!/usr/bin/env bash
# Create a superuser from DJANGO_SUPERUSER_USERNAME / _EMAIL / _PASSWORD if it does not exist yet.
# Called by start-server.sh and start-server-production.sh. Errors are logged but do not stop the server.
cd /opt/app/aip

[ -n "$DJANGO_SUPERUSER_PASSWORD" ] || exit 0

if [ -z "$DJANGO_SUPERUSER_USERNAME" ]; then
    echo "WARNING: DJANGO_SUPERUSER_PASSWORD is set but DJANGO_SUPERUSER_USERNAME is not; no superuser created." >&2
    exit 0
fi

# Exit status 0 = user already exists.
if python manage.py shell -c "import os, sys; from django.contrib.auth import get_user_model; sys.exit(0 if get_user_model().objects.filter(username=os.environ['DJANGO_SUPERUSER_USERNAME']).exists() else 1)"; then
    exit 0
fi

if python manage.py createsuperuser --noinput; then
    echo "Created superuser '$DJANGO_SUPERUSER_USERNAME'."
else
    echo "WARNING: could not create superuser '$DJANGO_SUPERUSER_USERNAME' (see error above)." >&2
fi
