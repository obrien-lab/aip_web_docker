from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ('aipservice', '0003_job_status_choices_and_error_message'),
    ]

    operations = [
        migrations.AddField(
            model_name='job',
            name='start_date',
            field=models.DateTimeField(blank=True, null=True),
        ),
    ]
